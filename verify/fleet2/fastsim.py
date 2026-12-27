"""Fast (numba) version of verify/fleet/fleet_model.simulate, with optional LOCAL foldback in each inverter.

Same model, same RK4 step (dt 2.5e-4 s), same 8 s horizon and same ride-through criterion as fleet_model.simulate
(no angle deviation above pi, every angle deviation below 0.3 rad over the last second). The only shortcut: a case
stops as soon as its deviation passes pi (from then on its verdict cannot change). With opts = NOFB the kernel is the
default model; check_fastsim.py checks it against fleet_model.simulate and against the stored screen verdicts.

Options (opts, 6 floats), all of them local to inverter i (own filtered PCC voltage v_i, own current reference z_i):
  opts[0] mode bits: 1 = P-V foldback, 2 = virtual-impedance increase, 4 = current-based P foldback
  P-V foldback      P_ref_i = P0_i * clip((|v_i| - opts[1]) / (opts[2] - opts[1]), 0, 1)       (opts[1] = v0, opts[2] = v1)
  virtual impedance m0 = |E e^{j delta} - v| / XV; if m0 > opts[3]: XV_eff = XV (1 + opts[4] (m0 - opts[3]))
                    (opts[3] = current threshold, pu; opts[4] = gain per pu of excess current reference)
  current foldback  P_ref_i = P0_i * clip(1 - opts[5] (m0 - IMAX) / IMAX, 0, 1)   when m0 > IMAX (limiter engaged)
"""
import os
import numpy as np
import numba as nb

nb.config.NUMBA_NUM_THREADS = min(nb.config.NUMBA_NUM_THREADS, int(os.environ.get("FLEET_THREADS", "3")))

W0 = 2 * np.pi * 60.0
XV = 0.15
IMAX = 1.2
E = 1.0
TAU = 0.005
NOFB = np.zeros(6)


@nb.njit(cache=True, fastmath=False)
def _rhs(x, P0, H, D, Zr, Zi, Vr, Vi, opts, out):
    n = H.shape[0]
    mode = int(opts[0])
    Ir = np.empty(n); Ii = np.empty(n)
    for i in range(n):
        d = x[i]; vr = x[2 * n + i]; vi = x[3 * n + i]
        wr = E * np.cos(d) - vr; wi = E * np.sin(d) - vi
        xv = XV
        m0 = np.hypot(wr, wi) / XV
        if (mode & 2) and m0 > opts[3]:
            xv = XV * (1.0 + opts[4] * (m0 - opts[3]))
        zr = wi / xv; zi = -wr / xv
        m = np.hypot(zr, zi)
        s = 1.0
        if m > IMAX:
            s = IMAX / m
        Ir[i] = zr * s; Ii[i] = zi * s
        P = vr * Ir[i] + vi * Ii[i]
        pref = P0[i]
        if mode & 1:
            vm = np.hypot(vr, vi)
            f = (vm - opts[1]) / (opts[2] - opts[1])
            if f < 0.0: f = 0.0
            if f > 1.0: f = 1.0
            pref *= f
        if (mode & 4) and m0 > IMAX:
            f = 1.0 - opts[5] * (m0 - IMAX) / IMAX
            if f < 0.0: f = 0.0
            pref *= f
        out[i] = W0 * x[n + i]
        out[n + i] = (pref - P - D[i] * x[n + i]) / (2 * H[i])
    for i in range(n):
        ar = Vr[i]; ai = Vi[i]
        for j in range(n):
            ar += Zr[i, j] * Ir[j] - Zi[i, j] * Ii[j]
            ai += Zr[i, j] * Ii[j] + Zi[i, j] * Ir[j]
        out[2 * n + i] = (ar - x[2 * n + i]) / TAU
        out[3 * n + i] = (ai - x[3 * n + i]) / TAU


@nb.njit(cache=True)
def _sim_one(x0, ds, P0, H, D, Zfr, Zfi, Vfr, Vfi, Zpr, Zpi, Vpr, Vpi, Tf, T, dt, opts, rec_every, rec):
    n = H.shape[0]; k = 4 * n
    x = x0.copy(); a = np.empty(k); b = np.empty(k); c = np.empty(k); e = np.empty(k); tmp = np.empty(k)
    nsteps = int(round(T / dt)); nlast = int(round(1.0 / dt))
    maxdev = 0.0; lastdev = 0.0; tfail = -1.0
    nrec = 0
    for ks in range(nsteps):
        t = ks * dt
        if t < Tf:
            Zr = Zfr; Zi = Zfi; Vr = Vfr; Vi = Vfi
        else:
            Zr = Zpr; Zi = Zpi; Vr = Vpr; Vi = Vpi
        if rec_every > 0 and ks % rec_every == 0 and nrec < rec.shape[0]:
            rec[nrec, :] = x; nrec += 1
        _rhs(x, P0, H, D, Zr, Zi, Vr, Vi, opts, a)
        for q in range(k): tmp[q] = x[q] + dt / 2 * a[q]
        _rhs(tmp, P0, H, D, Zr, Zi, Vr, Vi, opts, b)
        for q in range(k): tmp[q] = x[q] + dt / 2 * b[q]
        _rhs(tmp, P0, H, D, Zr, Zi, Vr, Vi, opts, c)
        for q in range(k): tmp[q] = x[q] + dt * c[q]
        _rhs(tmp, P0, H, D, Zr, Zi, Vr, Vi, opts, e)
        for q in range(k): x[q] = x[q] + dt / 6 * (a[q] + 2 * b[q] + 2 * c[q] + e[q])
        dev = 0.0
        for i in range(n):
            dd = abs(x[i] - ds[i])
            if not np.isfinite(dd): dd = 1e9
            if dd > dev: dev = dd
        if dev > maxdev: maxdev = dev
        if ks >= nsteps - nlast and dev > lastdev: lastdev = dev
        if maxdev >= np.pi and rec_every == 0:
            tfail = t + dt
            break
    ok = (maxdev < np.pi) and (lastdev < 0.3)
    return ok, maxdev, lastdev, tfail


@nb.njit(parallel=True, cache=True)
def _sim_batch(X0, P0, H, D, Zfr, Zfi, Vfr, Vfi, Zpr, Zpi, Vpr, Vpi, Tf, T, dt, opts):
    B = X0.shape[0]; n = H.shape[1]
    ok = np.zeros(B, np.bool_); mx = np.zeros(B); last = np.zeros(B)
    dummy = np.zeros((1, 4 * n))
    for b in nb.prange(B):
        o, m, l, tf = _sim_one(X0[b], X0[b, :n], P0[b], H[b], D[b], Zfr[b], Zfi[b], Vfr[b], Vfi[b], Zpr[b], Zpi[b],
                               Vpr[b], Vpi[b], Tf[b], T, dt, opts[b], 0, dummy)
        ok[b] = o; mx[b] = m; last[b] = l
    return ok, mx, last


def simulate(X0, P0, H, D, Zf, Vthf, Zp, Vthp, Tf, T=8.0, dt=2.5e-4, opts=None):
    """Same signature/semantics as fleet_model.simulate (batched), plus opts (B, 6) or (6,). Returns (ok, maxdev, lastdev).
    maxdev is the value at the first step it passed pi for failed cases (the run stops there)."""
    B = X0.shape[0]
    bc = lambda a, shp: np.ascontiguousarray(np.broadcast_to(a, shp))
    n = H.shape[-1]
    opts = NOFB if opts is None else np.asarray(opts, float)
    Zf = bc(Zf, (B, n, n)); Zp = bc(Zp, (B, n, n)); Vthf = bc(Vthf, (B, n)); Vthp = bc(Vthp, (B, n))
    return _sim_batch(bc(X0, (B, 4 * n)).astype(float), bc(P0, (B, n)).astype(float), bc(H, (B, n)).astype(float),
                      bc(D, (B, n)).astype(float),
                      np.ascontiguousarray(Zf.real), np.ascontiguousarray(Zf.imag), np.ascontiguousarray(Vthf.real),
                      np.ascontiguousarray(Vthf.imag), np.ascontiguousarray(Zp.real), np.ascontiguousarray(Zp.imag),
                      np.ascontiguousarray(Vthp.real), np.ascontiguousarray(Vthp.imag),
                      bc(np.asarray(Tf, float), (B,)), float(T), float(dt), bc(opts, (B, 6)).astype(float))


def trajectory(x0, P0, H, D, Zf, Vthf, Zp, Vthp, Tf, T=3.0, dt=2.5e-4, every=4, opts=None):
    """One case, recorded every `every` steps. Returns (t, X)."""
    n = len(H); opts = NOFB if opts is None else np.asarray(opts, float)
    nrec = int(round(T / dt)) // every + 1
    rec = np.full((nrec, 4 * n), np.nan)
    _sim_one(np.asarray(x0, float), np.asarray(x0, float)[:n].copy(), np.asarray(P0, float) * np.ones(n), np.asarray(H, float),
             np.asarray(D, float), Zf.real.copy(), Zf.imag.copy(), Vthf.real.copy(), Vthf.imag.copy(), Zp.real.copy(),
             Zp.imag.copy(), Vthp.real.copy(), Vthp.imag.copy(), float(Tf), float(T), float(dt), opts, every, rec)
    return np.arange(nrec) * dt * every, rec


def rhs_np(x, P0, H, D, Z, Vth, opts=None):
    """Single-state rhs through the kernel (for Jacobians / equilibria)."""
    n = len(H); out = np.empty(4 * n); opts = NOFB if opts is None else np.asarray(opts, float)
    _rhs(np.asarray(x, float), np.asarray(P0, float) * np.ones(n), np.asarray(H, float), np.asarray(D, float),
         Z.real.copy(), Z.imag.copy(), Vth.real.copy(), Vth.imag.copy(), opts, out)
    return out


def equilibrium(P0, Z, Vth, opts=None, x0=None):
    """Steady state of the (possibly foldback) model: w = 0 and the rest of the rhs = 0. Starts from the default
    model's equilibrium (fleet_model.equilibrium) and refines with fsolve. Returns (x, residual)."""
    import sys, pathlib
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "fleet"))
    import fleet_model as fm
    from scipy.optimize import fsolve
    n = len(Vth); P0v = np.ones(n) * P0
    xd, r, _, _ = fm.equilibrium(P0v, Z, Vth) if x0 is None else (x0, 0, 0, 0)
    if opts is None or opts[0] == 0:
        return xd, r
    H = np.full(n, 3.0); D = np.full(n, 15.0)
    idx = np.r_[0:n, 2 * n:4 * n]

    def res(y):
        x = np.zeros(4 * n); x[idx] = y
        f = rhs_np(x, P0v, H, D, Z, Vth, opts)
        return np.concatenate([f[n:2 * n], f[2 * n:]])
    y = fsolve(res, xd[idx], xtol=1e-14); y = fsolve(res, y, xtol=1e-14)
    x = np.zeros(4 * n); x[idx] = y
    return x, float(np.abs(res(y)).max())
