"""Joint ride-through certificate: voltage sag + phase jumps + grid frequency ramp, one proof per (H, D, SCR) cell.

Disturbance class J(Vf, theta_m, r, df_m), all at once:
  - the grid voltage sags to Vf at t = 0 and recovers to 1 pu at clearing, after a fault of any length t_f <= T;
  - a grid phase jump of any size theta in [-theta_m, theta_m] at fault inception, undone at clearing (the grid angle
    returns to its pre-fault value when the fault impedance is removed);
  - a grid frequency deviation df(t) that starts at 0 (at t = 0 or later), moves monotonically to a final offset
    |df_end| <= df_m with |d df / dt| <= r at every instant (any shape, any duration), and then stays there.
The proved time T means: for every member of the cell and every disturbance in J, the angle never slips afterwards.

Model (verify/model.py) in the rotor-angle frame of the nominal 60 Hz reference, with w_g(t) = df(t) / 60 (pu):
    delta' = W0 (w - w_g(t)),    2H w' = P0 - P(delta, Vg) - D w.
Fault-on (t <= t_f): validated first-order interval integration, as in cells3d.py, with the extra input term
  -W0 w_g(t) in delta', w_g(t) in [-a(t), a(t)], a(t) = min(rho t, w_m), rho = r / 60, w_m = df_m / 60.
Post-fault: with w~ = w - w_g(t) the dynamics are
    delta' = W0 w~,   2H w~' = p(t) - P(delta, 1) - D w~ - 2H w_g'(t),   p(t) = P0 - D w_g(t),
i.e. the healthy system with a slowly moving power p(t) in [pl, ph] = [P0 - D_hi w_m, P0 + D_hi w_m] and an inertial
input -2H w_g'. Energy W = H w~^2 + V_p(t)(delta), V_p(delta) = -(1/W0) int_delta^u_lo (P(s) - p) ds, u_lo below the
unstable equilibrium of every p in [pl, ph] (same construction as cells3d.potential_box). Along trajectories
    dW/dt = -D w~^2 - 2H w_g' w~ + (u_lo - delta)/W0 * p'(t)
          <= H^2 w_g'^2 / D + (u_lo - delta_L)/W0 * D |w_g'|            (max over w~ of -D w~^2 - 2H w_g' w~)
inside the strip delta_L < delta < u_lo. With w_g'^2 <= rho |w_g'| and int |w_g'| dt = |w_end| <= w_m (monotone),
    W(t) <= W(t_c) + dW,     dW = (H_hi^2 / D_lo) rho w_m + (u_lo - delta_L)/W0 * D_hi w_m,
for all t after clearing. delta_L is a table point left of the pre-fault equilibrium where a LOWER bound of V_p is
>= 0 for every p, and V_p(u_lo) = 0 for every p. So if sup W(t_c) + dW < 0 (W computed on the clearing box after the
clearing phase jump), W stays < 0 and delta can never reach u_lo or delta_L: no slip, for every member and every
disturbance in J. The certificate is checked on the whole step box at every step (every clearing time in the step).
The jump size is a proof dimension: [-theta_m, theta_m] is cut into slices [ta, tb]; a slice starts from the pre-fault
bracket shifted by [ta, tb] and its clearing box is shifted back by [-tb, -ta]; the cell value is the minimum over slices.
Assumptions as in cells3d.py (not proved, checked by sampling): one equilibrium crossing in the pre-fault bracket;
float rounding not directed. The frequency class is monotone ramps (total variation of df <= df_m).
"""
import math
import numpy as np
from model import power, W0, E, R, XV, IMAX
from cells import lipschitz_bound
from cells3d import S, DS_, COARSE, potential_box, lip_x, P_enclose, x_edges, H_, D_, VF_, INFL

DT = 2e-4
TMAX = 0.25

# Disturbance levels: (name, theta_m [deg], ROCOF r [Hz/s], df_m [Hz]).
LEVELS = [
    ("sag only", 0.0, 0.0, 0.0),
    ("sag + 10 deg jump", 10.0, 0.0, 0.0),
    ("sag + 25 deg jump", 25.0, 0.0, 0.0),
    ("sag + 5 Hz/s to 0.2 Hz", 0.0, 5.0, 0.2),
    ("sag + 25 deg jump + 1 Hz/s to 0.2 Hz", 25.0, 1.0, 0.2),
    ("sag + 25 deg jump + 5 Hz/s to 0.2 Hz", 25.0, 5.0, 0.2),
]
TH_SLICE_DEG = 25.0 / 6           # width of a jump slice


def potential_joint(xl, xh, pl, ph):
    """potential_box over [pl, ph] plus delta_L (left barrier from a lower bound of V_p). None if not found."""
    pot = potential_box(xl, xh, pl, ph)
    if pot is None:
        return None
    n = 64 if xh > xl else 1
    xs = np.linspace(xl, xh, n + 1) if xh > xl else np.array([xl])
    Pn = np.array([power(S, 1.0, x)[0] for x in xs])
    Ld = lipschitz_bound(xl, 1.0); Lx = lip_x(xl)
    c4hi = np.maximum(Pn[:, :-1], Pn[:, 1:])
    if n > 1:
        c4hi = np.maximum(c4hi[:-1], c4hi[1:])
    padx = Lx * (xh - xl) / (2 * n) if n > 1 else 0.0
    gh = c4hi.max(axis=0) + Ld * DS_ / 2 + padx - pl          # upper bound of P - p on each angle interval
    iu = pot["iu"]
    Vlow = np.full(len(S), -np.inf)
    tail = np.concatenate([np.cumsum(gh[:iu][::-1])[::-1], [0.0]])
    Vlow[:iu + 1] = -tail * DS_ / W0                          # Vlow <= V_p at table points, every p in [pl, ph]
    i = int(np.floor((pot["ds_lo"] + np.pi) / DS_))
    while i >= 0 and not Vlow[i] >= 0.0:
        i -= 1
    if i < 0:
        return None
    pot["delta_L"] = float(S[i])
    return pot


def dW_bound(hh, dl, dh, rho, wm, pot):
    return (hh * hh / dl) * rho * wm + (pot["u_lo"] - pot["delta_L"]) / W0 * dh * wm


def G_sup(pot, a, b):
    i0 = max(int(np.floor((a + np.pi) / DS_)), 0); i1 = int(np.ceil((b + np.pi) / DS_))
    if i1 > pot["iu"]:
        return np.inf
    return float(pot["G"][i0:i1 + 1].max())


def f_enclose(dl, dh, wl, wh, pl, ph, hl, hh, dml, dmh, V, xl, xh, Ld, Lx, a):
    Pl, Ph = P_enclose(dl, dh, V, xl, xh, Ld, Lx)
    dw = (dml * wl, dml * wh, dmh * wl, dmh * wh)
    num_lo = pl - Ph - max(dw); num_hi = ph - Pl - min(dw)
    c = (num_lo / (2 * hl), num_lo / (2 * hh), num_hi / (2 * hl), num_hi / (2 * hh))
    return W0 * (wl - a), W0 * (wh + a), min(c), max(c)


def box_cct(hl, hh, dml, dmh, xl, xh, pl, ph, Vf, pre, pot, ta, tb, rho, wm):
    """Proved time for every member of the box and every disturbance in J(Vf, theta, rho * 60, wm * 60)."""
    if pre is None or pot is None:
        return 0.0
    Ld = lipschitz_bound(xl, Vf); Lx = lip_x(xl)
    dWb = dW_bound(hh, dml, dmh, rho, wm, pot)
    dl, dh = pre["d0_lo"] + ta, pre["d0_hi"] + tb; wl = wh = 0.0
    u_lo, dL = pot["u_lo"], pot["delta_L"]
    t = 0.0; k = 0
    while t < TMAX - 1e-12:
        a = min(rho * (t + DT), wm)
        fl = f_enclose(dl, dh, wl, wh, pl, ph, hl, hh, dml, dmh, Vf, xl, xh, Ld, Lx, a)
        Bdl, Bdh = dl + min(0, DT * fl[0]), dh + max(0, DT * fl[1])
        Bwl, Bwh = wl + min(0, DT * fl[2]), wh + max(0, DT * fl[3])
        for _ in range(30):
            g = f_enclose(Bdl, Bdh, Bwl, Bwh, pl, ph, hl, hh, dml, dmh, Vf, xl, xh, Ld, Lx, a)
            nd = (dl + min(0, DT * g[0]), dh + max(0, DT * g[1])); nw = (wl + min(0, DT * g[2]), wh + max(0, DT * g[3]))
            if nd[0] >= Bdl and nd[1] <= Bdh and nw[0] >= Bwl and nw[1] <= Bwh:
                break
            pd = 0.1 * (nd[1] - nd[0]) + 1e-12; pw_ = 0.1 * (nw[1] - nw[0]) + 1e-15
            Bdl, Bdh = min(Bdl, nd[0] - pd), max(Bdh, nd[1] + pd)
            Bwl, Bwh = min(Bwl, nw[0] - pw_), max(Bwh, nw[1] + pw_)
        else:
            return t
        cl, ch = Bdl - tb, Bdh - ta                            # the jump is undone at clearing
        if not (cl > dL and ch < u_lo):
            return t
        wtl, wth = Bwl - a, Bwh + a                            # w~ = w - w_g(t_c)
        Wsup = hh * max(wtl ** 2, wth ** 2) + G_sup(pot, cl, ch) + dWb
        if not Wsup < 0.0:
            return t
        dl, dh = dl + DT * g[0], dh + DT * g[1]
        wl, wh = wl + DT * g[2], wh + DT * g[3]
        k += 1; t = k * DT
    return TMAX


_KERN = None


def kernel():
    global _KERN
    if _KERN is None:
        import ctypes, pathlib, sys as _sys
        lib = pathlib.Path(__file__).parent / ("jointkern.dll" if _sys.platform == "win32" else "jointkern.so")
        if not lib.exists():
            _KERN = False
        else:
            k = ctypes.CDLL(str(lib)); d, i = ctypes.c_double, ctypes.c_int
            k.box_cct_joint.restype = d
            k.box_cct_joint.argtypes = ([d] * 9 + [ctypes.POINTER(d), i, d, d, d, d, d, d, d, i, d, d, d, d, d, d, d]
                                        + [d, d, d, d, d])
            _KERN = k
    return _KERN or None


def box_cct_c(hl, hh, dml, dmh, xl, xh, pl, ph, Vf, pre, pot, ta, tb, rho, wm):
    import ctypes
    if pre is None or pot is None:
        return 0.0
    if "Gc" not in pot:
        pot["Gc"] = np.ascontiguousarray(pot["G"], dtype=np.float64)
    Gp = pot["Gc"].ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    return kernel().box_cct_joint(hl, hh, dml, dmh, xl, xh, pl, ph, Vf, Gp, pot["iu"], DS_, pot["u_lo"], pot["delta_L"],
                                  pre["d0_lo"], pre["d0_hi"], lipschitz_bound(xl, Vf), lip_x(xl), 4, DT, TMAX,
                                  E, R, XV, IMAX, W0, ta, tb, rho, wm, dW_bound(hh, dml, dmh, rho, wm, pot))


BOX = box_cct


def bab(hl, hh, dml, dmh, args, max_depth, depth=0, c=None):
    if c is None:
        c = BOX(hl, hh, dml, dmh, *args)
    if depth >= max_depth or c >= TMAX - 1e-12:
        return c, 1
    hm, dm = (hl + hh) / 2, (dml + dmh) / 2
    kids = [(a, b, e, f) for a, b in ((hl, hm), (hm, hh)) for e, f in ((dml, dm), (dm, dmh))]
    vals = [BOX(*k, *args) for k in kids]
    if min(vals) <= c + 1e-12:
        return c, 5
    res, n = [], 5
    for k, v in zip(kids, vals):
        r, m = bab(*k, args, max_depth, depth + 1, v); res.append(r); n += m
    return max(c, min(res)), n


P_EDGES = [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]     # pre-fault power cells [pu]


def task(job):
    """One Xg cell, one P0 cell, one disturbance level: every (H, D) cell and every sag depth."""
    global BOX
    xl, xh, p0l, p0h, lev, max_depth, impl = job
    BOX = box_cct_c if impl == "c" else box_cct
    _, th_deg, r, dfm = LEVELS[lev]
    rho, wm = r / 60.0, dfm / 60.0
    ns = max(1, int(math.ceil(th_deg / TH_SLICE_DEG - 1e-9)))
    sl = [(math.radians(-th_deg + 2 * th_deg * i / ns), math.radians(-th_deg + 2 * th_deg * (i + 1) / ns)) for i in range(ns)] \
        if th_deg > 0 else [(0.0, 0.0)]
    xl_, xh_ = xl * (1 - INFL), xh * (1 + INFL)
    p0l, p0h = p0l - INFL, p0h + INFL
    pre = potential_box(xl_, xh_, p0l, p0h)
    out = np.zeros((len(H_) - 1, len(D_) - 1, len(VF_))); boxes = 0; dws = []
    for k in range(len(D_) - 1):
        # the post-fault power interval depends on the D cell: p in [P0 - D_hi w_m, P0 + D_hi w_m]
        pl, ph = p0l - D_[k + 1] * wm, p0h + D_[k + 1] * wm
        pot = potential_joint(xl_, xh_, pl, ph)
        for j in range(len(H_) - 1):
            if pot is not None:
                dws.append(dW_bound(H_[j + 1], D_[k], D_[k + 1], rho, wm, pot))
            for v, vf in enumerate(VF_):
                best = np.inf
                for ta, tb in sl:
                    c, n = bab(H_[j], H_[j + 1], D_[k], D_[k + 1],
                               (xl_, xh_, p0l, p0h, vf, pre, pot, ta, tb, rho, wm), max_depth)
                    boxes += n; best = min(best, c)
                    if best <= 0.0:
                        break
                out[j, k, v] = best
    return out.tolist(), boxes, (max(dws) if dws else None)


if __name__ == "__main__":
    import json, pathlib, sys, time
    from multiprocessing import Pool
    HERE = pathlib.Path(__file__).parent
    impl = "c" if kernel() is not None and "--python" not in sys.argv else "python"
    if len(sys.argv) > 1 and sys.argv[1] == "check":          # C kernel vs Python reference on random boxes
        rng = np.random.default_rng(1); xe = x_edges(4); n = same = 0; worst = 0.0; t0 = time.time()
        for _ in range(40):
            i = int(rng.integers(len(xe) - 1)); xl, xh = xe[i], xe[i + 1]
            lev = int(rng.integers(len(LEVELS))); _, th, r, dfm = LEVELS[lev]
            kk = int(rng.integers(3)); j = int(rng.integers(4)); vf = float(rng.choice(VF_))
            pc = int(rng.integers(len(P_EDGES) - 1)); p0l, p0h = P_EDGES[pc], P_EDGES[pc + 1]
            pre = potential_box(xl, xh, p0l, p0h)
            pot = potential_joint(xl, xh, p0l - D_[kk + 1] * dfm / 60, p0h + D_[kk + 1] * dfm / 60)
            h0, h1 = sorted(rng.uniform(H_[j], H_[j + 1], 2)); d0, d1 = sorted(rng.uniform(D_[kk], D_[kk + 1], 2))
            ta = math.radians(th) * float(rng.uniform(-1, 0)); tb = ta + math.radians(TH_SLICE_DEG) * (th > 0)
            args = (h0, h1, d0, d1, xl, xh, p0l, p0h, vf, pre, pot, ta, tb, r / 60, dfm / 60)
            a, b = box_cct(*args), box_cct_c(*args)
            n += 1; same += int(a == b); worst = max(worst, abs(a - b))
        out = dict(boxes=n, identical=same, max_abs_diff=worst, seconds=time.time() - t0)
        json.dump(out, open(HERE / "jointkern_check.json", "w"), indent=1); print(out); sys.exit(0)
    nsub, depth = 4, 1
    xe = x_edges(nsub)
    pc = list(zip(P_EDGES[:-1], P_EDGES[1:]))
    jobs = [(xe[i], xe[i + 1], a, b, lev, depth, impl) for lev in range(len(LEVELS)) for a, b in pc
            for i in range(len(xe) - 1)]
    t0 = time.time()
    with Pool(8) as pool:
        res = list(pool.imap(task, jobs, chunksize=1))
    nx = len(xe) - 1
    cell = np.array([r[0] for r in res]).reshape(len(LEVELS), len(pc), nx, len(H_) - 1, len(D_) - 1, len(VF_))
    dwmax = np.array([np.nan if r[2] is None else r[2] for r in res]).reshape(len(LEVELS), len(pc), nx)
    out = dict(what="joint sag + phase jump + frequency ramp certificate, cells in Xg x P0 x H x D", x_edges=xe,
               scr_edges=[(1.0 / x if x > 0 else None) for x in xe], H=H_, D=D_, VF=VF_, p_edges=P_EDGES,
               levels=[dict(name=a, theta_deg=b, rocof_hz_s=c, df_max_hz=d) for a, b, c, d in LEVELS],
               jump_slice_deg=TH_SLICE_DEG, jump_model="one jump at inception, undone at clearing",
               inflation=INFL, impl=impl, dt=DT, tmax=TMAX, max_depth=depth, nsub=nsub,
               boxes=int(sum(r[1] for r in res)), seconds=time.time() - t0, dW_max=dwmax.tolist(),
               cell=cell.tolist(), env_cell=cell.min(axis=-1).tolist())
    json.dump(out, open(HERE / "joint.json", "w"), indent=1)
    print(f"wrote joint.json: {cell.size} values, {out['boxes']} boxes, {out['seconds']:.0f}s")
    for L, (nm, *_r) in enumerate(LEVELS):
        e = cell[L, -1].min(axis=-1)
        print(f"{nm}, P0 0.9 to 1.0: proved min/median/max over cells {e.min()*1e3:.1f}/{np.median(e)*1e3:.1f}/{e.max()*1e3:.1f} ms, "
              f"zero cells {int((e <= 0).sum())}/{e.size}")
        e = cell[L, 1].min(axis=-1)
        print(f"{nm}, P0 0.5 to 0.6: proved min/median/max {e.min()*1e3:.1f}/{np.median(e)*1e3:.1f}/{e.max()*1e3:.1f} ms, zero {int((e <= 0).sum())}/{e.size}")
