"""Simulation check of verify/vloop2.py (3-state EMF-lag model, tau_v E' = h(delta, Vg) - E, h = Vt-regulator
manifold of vloop2.py, P0 = 1.0).

One random (Xg, H, D) member per cell and sag depth (seed 11), RK4 with dt = min(1e-4, tau_v / 5), 6 s.
Start: the reduced model's stable equilibrium ds (bisection on P(d, h(d, 1), 1) = P0) with E = h(ds, 1), w = 0.
Slip: the angle reaches du (the reduced post-fault model's unstable equilibrium) or does not end within 0.05 rad of ds.
Cases (fault length = proved time - 1 ms unless stated; only cells whose proved time is above 1 ms):
  below_tau_star: tau_v = 0.99 tau* for the largest ladder tau* with a proof (track variant), fault T(tau*) - 1 ms;
  tiny_tau:       tau_v = 0.2 ms with the same fault (the tau -> 0 end of the same class);
  tau_60ms / tau_100ms, proved: cells whose proof covers tau* = 0.06 / 0.1 s, at tau_v = 0.06 / 0.1 s;
  tau_60ms / tau_100ms, at T_red: every cell with T_red > 1 ms, fault T_red - 1 ms (not covered by a proof when
                   tau* = 0.06 / 0.1 s is not proved; reported for information);
  two_state_T2table: the 2-state guard-table time (cells3d.json, fine cells) - 1 ms with tau_v in {0.2 ms, 60 ms,
                   100 ms}: does a voltage loop break the published 2-state number? (not covered; information).
"""
import json, math, pathlib, sys, time
import numpy as np
from model import W0, R, XV, IMAX
from vloop2 import E_LO, E_HI, TAUS

HERE = pathlib.Path(__file__).parent


def h_pt(d, Vg, Xg):
    Zg2 = R * R + Xg * Xg; Z2 = R * R + (XV + Xg) ** 2; N = Z2 - XV * XV * Vg * Vg; K = Zg2 * N
    b = XV * Vg * (Xg * np.cos(d) + R * np.sin(d))
    rt = np.sqrt(b * b + K)
    den = np.where(b >= 0, rt + b, K / (rt - b))
    return np.clip(N / den, E_LO, E_HI)


def net(d, E, Vg, Xg):
    dE = E * np.exp(1j * d) - Vg
    I = dE / (R + 1j * (XV + Xg))
    sat = np.abs(I) > IMAX
    Xt = np.sqrt(np.maximum((np.abs(dE) / IMAX) ** 2 - R ** 2, 0.0))
    I = np.where(sat, dE / (R + 1j * Xt + 1e-300), I)
    P = (E * np.exp(1j * d) * np.conj(I)).real
    Vt = np.abs(Vg + (R + 1j * Xg) * I)
    return P, Vt, sat, I


def reduced_eq(Xg, P0=1.0):
    """Stable and unstable equilibria of the reduced post-fault model (vectorized over Xg)."""
    s = np.linspace(-0.5, np.pi, 40001)
    ds = np.full(len(Xg), np.nan); du = np.full(len(Xg), np.nan)
    for i, x in enumerate(Xg):
        f = net(s, h_pt(s, 1.0, x), 1.0, x)[0] - P0
        up = np.where((f[:-1] < 0) & (f[1:] >= 0))[0]
        if not len(up):
            continue
        a, b = s[up[0]], s[up[0] + 1]
        for _ in range(60):
            m = 0.5 * (a + b)
            if net(m, h_pt(m, 1.0, x), 1.0, x)[0] - P0 < 0: a = m
            else: b = m
        ds[i] = 0.5 * (a + b)
        dn = np.where((f[:-1] > 0) & (f[1:] <= 0) & (s[:-1] > ds[i]))[0]
        du[i] = s[dn[0]] if len(dn) else np.nan
    return ds, du


def simulate(H, D, Xg, tf, tau, Vf, P0=1.0, T=6.0, mode="lag", Ki=20.0):
    """mode 'lag': tau E' = h - E. Returns rode-through flags and max angle."""
    ds, du = reduced_eq(Xg, P0)
    d = ds.copy(); w = np.zeros_like(d); E = h_pt(ds, 1.0, Xg); dmax = d.copy()
    dt = float(min(1e-4, np.min(tau) / 5))

    def f(d, w, E, t):
        Vg = np.where(t < tf, Vf, 1.0)
        P, Vt, sat, _ = net(d, E, Vg, Xg)
        return W0 * w, (P0 - P - D * w) / (2 * H), (h_pt(d, Vg, Xg) - E) / tau

    n = int(T / dt)
    for k in range(n):
        t = k * dt
        a = f(d, w, E, t); b = f(d + dt / 2 * a[0], w + dt / 2 * a[1], E + dt / 2 * a[2], t + dt / 2)
        c = f(d + dt / 2 * b[0], w + dt / 2 * b[1], E + dt / 2 * b[2], t + dt / 2)
        e = f(d + dt * c[0], w + dt * c[1], E + dt * c[2], t + dt)
        d = d + dt / 6 * (a[0] + 2 * b[0] + 2 * c[0] + e[0]); w = w + dt / 6 * (a[1] + 2 * b[1] + 2 * c[1] + e[1])
        E = E + dt / 6 * (a[2] + 2 * b[2] + 2 * c[2] + e[2])
        dmax = np.maximum(dmax, d)
    ok = (dmax < du) & (np.abs(d - ds) < 0.05) & np.isfinite(d)
    return ok, dmax, du


def load_points(seed=11):
    V = json.load(open(HERE / "vloop2.json")); rng = np.random.default_rng(seed)
    H_, D_, VF_ = V["H"], V["D"], V["VF"]
    T2f = json.load(open(HERE / "cells3d.json")); fx = T2f["x_edges"]; fine = np.array(T2f["cell"])
    pts = []
    for job in V["jobs"]:
        for o in job["outs"]:
            if (o["pl"], o["ph"]) != (1.0, 1.0):
                continue
            for j, a in enumerate(o["cells"]):
                for k, b in enumerate(a):
                    for v, r in enumerate(b):
                        Xg = float(rng.uniform(o["xl"], o["xh"]))
                        i = int(np.searchsorted(fx, Xg, side="right") - 1)
                        pts.append(dict(r=r, v=v, Vf=VF_[v], Xg=Xg, H=float(rng.uniform(H_[j], H_[j + 1])),
                                        D=float(rng.uniform(D_[k], D_[k + 1])), T2fine=float(fine[i][j][k][v])))
    return V, pts


if __name__ == "__main__":
    t0 = time.time()
    V, pts = load_points()
    res = {}

    def run(name, sel, tf_fn, tau_fn, covered):
        ps = [p for p in pts if sel(p)]
        out = {}; slips = []
        for Vf in V["VF"]:
            q = [p for p in ps if p["Vf"] == Vf and tf_fn(p) > 0]
            if not q:
                continue
            arr = lambda key: np.array([p[key] for p in q])
            ok, dmax, du = simulate(arr("H"), arr("D"), arr("Xg"), np.array([tf_fn(p) for p in q]),
                                    np.array([tau_fn(p) for p in q]), Vf)
            out[str(Vf)] = dict(simulated=len(q), slips=int((~ok).sum()))
            slips += [dict(Xg=p["Xg"], H=p["H"], D=p["D"], Vf=Vf, tf=tf_fn(p), tau=tau_fn(p)) for p, o in zip(q, ok) if not o]
        res[name] = dict(covered_by_proof=covered, simulated=sum(o["simulated"] for o in out.values()),
                         slips=sum(o["slips"] for o in out.values()), by_sag=out, slip_cases=slips[:50])
        print(name, res[name]["simulated"], res[name]["slips"], f"{time.time() - t0:.0f}s", flush=True)

    def best(p):
        T = p["r"]["track"]["T"]
        ks = [i for i in range(1, len(TAUS)) if T[i] > 1e-3]
        return ks[-1] if ks else None

    run("below_tau_star", lambda p: best(p) is not None, lambda p: p["r"]["track"]["T"][best(p)] - 1e-3,
        lambda p: 0.99 * TAUS[best(p)], True)
    run("tiny_tau", lambda p: best(p) is not None, lambda p: p["r"]["track"]["T"][best(p)] - 1e-3,
        lambda p: 2e-4, True)
    for tv in (0.06, 0.1):
        i = TAUS.index(tv)
        run(f"tau_{int(tv * 1000)}ms_proved", lambda p, i=i: p["r"]["track"]["T"][i] > 1e-3,
            lambda p, i=i: p["r"]["track"]["T"][i] - 1e-3, lambda p, tv=tv: tv, True)
        run(f"tau_{int(tv * 1000)}ms_at_T_red", lambda p: p["r"]["track"]["T_red"] > 1e-3,
            lambda p: p["r"]["track"]["T_red"] - 1e-3, lambda p, tv=tv: tv, False)
    for tv in (2e-4, 0.06, 0.1):
        run(f"two_state_T2table_tau_{tv * 1000:g}ms", lambda p: p["T2fine"] > 1e-3, lambda p: p["T2fine"] - 1e-3,
            lambda p, tv=tv: tv, False)
    json.dump(dict(what="simulation check of vloop2.json (P0 = 1.0)", cases=res, seconds=time.time() - t0),
              open(HERE / "vloop2_sound.json", "w"), indent=1)
    print("done", f"{time.time() - t0:.0f}s")
