"""Simulation check of verify/vloop.py (3-state model, EMF lag tau_v E' = E_ref - E), and the time constants of the
voltage loops used in the generalization study (siemens-gfm/generalize, read only, formulas re-typed below).

Cases, one random (Xg, H, D) point per cell and sag depth, P0 = 1.0, RK4 at 0.2 ms for 6 s:
  slow_at_tau_min: tau_v = tau_min (inside the proved range), E_ref = E_MAX while the fault is on, fault length = the
                   proved time of the interval starting at tau_min minus 1 ms;
  slow_below:      the same at 0.99 tau_min (just outside the proved range; not covered, reported for information);
  aw:              anti-windup cells, E_ref held at 1 while limiting, tau_v in {1 ms, 50 ms}, fault = T2 - 1 ms;
  vt_loop_50ms:    not covered by any proof: E_ref = clip(1 + 5 (1 - Vt), 1, E_MAX), tau_v = 50 ms, fault = T2 - 1 ms.
Ride-through: delta stays below the post-fault unstable equilibrium du and ends within 0.05 rad of ds.
"""
import json, math, pathlib, time
import numpy as np
from model import W0, R, XV, IMAX, equilibria
from vloop import E_MAX, TAU_EDGES

HERE = pathlib.Path(__file__).parent


def net(d, Em, Vg, Xg):
    dE = Em * np.exp(1j * d) - Vg
    Z = R + 1j * (XV + Xg)
    I = dE / Z
    sat = np.abs(I) > IMAX
    Xt = np.sqrt(np.maximum((np.abs(dE) / IMAX) ** 2 - R ** 2, 0.0))
    I = np.where(sat, dE / (R + 1j * Xt + 1e-300), I)
    P = (Em * np.exp(1j * d) * np.conj(I)).real
    Vt = np.abs(Vg + (R + 1j * Xg) * I)          # terminal voltage behind the grid impedance
    return P, Vt, sat


def simulate(H, D, Xg, tf, tau, mode, Vf, T=6.0, dt=2e-4):
    ds, du = equilibria(1.0, Xg)
    d = ds.copy(); w = np.zeros_like(d); E = np.ones_like(d); dmax = d.copy()

    def f(d, w, E, t):
        Vg = np.where(t < tf, Vf, 1.0)
        P, Vt, sat = net(d, E, Vg, Xg)
        if mode == "max":
            Er = np.where(t < tf, E_MAX, 1.0)
        elif mode == "one":
            Er = np.ones_like(d)
        else:
            Er = np.where(t < tf, np.clip(1 + 5 * (1 - Vt), 1.0, E_MAX), 1.0)
        return W0 * w, (1.0 - P - D * w) / (2 * H), (Er - E) / tau

    for k in range(int(T / dt)):
        t = k * dt
        a = f(d, w, E, t); b = f(d + dt / 2 * a[0], w + dt / 2 * a[1], E + dt / 2 * a[2], t + dt / 2)
        c = f(d + dt / 2 * b[0], w + dt / 2 * b[1], E + dt / 2 * b[2], t + dt / 2)
        e = f(d + dt * c[0], w + dt * c[1], E + dt * c[2], t + dt)
        d = d + dt / 6 * (a[0] + 2 * b[0] + 2 * c[0] + e[0]); w = w + dt / 6 * (a[1] + 2 * b[1] + 2 * c[1] + e[1])
        E = E + dt / 6 * (a[2] + 2 * b[2] + 2 * c[2] + e[2])
        dmax = np.maximum(dmax, d)
    return (dmax < du) & (np.abs(d - ds) < 0.05)


def study_tau():
    """Effective first-order time constant 1 / (ki dVt/dE) of the study's integrator loop (ki = 20) at each
    operating point of its family (H, D do not enter): XL in {0.15, 0.45, 0.8}, Imax in {1.1, 1.2, 1.5},
    P0 in {0.5, 0.8, 0.95}, X0 = 0.15, R = 0.02 (siemens-gfm/generalize/gen.py and pilot/pilot.py)."""
    X0, Rg, KI = 0.15, 0.02, 20.0
    out = []
    for XL in (0.15, 0.45, 0.8):
        for Im in (1.1, 1.2, 1.5):
            for P0 in (0.5, 0.8, 0.95):
                def netp(d, Em):
                    dE = Em * np.exp(1j * d) - 1.0
                    I = dE / (Rg + 1j * (X0 + XL))
                    if abs(I) > Im:
                        Xt = math.sqrt(max((abs(dE) / Im) ** 2 - Rg ** 2, 0.0)); I = dE / (Rg + 1j * Xt)
                    return (Em * np.exp(1j * d) * np.conj(I)).real, abs(1.0 + (Rg + 1j * XL) * I)
                s = np.linspace(0, 1.5, 15001); P = np.array([netp(x, 1.0)[0] for x in s])
                up = np.where((P[:-1] < P0) & (P[1:] >= P0))[0]
                if not len(up):
                    continue
                d0 = s[up[0]]; h = 1e-6
                g = (netp(d0, 1 + h)[1] - netp(d0, 1 - h)[1]) / (2 * h)
                out.append(dict(XL=XL, Imax=Im, P0=P0, dVt_dE=g, tau_eff=(1.0 / (KI * g)) if g > 0 else None))
    return out


if __name__ == "__main__":
    t0 = time.time()
    V = json.load(open(HERE / "vloop.json")); rng = np.random.default_rng(7)
    xe, H_, D_, VF_ = V["x_edges"], V["H"], V["D"], V["VF"]
    pts = []
    for x, a in enumerate(V["cells"]):
        for j, b in enumerate(a):
            for k, cc in enumerate(b):
                for v, r in enumerate(cc):
                    pts.append(dict(x=x, j=j, k=k, v=v, r=r, Xg=float(rng.uniform(xe[x], xe[x + 1])),
                                    H=float(rng.uniform(H_[j], H_[j + 1])), D=float(rng.uniform(D_[k], D_[k + 1]))))
    res = {}

    def run(name, sel, tf_fn, tau_fn, mode):
        ps = [p for p in pts if sel(p["r"])]
        tf = np.array([tf_fn(p["r"]) for p in ps])
        keep = tf > 0; ps = [p for p, kk in zip(ps, keep) if kk]; tf = tf[keep]
        out = {}
        for Vf in VF_:
            idx = [i for i, p in enumerate(ps) if VF_[p["v"]] == Vf]
            if not idx:
                continue
            ok = simulate(np.array([ps[i]["H"] for i in idx]), np.array([ps[i]["D"] for i in idx]),
                          np.array([ps[i]["Xg"] for i in idx]), tf[idx], np.array([tau_fn(ps[i]["r"]) for i in idx]), mode, Vf)
            out[str(Vf)] = dict(simulated=len(idx), slips=int((~ok).sum()))
        res[name] = dict(simulated=sum(o["simulated"] for o in out.values()), slips=sum(o["slips"] for o in out.values()),
                         by_sag=out)
        print(name, res[name]["simulated"], res[name]["slips"], flush=True)

    t3 = lambda r: r["T3_slow"][TAU_EDGES.index(r["tau_min"])] - 1e-3
    run("slow_at_tau_min", lambda r: r["tau_min"] is not None, t3, lambda r: r["tau_min"], "max")
    run("slow_below", lambda r: r["tau_min"] is not None, t3, lambda r: 0.99 * r["tau_min"], "max")
    run("aw_tau_1ms", lambda r: r["aw_proved"], lambda r: r["T2"] - 1e-3, lambda r: 1e-3, "one")
    run("aw_tau_50ms", lambda r: r["aw_proved"], lambda r: r["T2"] - 1e-3, lambda r: 0.05, "one")
    run("vt_loop_50ms_not_covered", lambda r: True, lambda r: r["T2"] - 1e-3, lambda r: 0.05, "vt")
    st = study_tau()
    taus = [s["tau_eff"] for s in st if s["tau_eff"]]
    json.dump(dict(what="simulation check of vloop.json and the study's voltage-loop time constants", cases=res,
                   study_tau=st, study_tau_min=min(taus), study_tau_max=max(taus), study_tau_median=float(np.median(taus)),
                   seconds=time.time() - t0), open(HERE / "vloop_sound.json", "w"), indent=1)
    print("study tau_eff s: min %.4f median %.4f max %.4f" % (min(taus), np.median(taus), max(taus)))
