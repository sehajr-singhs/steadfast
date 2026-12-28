"""Step 1: does the OpenModelica SMIB reproduce verify/model.py?

Same parameters, same initial angle (model.py's grid-rounded stable equilibrium), sag from t = 0. model.py: RK4 at
dt = 5e-4 s. OpenModelica: DASSL, tolerance 1e-8, output every 1 ms, time events at the sag edges. Reported: max
|delta_omc - delta_py| over 0..4 s, the max angle from both, and the ride-through verdict from both.
Writes omc_compare.json."""
import json, sys, time
import numpy as np
from omclib import build, run, versions, REPO, HERE
sys.path.insert(0, str(REPO / "verify"))
import model as M


def py_traj(P0, H, D, SCR, Vf, Tf, T=4.0, dt=5e-4):
    Xg = 1.0 / SCR
    ds, du = M.equilibria(np.array([P0]), np.array([Xg]))
    d = ds.copy(); w = np.zeros(1); out = [d[0]]
    for k in range(int(round(T / dt))):
        t = k * dt
        Vg = Vf if t < Tf else 1.0
        a = M.rhs(d, w, P0, H, D, Vg, Xg)
        b = M.rhs(d + dt / 2 * a[0], w + dt / 2 * a[1], P0, H, D, Vg, Xg)
        c = M.rhs(d + dt / 2 * b[0], w + dt / 2 * b[1], P0, H, D, Vg, Xg)
        e = M.rhs(d + dt * c[0], w + dt * c[1], P0, H, D, Vg, Xg)
        d = d + dt / 6 * (a[0] + 2 * b[0] + 2 * c[0] + e[0]); w = w + dt / 6 * (a[1] + 2 * b[1] + 2 * c[1] + e[1])
        if (k + 1) % 2 == 0:
            out.append(d[0])
    return np.array(out), float(ds[0]), float(du[0])


CASES = [  # P0, H, D, SCR, Vf, Tf
    (1.0, 2.0, 10.0, 3.0, 0.3, 0.050),
    (1.0, 0.5, 5.0, 1.5, 0.05, 0.008),
    (1.0, 8.0, 40.0, 10.0, 0.5, 0.100),
    (1.0, 1.0, 20.0, 2.0, 0.05, 0.030),
    (0.6, 4.0, 10.0, 5.0, 0.3, 0.120),
    (1.0, 2.0, 5.0, 2.0, 0.05, 0.060),   # expected to slip (well past the simulated CCT)
    (1.0, 4.0, 20.0, 1.5, 0.3, 0.150),
    (0.4, 0.5, 40.0, 3.0, 0.05, 0.090),
]

if __name__ == "__main__":
    exe = build("SteadfastOMC.SMIB", filt="time|delta|w|sat|Imag|slipped")
    rows = []
    for (P0, H, D, SCR, Vf, Tf) in CASES:
        ref, ds, du = py_traj(P0, H, D, SCR, Vf, Tf)
        t0 = time.time()
        r, log = run(exe, dict(P0=P0, H=H, D=D, SCR=SCR, Vf=Vf, Tf=Tf, useD0="true", d0=repr(ds), du=repr(du)),
                     "/tmp/cmp.csv")
        wall = time.time() - t0
        if r is None:
            rows.append(dict(case=[P0, H, D, SCR, Vf, Tf], error=log)); continue
        tt = r["time"]; _, idx = np.unique(tt, return_index=True)   # drop duplicate event points
        tg = np.arange(len(ref)) * 1e-3
        dom = np.interp(tg, tt[idx], r["delta"][idx])
        err = np.abs(dom - ref)
        ok_py = bool(ref.max() < du); ok_om = bool(r["slipped"][-1] < 0.5)
        rows.append(dict(case=dict(P0=P0, H=H, D=D, SCR=SCR, Vf=Vf, Tf=Tf), ds=ds, du=du,
                         max_abs_err_rad=float(err.max()), max_abs_err_first_1s=float(err[tg <= 1.0].max()),
                         dmax_py=float(ref.max()), dmax_omc=float(dom.max()), rode_through_py=ok_py,
                         rode_through_omc=ok_om, sat_time_omc_s=float(np.trapz(r["sat"][idx], tt[idx])),
                         wall_s=wall))
        print(rows[-1], flush=True)
    json.dump(dict(versions=versions(), rows=rows), open(HERE / "omc_compare.json", "w"), indent=1)
