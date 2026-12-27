"""Simulation check of the joint certificate (verify/joint.json): sag + phase jump + frequency ramp at once.

For every level and every cell (P0 cell x Xg cell x (H, D) cell x sag) with a proved time T > 1 ms, one random member
(Xg, H, D, P0 uniform in the cell, seed 11 + level) is simulated with a fault of length T - 1 ms, for each worst-case disturbance
corner of its level: phase jump -theta_m, 0 or +theta_m at inception (undone at clearing), and the frequency ramp at the
full ROCOF to +df_m and to -df_m (starting at fault inception), plus one slower ramp (ROCOF / 4) to -df_m.
Model (verify/model.py with the grid frequency input): delta' = W0 (w - w_g(t)), 2H w' = P0 - P(delta, Vg) - D w,
w_g = df / 60. RK4 at 0.5 ms for 8 s. Ride-through: in the end the angle is within 0.1 rad of the stable equilibrium
of the final operating point (P0 - D w_g_end) with no 2 pi slip on the way (|delta - ds_end| < pi at every step after
the fault), and that equilibrium exists.
"""
import json, math, pathlib, time
import numpy as np
from model import power, equilibria, W0

HERE = pathlib.Path(__file__).parent


def sim(P0, H, D, Xg, Vf, tf, th, rocof, dfe, T=8.0, dt=5e-4):
    ds0, _ = equilibria(P0, Xg)
    wge = dfe / 60.0
    pend = P0 - D * wge
    dse, due = equilibria(pend, Xg)
    d = ds0 + th; w = np.zeros_like(d); bad = np.zeros(d.shape, bool); cleared = np.zeros(d.shape, bool)
    tr = np.where(rocof > 0, np.abs(dfe) / np.maximum(rocof, 1e-12), 0.0)

    def wg(t):
        return np.sign(dfe) * np.minimum(rocof * t, np.abs(dfe)) / 60.0

    def f(d, w, t):
        Vg = np.where(t < tf, Vf, 1.0)
        P, _ = power(d, Vg, Xg)
        return W0 * (w - wg(t)), (P0 - P - D * w) / (2 * H)

    for k in range(int(T / dt)):
        t = k * dt
        now = (t >= tf) & ~cleared
        d = np.where(now, d - th, d); cleared |= now          # the jump is undone at clearing
        a = f(d, w, t); b = f(d + dt / 2 * a[0], w + dt / 2 * a[1], t + dt / 2)
        c = f(d + dt / 2 * b[0], w + dt / 2 * b[1], t + dt / 2); e = f(d + dt * c[0], w + dt * c[1], t + dt)
        d = d + dt / 6 * (a[0] + 2 * b[0] + 2 * c[0] + e[0]); w = w + dt / 6 * (a[1] + 2 * b[1] + 2 * c[1] + e[1])
        bad |= cleared & (np.abs(d - dse) > math.pi)
    ok = np.isfinite(dse) & ~bad & (np.abs(d - dse) < 0.1)
    return ok


def level_rows(J, L):
    rng = np.random.default_rng(11 + L)
    xe, pe, H_, D_, VF_ = J["x_edges"], J["p_edges"], J["H"], J["D"], J["VF"]
    cell = np.array(J["cell"])[L]            # [p][x][j][k][v]
    rows = []
    for idx in zip(*np.nonzero(cell > 1e-3)):
        p, x, j, k, v = idx
        rows.append((cell[idx], float(rng.uniform(pe[p], pe[p + 1])), float(rng.uniform(xe[x], xe[x + 1])),
                     float(rng.uniform(H_[j], H_[j + 1])), float(rng.uniform(D_[k], D_[k + 1])), VF_[v]))
    return rows


def corners_of(lev):
    th_m, r, dfm = math.radians(lev["theta_deg"]), lev["rocof_hz_s"], lev["df_max_hz"]
    return [(s * th_m, rr, sg * dfm) for s in ((-1, 0, 1) if th_m > 0 else (0,))
            for rr, sg in (((r, 1), (r, -1), (r / 4, -1)) if dfm > 0 else ((0.0, 0),))]


def job(args):
    L, ci = args
    J = json.load(open(HERE / "joint.json"))
    rows = level_rows(J, L)
    th, rr, dfe = corners_of(J["levels"][L])[ci]
    if not rows:
        return L, ci, 0, 0
    A = np.array(rows)
    ok = sim(A[:, 1], A[:, 3], A[:, 4], A[:, 2], A[:, 5], A[:, 0] - 1e-3, np.full(len(A), th),
             np.full(len(A), rr), np.full(len(A), float(dfe)))
    return L, ci, len(A), int((~ok).sum())


if __name__ == "__main__":
    from multiprocessing import Pool
    t0 = time.time()
    J = json.load(open(HERE / "joint.json"))
    jobs = [(L, ci) for L, lev in enumerate(J["levels"]) for ci in range(len(corners_of(lev)))]
    with Pool(8) as pool:
        res = pool.map(job, jobs, chunksize=1)
    out = []
    for L, lev in enumerate(J["levels"]):
        rs = [r for r in res if r[0] == L]
        out.append(dict(level=lev["name"], cells_with_proof=len(level_rows(J, L)), corners=len(rs),
                        simulated=sum(r[2] for r in rs), slips=sum(r[3] for r in rs),
                        per_corner=[dict(theta_deg=math.degrees(c[0]), rocof=c[1], df_end=c[2], simulated=r[2], slips=r[3])
                                    for c, r in zip(corners_of(lev), sorted(rs, key=lambda q: q[1]))]))
        print(out[-1]["level"], out[-1]["simulated"], out[-1]["slips"], flush=True)
    json.dump(dict(what="joint certificate soundness by simulation, fault at proved time minus 1 ms", runs=out,
                   total_simulated=sum(o["simulated"] for o in out), total_slips=sum(o["slips"] for o in out),
                   seconds=time.time() - t0), open(HERE / "joint_sound.json", "w"), indent=1)
    print("total", sum(o["simulated"] for o in out), "slips", sum(o["slips"] for o in out))
