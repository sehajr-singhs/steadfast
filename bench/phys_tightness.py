"""How much does a raised fault-on current limit buy in simulation (not a proof)? And how tight are the new proofs?

At random rated-power points (SCR 1.5..40, H, D in the grid ranges), the simulated CCT (bisection to about 1 ms, min over the three sags) with fault-on limit 1.2 and 1.8 pu (back to 1.2 at clearing), against the proved values of the
cells that contain the point (headroom_A.json). Also the unbalanced classes against unbalanced_k0.5.json (worst
constant disturbance, which is what the proof covers). Writes bench/phys_tightness.json.
"""
import json, pathlib, sys
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from phys_soundness import sim, seq, i2_dem, E, KAPPA       # noqa: E402

A = json.load(open(HERE.parent / "verify" / "phys" / "headroom_A.json"))
U = json.load(open(HERE.parent / "verify" / "phys" / "unbalanced_k0.5.json"))
XE = np.array(A["x_edges"]); H_, D_, VF = A["H"], A["D"], A["VF"]
rng = np.random.default_rng(11)


def cell_index(scr, H, D):
    x = int(np.clip(np.searchsorted(XE, 1.0 / scr) - 1, 0, len(XE) - 2))
    j = int(np.clip(np.searchsorted(H_, H) - 1, 0, 3)); k = int(np.clip(np.searchsorted(D_, D) - 1, 0, 2))
    return x, j, k


def sim_cct(H, D, scr, V1, IM, AD):
    """V1, IM, AD: [n, m] fault-on source, limit, constant disturbance. Bisection (10 steps on [0, 1 s], about 1 ms),
    vectorized over all n x m; returns the min over the m faults per point."""
    n, m = V1.shape
    Hs = np.repeat(H, m); Ds = np.repeat(D, m); Ss = np.repeat(scr, m)
    V1, IM, AD = V1.ravel(), IM.ravel(), AD.ravel()
    lo = np.zeros(n * m); hi = np.full(n * m, 1.0)
    ok, _ = sim(1.0, Hs, Ds, Ss, V1, hi, IM, 0.0, 0.0, AD)
    fin = ~ok
    for _ in range(10):
        mid = np.where(fin, (lo + hi) / 2, 1.0)
        ok, _ = sim(1.0, Hs, Ds, Ss, V1, mid, IM, 0.0, 0.0, AD)
        lo = np.where(fin & ok, mid, lo); hi = np.where(fin & ~ok, mid, hi)
    return np.where(fin, lo, 1.0).reshape(n, m).min(axis=1)


n = int(sys.argv[1]) if len(sys.argv) > 1 else 60
scr = np.exp(rng.uniform(np.log(1.5), np.log(40.0), n)); H = rng.uniform(0.5, 8.0, n); D = rng.uniform(5.0, 40.0, n)
e = np.array(A["env_cell"])[0]
idx = [cell_index(*a) for a in zip(scr, H, D)]
out = dict(points=n)
ones = np.ones((n, len(VF)))
s12 = sim_cct(H, D, scr, ones * VF, 1.2 * ones, 0 * ones); s18 = sim_cct(H, D, scr, ones * VF, 1.8 * ones, 0 * ones)
p12 = np.array([e[x, 0, j, k] for x, j, k in idx]); p18 = np.array([e[x, 6, j, k] for x, j, k in idx])
out["balanced"] = dict(sim_ratio_18_over_12=dict(median=float(np.median(s18 / s12)), min=float((s18 / s12).min()), max=float((s18 / s12).max())),
                       proved_ratio_18_over_12=dict(median=float(np.median(p18 / p12)), min=float((p18 / p12).min()), max=float((p18 / p12).max())),
                       proved_over_sim_12=float(np.median(p12 / s12)), proved_over_sim_18=float(np.median(p18 / s18)),
                       proved_above_sim=int((p12 > s12 + 2e-3).sum() + (p18 > s18 + 2e-3).sum()),
                       median_sim_ms_12=float(np.median(s12) * 1e3), median_sim_ms_18=float(np.median(s18) * 1e3))
ue = np.array(U["env_cell"])
for f, ft in enumerate(U["faults"]):
    V1 = np.zeros((n, len(VF))); IMu = np.zeros_like(V1); AD = np.zeros_like(V1)
    for q in range(n):
        for c, v in enumerate(VF):
            v1, v2 = seq(ft, v); i2 = min(i2_dem(v2, 1.0 / scr[q]), KAPPA * 1.2)
            V1[q, c], IMu[q, c], AD[q, c] = v1, 1.2 - i2, E * i2
    res = sim_cct(H, D, scr, V1, IMu, AD)
    pu = np.array([ue[x, f, j, k] for x, j, k in idx])
    out[ft] = dict(median_sim_ms_worst_disturbance=float(np.median(res) * 1e3), proved_over_sim=float(np.median(pu / np.maximum(res, 1e-9))),
                   proved_above_sim=int((pu > res + 2e-3).sum()), sim_over_balanced_sim=float(np.median(res / s12)))
json.dump(out, open(HERE / "phys_tightness.json", "w"), indent=1)
print(json.dumps(out, indent=1))
