"""Combine the energy proofs (headroom_A.json, headroom_B.json) with the thermal proof (thermal.json).

For a cell (SCR, H, D, P0) and a Tj0 cell, the proved time with limit Imax is  T(Imax) = min(CCT_energy(Imax), t_th(Imax)).
Fixed OEM cap: T(1.2). Thermal-aware: max over Imax of T(Imax), and I_max(Tj0, t) = largest Imax with T(Imax) >= t.
Also checks that the Imax = 1.2 energy table equals the published cells3d.json values (same proof, same kernel).
Writes headroom_summary.json.
"""
import json, pathlib
import numpy as np

HERE = pathlib.Path(__file__).parent
A = json.load(open(HERE / "headroom_A.json")); B = json.load(open(HERE / "headroom_B.json"))
T = json.load(open(HERE / "thermal.json")); C3 = json.load(open(HERE.parent / "cells3d.json"))
IM = A["imax_grid"]; TJ = T["tj0_edges"]; tth = np.array(T["t_th"])            # [i][c]
SCR_BANDS = [(0, 16, "1.5-2"), (16, 32, "2-3"), (32, 48, "3-5"), (48, 64, "5-10"), (64, 80, "10-inf")]
SCR_BANDS = [(80 - b, 80 - a, n) for a, b, n in SCR_BANDS]   # x edges ascend from Xg = 0 (SCR inf)


ea = np.array(A["env_cell"])[0]                       # [x][i][j][k]
same = int((ea[:, 0] == np.array(C3["env_cell"])).sum()); total = ea[:, 0].size
ca = np.minimum(ea[:, :, :, :, None], tth[None, :, None, None, :])                      # [x][i][j][k][c]
fixed = ca[:, 0]; aware = ca.max(axis=1); best = np.array(IM)[ca.argmax(axis=1)]
ncell = len(TJ) - 1
feasible = [c for c in range(ncell) if tth[0, c] > 0]

out = dict(check_imax12_equals_cells3d=dict(identical=same, total=total),
           energy_rated_by_imax_ms={}, gain_rated={}, gain_by_tj0={}, gain_by_band={}, imax_table={}, p0_table={})
for i, im in enumerate(IM):
    v = ea[:, i]
    out["energy_rated_by_imax_ms"][f"{im:.1f}"] = dict(median=float(np.median(v) * 1e3), min=float(v.min() * 1e3),
                                                     max=float(v.max() * 1e3),
                                                     median_ratio_to_1p2=float(np.median(v / np.maximum(ea[:, 0], 1e-9))))
r = aware[..., feasible] / np.maximum(fixed[..., feasible], 1e-9)
dms = (aware[..., feasible] - fixed[..., feasible]) * 1e3
out["gain_rated"] = dict(cells=int(r.size), median_ratio=float(np.median(r)), min_ratio=float(r.min()), max_ratio=float(r.max()),
                         median_gain_ms=float(np.median(dms)), max_gain_ms=float(dms.max()),
                         cells_with_gain=int((dms > 1e-9).sum()), cells_where_fixed_better=int((dms < -1e-9).sum()),
                         feasible_tj0_cells=[[TJ[c], TJ[c + 1]] for c in feasible],
                         infeasible_tj0_cells=[[TJ[c], TJ[c + 1]] for c in range(ncell) if c not in feasible])
for c in feasible:
    rr = aware[..., c] / np.maximum(fixed[..., c], 1e-9)
    out["gain_by_tj0"][f"{TJ[c]:.0f}-{TJ[c + 1]:.0f}"] = dict(
        median_ratio=float(np.median(rr)), median_fixed_ms=float(np.median(fixed[..., c]) * 1e3),
        median_aware_ms=float(np.median(aware[..., c]) * 1e3),
        imax_used_hist={f"{im:.1f}": int((best[..., c] == im).sum()) for im in IM})
for a, b, n in SCR_BANDS:
    f_ = fixed[a:b][..., feasible].min(axis=0); w_ = aware[a:b][..., feasible].min(axis=0)   # whole band: min over sub-cells
    out["gain_by_band"][n] = dict(fixed_ms=(f_ * 1e3).round(1).tolist(), aware_ms=(w_ * 1e3).round(1).tolist())
# example: whole-band min, H 4-8, D 20-40 (last cell), per Tj0 cell
for a, b, n in SCR_BANDS:
    row = {}
    for c in feasible:
        f_ = float(fixed[a:b, :, :, c].min(axis=0)[3, 2]); w_ = float(aware[a:b, :, :, c].min(axis=0)[3, 2])
        row[f"{TJ[c]:.0f}-{TJ[c + 1]:.0f}"] = [round(f_ * 1e3, 1), round(w_ * 1e3, 1)]
    out["gain_by_band"][n]["H4-8_D20-40_fixed_aware_ms_by_tj0"] = row
# I_max(Tj0, t) for a reference cell: SCR 3-5 band (whole band), each (H, D) cell; t in 20..150 ms
for t in (0.02, 0.04, 0.06, 0.08, 0.1, 0.15):
    tab = {}
    for c in feasible:
        band = ca[80 - 48:80 - 32, :, :, :, c].min(axis=0)       # SCR 3-5: x cells 32..47
        lim = np.where((band >= t).any(axis=0), np.array(IM)[np.where(band >= t, np.arange(len(IM))[:, None, None], -1).max(axis=0)], 0.0)
        tab[f"{TJ[c]:.0f}-{TJ[c + 1]:.0f}"] = lim.tolist()
    out["imax_table"][f"{t * 1e3:.0f}ms"] = tab
# P0 table: median gain per P0 cell
eb = np.array(B["env_cell"])                       # [p][x][i][j][k]
cb = np.minimum(eb[..., None], tth[None, None, :, None, None, :])
fb = cb[:, :, 0]; ab = cb.max(axis=2)
for p in range(eb.shape[0]):
    rr = ab[p][..., feasible] / np.maximum(fb[p][..., feasible], 1e-9)
    out["p0_table"][f"{B['p_edges'][p]:.1f}-{B['p_edges'][p + 1]:.1f}"] = dict(
        median_ratio=float(np.median(rr)), median_fixed_ms=float(np.median(fb[p][..., feasible]) * 1e3),
        median_aware_ms=float(np.median(ab[p][..., feasible]) * 1e3), max_aware_ms=float(ab[p].max() * 1e3))
cfull = np.array(A["cell"])[0]                    # [x][i][j][k][v]
# per sag depth (the tables above take the min over the three sags, which is the deepest one almost always)
out["per_sag"] = {}
e18 = ea[:, -1][..., None]; t18 = tth[-1][None, None, None, :]
out["thermal_caps_1p8_rated_cells"] = dict(count=int((t18 < e18)[..., feasible].sum()), of=int(e18[..., 0].size * len(feasible)))
for v, V in enumerate(A["VF"]):
    cv = np.minimum(cfull[..., v][..., None], tth[None, :, None, None, :])          # [x][i][j][k][c]
    fv = cv[:, 0][..., feasible]; av = cv.max(axis=1)[..., feasible]
    rr = av / np.maximum(fv, 1e-9)
    out["per_sag"][str(V)] = dict(median_fixed_ms=float(np.median(fv) * 1e3), median_aware_ms=float(np.median(av) * 1e3),
                                  median_ratio=float(np.median(rr)), max_ratio=float(rr.max()), max_gain_ms=float((av - fv).max() * 1e3),
                                  thermal_caps_1p8=int((tth[-1][None, None, None, :] < cfull[:, -1, :, :, v][..., None])[..., feasible].sum()),
                                  best_limit_below_1p8_cells=int((cv.argmax(axis=1)[..., feasible] < len(IM) - 1).sum()))
json.dump(out, open(HERE / "headroom_summary.json", "w"), indent=1)
print(json.dumps({k: out[k] for k in ("check_imax12_equals_cells3d", "energy_rated_by_imax_ms", "gain_rated", "gain_by_tj0")}, indent=1))
