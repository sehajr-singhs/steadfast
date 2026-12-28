"""Dispatch-ramp minimum-damping rule (EMT4 step 3): a SCREEN with a stated proof gap, not a proof.

Why ramps break low-damping settings (EMT3 finding 4). Both controllers implement the swing law through a power filter:
droop w = (P* - Pf) / D, Pf' = (D / 2H)(P - Pf); dVOC the same with p / v^2. Differentiating gives exactly
    2H w' = P* + (2H / D) dP*/dt - P - D w,
so a setpoint ramp at rate r acts as an extra setpoint step of 2 H r / D for as long as the ramp lasts. At the EMT
dispatch rate r = 0.5 pu/s, (H, D) = (4, 5) adds 0.8 pu: the electrical power must reach P* + 0.8, beyond what the
converter can deliver inside its current limit, and it slips (with the limiter latched, droop has no synchronising power
at all, reduced.py). verify/model.py has no filter derivative, so the phasor certificate never saw it.

Screen. For each architecture, Xg cell, target-power cell [P_lo, P_hi] and H cell: simulate the reduced model's NORMAL
mode (droop V mode, dVOC without virtual impedance) under the exact law above, starting from equilibrium at P_a, switched
to (H, D) at the start of a ramp at R pu/s to P_b, for 3 s after the ramp ends. Pass = the angle stays at least MARGIN
below the angle where the normal mode ends (droop: converter current reaches 1.2 pu; dVOC: 0.95 ith) and settles.
Samples: 3 Xg values (cell ends and middle), P_b at both cell ends, P_a = 0, 0.1, ..., P_b, H at the cell ends and middle,
D on DLIST. D_min = the smallest DLIST value such that it and every larger DLIST value pass every sample.
PROOF GAP: sampled members, RK4 (2 ms step) on the reduced model; runs end 3 s after the longest ramp of the batch, Q dither ignored, inner loops ideal. Valid for ramp rates up to R.
Writes ramp_<arch>.json.
"""
import json, pathlib, sys, time
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import reduced as rd
import cells_arch as ca

R = 0.5
MARGIN = 0.02
DLIST = [5.0, 6.0, 7.0, 8.0, 10.0, 12.0, 15.0, 20.0, 25.0, 30.0, 40.0]
DT = 2e-3
SG = np.linspace(-np.pi, np.pi, 8001)


def normal_curve(arch, Xg):
    if arch == "droop":
        P, i1, _, _ = rd.droop_V(SG, Xg, 1.0)
        ok = np.abs(i1) <= rd.IMAX
    else:
        P, I, _ = rd.dvoc_qs(SG, Xg, 1.0, vi=False)
        ok = I <= 0.95 * rd.DVOC["ith"]
    return P, ok


def limits(P, ok, p):
    """equilibrium and normal-mode end above it (None if no valid equilibrium)"""
    i0 = np.searchsorted(SG, -0.5)
    idx = np.where((P[i0:] >= p))[0]
    if not len(idx):
        return None, None
    js = i0 + idx[0]
    if not ok[js]:
        return None, None
    bad = np.where(~ok[js:])[0]
    jl = js + bad[0] if len(bad) else len(SG) - 1
    return SG[js], SG[jl]


def screen(arch, xl, xh, pl, ph, hl, hh):
    xs = [xl, 0.5 * (xl + xh), xh]
    Hs = [hl, 0.5 * (hl + hh), hh]
    tabs, rows = [], []                        # rows: (x index, pa, pb, ds_a, ds_b, dlim)
    for xi, x in enumerate(xs):
        P, ok = normal_curve(arch, x)
        tabs.append(P)
        for pb in (pl, ph):
            ds_b, dlim = limits(P, ok, pb)
            if ds_b is None:
                return dict(dmin=None, reason="no valid equilibrium at the target power")
            for pa in np.arange(0.0, pb + 1e-9, 0.1):
                i0 = np.searchsorted(SG, -0.5)
                da = SG[i0 + np.argmax(P[i0:] >= pa)]
                rows.append((xi, pa, pb, da, ds_b, dlim))
    tabs = np.array(tabs)
    rows = np.array(rows)
    nr, nh, nd = len(rows), len(Hs), len(DLIST)
    g = np.meshgrid(np.arange(nr), Hs, DLIST, indexing="ij")
    ri = g[0].ravel(); Hm = g[1].ravel(); Dm = g[2].ravel()
    xi = rows[ri, 0].astype(int); pa = rows[ri, 1]; pb = rows[ri, 2]; d = rows[ri, 3].copy(); ds_b = rows[ri, 4]; dlim = rows[ri, 5]
    T_r = (pb - pa) / R
    w = np.zeros_like(d); dmax = d.copy()
    dsg = SG[1] - SG[0]

    def pe(dd):
        u = np.clip((dd + np.pi) / dsg, 0, len(SG) - 2); j = u.astype(int); fr = u - j
        return tabs[xi, j] * (1 - fr) + tabs[xi, j + 1] * fr

    def f(t, dd, ww):
        ps = np.minimum(pa + R * t, pb)
        ff = np.where(t < T_r, 2 * Hm * R / Dm, 0.0)
        return rd.W0 * ww, (ps + ff - pe(dd) - Dm * ww) / (2 * Hm)

    n = int((T_r.max() + 3.0) / DT)
    for k in range(n):
        t = k * DT
        a = f(t, d, w); b = f(t + DT / 2, d + DT / 2 * a[0], w + DT / 2 * a[1])
        c = f(t + DT / 2, d + DT / 2 * b[0], w + DT / 2 * b[1]); e = f(t + DT, d + DT * c[0], w + DT * c[1])
        d = d + DT / 6 * (a[0] + 2 * b[0] + 2 * c[0] + e[0]); w = w + DT / 6 * (a[1] + 2 * b[1] + 2 * c[1] + e[1])
        dmax = np.maximum(dmax, d)
    okr = (dmax < dlim - MARGIN) & (np.abs(d - ds_b) < 0.05)
    fail = {D: bool((~okr[Dm == D]).any()) for D in DLIST}
    worst = {D: float((dmax - dlim)[Dm == D].max()) for D in DLIST}
    dmin = None
    for D in reversed(DLIST):
        if fail[D]:
            break
        dmin = D
    return dict(dmin=dmin, fail={str(k): v for k, v in fail.items()}, worst_margin={str(k): v for k, v in worst.items()})


def task(a):
    return screen(*a)


if __name__ == "__main__":
    from multiprocessing import Pool
    arch = sys.argv[1]
    nsub = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    xe = ca.x_edges(nsub); pe = ca.P_EDGES; H = ca.H_
    jobs = [(arch, xe[i], xe[i + 1], pe[p], pe[p + 1], H[h], H[h + 1])
            for i in range(len(xe) - 1) for p in range(len(pe) - 1) for h in range(len(H) - 1)]
    t0 = time.time()
    import os
    with Pool(int(os.environ.get("PROCS", "3"))) as pool:
        res = pool.map(task, jobs, chunksize=4)
    dmin = np.array([np.nan if r["dmin"] is None else r["dmin"] for r in res]).reshape(len(xe) - 1, len(pe) - 1, len(H) - 1)
    json.dump(dict(what=__doc__, arch=arch, rate=R, margin=MARGIN, dlist=DLIST, x_edges=xe, p_edges=pe, H=H,
                   dmin=[[[None if np.isnan(v) else float(v) for v in r2] for r2 in r1] for r1 in dmin],
                   details=res, seconds=time.time() - t0), open(HERE / f"ramp_{arch}.json", "w"))
    print(arch, "done", time.time() - t0, "no rule (nan):", int(np.isnan(dmin).sum()), "of", dmin.size)
