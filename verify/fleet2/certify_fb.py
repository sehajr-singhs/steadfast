"""Step 3: piecewise (two-mode) Lur'e certificate with current-limit P foldback, re-proved in interval arithmetic.

Same machinery as verify/fleet/lure_fleet.py and certify_fleet.py (interval sector enclosure of the local map over
sub-boxes, both limiter modes where a sub-box straddles |z| = IMAX, P-form LMI with Clarabel, interval Cholesky check of
every condition with the stored P and multipliers). What changes is the local map in the SATURATED mode: with the
foldback P_ref = P0 (1 - kp (|z| - IMAX) / IMAX) the frequency equation sees P_eff = P - P_ref, so
    d P_eff = d P + (P0 kp / IMAX) d|z|,   d|z| = (zr dzr + zi dzi) / |z|            (saturated mode only)
which adds a restoring term exactly where the limiter removed it. The unsaturated mode is unchanged (P_ref = P0).
Both modes enter the same sector hull, so one quadratic V covers the switch.
Usage: python certify_fb.py <net> <kp> (kp = 0 reproduces the default model)
Output: certify_fb_<net>_kp<kp>.json
"""
import json, sys, time, pathlib
import numpy as np
from mpmath import iv
import common as C
import lure_fleet as lf          # from verify/fleet (common.py puts it on the path)
import fastsim as fs

net = sys.argv[1]; KP = float(sys.argv[2])
S = C.setup(net); fm = S["fm"]; n = S["n"]
iv.dps = 30
H = np.full(n, 3.0); D = np.full(n, 15.0)
DDS = [0.005, 0.01, 0.02, 0.04]; DVS = [0.002, 0.004, 0.008, 0.016, 0.032]


def jac_fb(d, vr, vi, mode):
    rows = lf._jac_iv(d, vr, vi, mode)
    if rows is None or mode == "u" or KP == 0:
        return rows
    E, XV, IM = iv.mpf(fm.E), iv.mpf(fm.XV), iv.mpf(fm.IMAX)
    c, s = iv.cos(d), iv.sin(d)
    wr = E * c - vr; wi = E * s - vi
    zr, zi = wi / XV, -wr / XV
    m = iv.sqrt(zr ** 2 + zi ** 2)
    lo = max(float(m.a), fm.IMAX)
    m = iv.mpf([lo, max(lo, float(m.b))])
    dz = [(E * c / XV, E * s / XV), (iv.mpf(0), 1 / XV), (-1 / XV, iv.mpf(0))]
    g = iv.mpf(KP) / IM           # P0 = 1
    rows[0] = [rows[0][j] + g * (zr * dz[j][0] + zi * dz[j][1]) / m for j in range(3)]
    return rows


def local_sector(d0, vr0, vi0, dd, dv, nd=24, nv=10):
    lo = np.full((3, 3), np.inf); hi = np.full((3, 3), -np.inf)
    eD = np.linspace(d0 - dd, d0 + dd, nd + 1); eR = np.linspace(vr0 - dv, vr0 + dv, nv + 1); eI = np.linspace(vi0 - dv, vi0 + dv, nv + 1)
    nsat = 0
    for a in range(nd):
        Dd = iv.mpf([eD[a], eD[a + 1]])
        for b in range(nv):
            R = iv.mpf([eR[b], eR[b + 1]])
            for c in range(nv):
                I_ = iv.mpf([eI[c], eI[c + 1]])
                m = lf._mag_iv(Dd, R, I_)
                modes = (["u"] if float(m.a) <= fm.IMAX else []) + (["s"] if float(m.b) >= fm.IMAX else [])
                for md in modes:
                    J = jac_fb(Dd, R, I_, md)
                    if J is None: continue
                    if md == "s": nsat += 1
                    for r in range(3):
                        for q in range(3):
                            lo[r, q] = min(lo[r, q], float(J[r][q].a)); hi[r, q] = max(hi[r, q], float(J[r][q].b))
    return lo, hi, nsat


if __name__ == "__main__":
    t_start = time.time()
    opts = np.array([4, 0, 0, 0, 0, KP]) if KP > 0 else None
    Z, Vth = S["Z"], S["Vth"]
    x, r = fs.equilibrium(1.0, Z, Vth, opts)
    log = []; proved = []
    for dd in DDS:
        for dv in DVS:
            t0 = time.time()
            sec = [local_sector(x[i], x[2 * n + i], x[3 * n + i], dd, dv) for i in range(n)]
            nsat = [s[2] for s in sec]; sec = [s[:2] for s in sec]
            A, B, Cm, a, kk, boxes = lf.build(x, H, D, Z, sec, dd, dv)
            vt = lf.vertex_test(A, B, Cm, kk)
            rec = dict(dd=dd, dv=dv, saturated_subboxes=nsat, channels=int(len(kk)), vertex_max_real=vt)
            if vt < 0:
                sol, st = lf.solve(A, B, Cm, kk, boxes); rec["solver"] = st
                if sol is not None:
                    rec.update(lf.verify(A, B, Cm, kk, boxes, sol["P"], sol["lam"]))
                    if rec.get("ok"): proved.append((rec, sol))
            else:
                rec["solver"] = "skipped (vertex test failed)"
            rec["ok"] = bool(rec.get("ok", False)); rec["seconds"] = round(time.time() - t0, 1)
            print(json.dumps(rec), flush=True); log.append(rec)
    # certified CCT: first exit of the float RK4 fault-on trajectory (with the same foldback) from a proved set
    faults = []
    for fname in ("sag 0.05", "sag 0.3", "sag 0.5", "bus inv1", "bus inv2"):
        Zf, Vf = S["faults"][fname]
        t, X = fs.trajectory(x, 1.0, H, D, Zf, Vf, Z, Vth, Tf=1.0, T=0.02, every=1, opts=opts, dt=1e-5)
        X = X[np.isfinite(X).all(1)]
        best = 0.0; bb = None
        for rec, sol in proved:
            c = lf.cert_cct(sol["P"], X, x, 1e-5)[0]
            if c > best: best, bb = c, (rec["dd"], rec["dv"])
        faults.append(dict(fault=fname, certified_cct_s=best, with_box=bb))
        print(faults[-1], flush=True)
    cct = []
    for fname in ("sag 0.05", "sag 0.3", "sag 0.5", "bus inv1", "bus inv2"):
        cct.append(float(C.fleet_cct(S, fname, H[None], D[None], opts)[0]))
    for f, c in zip(faults, cct): f["simulated_cct_s"] = c
    out = dict(network=net, kp=KP, H=H.tolist(), D=D.tolist(), beta=lf.BETA, eq_residual=r, box_sweep=log, faults=faults,
               n_proved=len(proved), n_boxes=len(log), proved_with_saturation=sum(1 for rr, _ in proved if sum(rr["saturated_subboxes"]) > 0),
               seconds=time.time() - t_start)
    json.dump(out, open(C.HERE / f"certify_fb_{net}_kp{KP:g}.json", "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != "box_sweep"}))
