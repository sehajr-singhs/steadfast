"""Step 3: piecewise (two-mode) Lur'e certificate, limiter inside, with and without current-limit P foldback.
Re-proved in interval arithmetic.

Why the monolithic certificate failed with the limiter: verify/fleet/lure_fleet.py (and certify_fb.py here) enclose
every Jacobian ENTRY over both modes at once, so the hull contains matrices that mix unsaturated and saturated entries
and the vertex test fails. Here the two modes are kept apart:
  per inverter i and box, interval enclosures (mpmath.iv, 24 x 10 x 10 sub-boxes) of the local Jacobian separately in
  the unsaturated mode, box_u = [c_u - w_u, c_u + w_u], and in the saturated mode, box_s = [c_s - w_s, c_s + w_s]
  (only sub-boxes that reach |z| >= IMAX contribute to box_s). The local map is Lipschitz and piecewise smooth, so by
  the integral mean value theorem its increment from x* is J_bar (x - x*) with J_bar in conv(box_u U box_s), and
      conv(box_u U box_s)  is inside  { c_u + lambda (c_s - c_u) + delta : lambda in [0, 1], |delta| <= w }, w = max(w_u, w_s).
  delta: one sector channel per entry (width 2 w). lambda_i: polytopic, one vertex system per lambda in {0, 1}^(limited
  inverters), solved with ONE common P and ONE common multiplier vector (the P-form LMI is affine in A for fixed P and
  multipliers, so it then holds for every lambda in [0, 1]); each vertex is checked in interval arithmetic.
  (build_pw(poly=False) keeps an older variant with one [0, 1] sector channel per singular direction of c_s - c_u.)
  Saturated mode with foldback (opts mode 4): P_eff = P - P_ref, P_ref = P0 (1 - kp (|z| - IMAX) / IMAX), so its row
  gains + (P0 kp / IMAX) d|z| (certify_fb.jac_fb). That is the term that makes the saturated mode dissipative
  (frozen saturated Jacobian: max real part +0.9 to +3.2 1/s without foldback, -1.26 to -1.34 with kp = 0.5, see
  frozen_modes.json).
Then the same P-form LMI (solve_poly: Clarabel; if it fails, the best margin is reported as a diagnostic), vertex pre-check on every vertex system and interval
Cholesky proof as lure_fleet.py (lf.vertex_test, lf.verify on every vertex system). Certified CCT = first exit of the fault-on trajectory (float RK4, dt 1e-5 s, same controller) from {V < 1}.
Usage: python certify_pw.py <net> <kp> [H D]   Output: certify_pw_<net>_kp<kp>[_H_D].json
"""
import json, sys, time, itertools
import numpy as np
from mpmath import iv
import common as C
import lure_fleet as lf
import fastsim as fs

net = sys.argv[1]; KP = float(sys.argv[2])
HH = float(sys.argv[3]) if len(sys.argv) > 3 else 3.0; DDm = float(sys.argv[4]) if len(sys.argv) > 4 else 15.0
S = C.setup(net); fm = S["fm"]; n = S["n"]
iv.dps = 30
H = np.full(n, HH); D = np.full(n, DDm)
DDS = [0.005, 0.01, 0.02, 0.04, 0.08]; DVS = [0.002, 0.004, 0.008, 0.016, 0.032]
if len(sys.argv) > 5: DDS = [float(v) for v in sys.argv[5].split(",")]; DVS = [float(v) for v in sys.argv[6].split(",")]


def jac_mode(d, vr, vi, mode):
    rows = lf._jac_iv(d, vr, vi, mode)
    if rows is None or mode == "u" or KP == 0:
        return rows
    E, XV, IM = iv.mpf(fm.E), iv.mpf(fm.XV), iv.mpf(fm.IMAX)
    c, s = iv.cos(d), iv.sin(d)
    zr, zi = (E * s - vi) / XV, -(E * c - vr) / XV
    m = iv.sqrt(zr ** 2 + zi ** 2)
    lo = max(float(m.a), fm.IMAX); m = iv.mpf([lo, max(lo, float(m.b))])
    dz = [(E * c / XV, E * s / XV), (iv.mpf(0), 1 / XV), (-1 / XV, iv.mpf(0))]
    g = iv.mpf(KP) / IM
    # P_ref = 1 - kp (m - IMAX)/IMAX is clipped at 0 for m >= IMAX (1 + 1/kp); there its slope is 0: enclose both
    mz = fm.IMAX * (1 + 1 / KP)
    if float(m.b) <= mz:
        gg = g
    elif float(m.a) >= mz:
        gg = iv.mpf(0)
    else:
        gg = iv.mpf([0, float(g.b)])
    rows[0] = [rows[0][j] + gg * (zr * dz[j][0] + zi * dz[j][1]) / m for j in range(3)]
    return rows


def mode_sectors(d0, vr0, vi0, dd, dv, nd=24, nv=10):
    out = {"u": [np.full((3, 3), np.inf), np.full((3, 3), -np.inf), 0], "s": [np.full((3, 3), np.inf), np.full((3, 3), -np.inf), 0]}
    eD = np.linspace(d0 - dd, d0 + dd, nd + 1); eR = np.linspace(vr0 - dv, vr0 + dv, nv + 1); eI = np.linspace(vi0 - dv, vi0 + dv, nv + 1)
    for a in range(nd):
        Dd = iv.mpf([eD[a], eD[a + 1]])
        for b in range(nv):
            R = iv.mpf([eR[b], eR[b + 1]])
            for c in range(nv):
                I_ = iv.mpf([eI[c], eI[c + 1]])
                m = lf._mag_iv(Dd, R, I_)
                for md in (["u"] if float(m.a) <= fm.IMAX else []) + (["s"] if float(m.b) >= fm.IMAX else []):
                    J = jac_mode(Dd, R, I_, md)
                    if J is None: continue
                    o = out[md]; o[2] += 1
                    for r in range(3):
                        for q in range(3):
                            o[0][r, q] = min(o[0][r, q], float(J[r][q].a)); o[1][r, q] = max(o[1][r, q], float(J[r][q].b))
    return out


def build_pw(H, D, Z, msec, dd, dv, poly=True):
    k = 4 * n
    iD, iW, iR, iI = (lambda i: i), (lambda i: n + i), (lambda i: 2 * n + i), (lambda i: 3 * n + i)
    A = np.zeros((k, k))
    for i in range(n):
        A[iD(i), iW(i)] = fm.W0; A[iW(i), iW(i)] = -D[i] / (2 * H[i])
        A[iR(i), iR(i)] = -1 / fm.TAU; A[iI(i), iI(i)] = -1 / fm.TAU

    def outcol(i, kind):
        b = np.zeros(k)
        if kind == 0: b[iW(i)] = -1 / (2 * H[i])
        elif kind == 1: b[2 * n:3 * n] = Z[:, i].real / fm.TAU; b[3 * n:] = Z[:, i].imag / fm.TAU
        else: b[2 * n:3 * n] = -Z[:, i].imag / fm.TAU; b[3 * n:] = Z[:, i].real / fm.TAU
        return b

    def inrow(i, q):
        c = np.zeros(k); c[[iD(i), iR(i), iI(i)][q]] = 1.0; return c
    Bs, Cs, kk = [], [], []
    info = []; dcs = []
    for i in range(n):
        u, s = msec[i]["u"], msec[i]["s"]
        cu = (u[0] + u[1]) / 2; wu = (u[1] - u[0]) / 2
        if s[2] > 0:
            cs = (s[0] + s[1]) / 2; ws = (s[1] - s[0]) / 2
            w = np.maximum(wu, ws); dc = cs - cu
        else:
            w = wu; dc = np.zeros((3, 3))
        lo = cu - w
        # widen lo/w outward by one ulp-scale so float rounding of c -/+ w never shrinks the enclosure
        lo = np.nextafter(lo, -np.inf); w2 = np.nextafter(2 * w, np.inf) + 1e-15
        for r in range(3):
            for q in range(3):
                b, c = outcol(i, r), inrow(i, q)
                A += lo[r, q] * np.outer(b, c)
                if w2[r, q] > 1e-12:
                    Bs.append(b); Cs.append(c); kk.append(w2[r, q] + 0.0)
        dcs.append(dc if s[2] > 0 else None)
        if s[2] > 0 and not poly:
            U, sig, Vt = np.linalg.svd(dc)
            # exact reconstruction check: the lambda channels must reproduce dc; the residual goes into the delta widths
            resid = dc - (U * sig) @ Vt
            for kq in range(3):
                if sig[kq] < 1e-12: continue
                b = sum(U[r, kq] * sig[kq] * outcol(i, r) for r in range(3))
                c = sum(Vt[kq, q] * inrow(i, q) for q in range(3))
                Bs.append(b); Cs.append(c); kk.append(1.0)
            for r in range(3):
                for q in range(3):
                    if abs(resid[r, q]) > 0:
                        Bs.append(outcol(i, r)); Cs.append(inrow(i, q)); kk.append(2 * abs(resid[r, q]) + 1e-15)
                        A -= abs(resid[r, q]) * np.outer(outcol(i, r), inrow(i, q))
        info.append(dict(n_sub_u=int(u[2]), n_sub_s=int(s[2]), mode_gap=float(np.abs(dc).max())))
    boxes = [(inrow(i, 0), dd) for i in range(n)] + [(inrow(i, 1), dv) for i in range(n)] + [(inrow(i, 2), dv) for i in range(n)]
    if not poly:
        return [A], np.array(Bs).T, np.array(Cs), np.array(kk), boxes, info
    # polytopic: one A per vertex lambda in {0, 1}^(saturating inverters); J_i = c_u + lambda_i (c_s - c_u) + delta_i
    sat = [i for i in range(n) if dcs[i] is not None]
    As = []
    for bits in itertools.product((0, 1), repeat=len(sat)):
        Av = A.copy()
        for i, bt in zip(sat, bits):
            if bt:
                for r in range(3):
                    for q in range(3):
                        Av += dcs[i][r, q] * np.outer(outcol(i, r), inrow(i, q))
        As.append(Av)
    return As, np.array(Bs).T, np.array(Cs), np.array(kk), boxes, info


def solve_poly(As, B, Cm, kk, boxes, beta=lf.BETA, eps=1e-6, tsc=100.0):
    """lf.solve with one common P and one common multiplier vector for every vertex A (the LMI is affine in A for
    fixed P and multipliers, so it then holds on the whole convex hull)."""
    import cvxpy as cp
    k = As[0].shape[0]; m = B.shape[1]
    sv = lf.scaling(n, boxes[0][1], boxes[-1][1]); Sm = np.diag(sv); Si = np.diag(1 / sv)
    Bs_, Cs_ = Sm @ B / tsc, Cm @ Si
    P = cp.Variable((k, k), symmetric=True); lam = cp.Variable(m)
    X = P @ Bs_ + Cs_.T @ cp.diag(cp.multiply(kk, lam))
    cons = [lam >= 1e-9]
    for A in As:
        Asc = Sm @ A @ Si / tsc
        L = cp.bmat([[Asc.T @ P + P @ Asc + (beta / tsc) * P, X], [X.T, -2 * cp.diag(lam)]])
        cons.append(0.5 * (L + L.T) << -eps * np.eye(k + m))
    for (cv, mm) in boxes:
        c_ = (Si @ cv).reshape(-1, 1)
        cons.append(cp.bmat([[np.array([[mm ** 2 * (1 - 1e-4)]]), c_.T], [c_, P]]) >> 0)
    prob = cp.Problem(cp.Minimize(cp.trace(P)), cons)
    st = None
    try:
        prob.solve(solver="CLARABEL", max_iter=300); st = f"CLARABEL:{prob.status}"
    except Exception:
        st = "CLARABEL:solver_error"
    if P.value is None or prob.status not in ("optimal", "optimal_inaccurate"):
        # diagnostic only: largest margin t with every vertex LMI <= -t I under trace(P) <= 1e3 (scaled units).
        # Negative t: no certificate of this form was found (solver evidence, not a proof of infeasibility).
        tt = cp.Variable(); cons2 = [c for c in cons]
        cons2 = [lam >= 1e-9]
        for A in As:
            Asc = Sm @ A @ Si / tsc
            L = cp.bmat([[Asc.T @ P + P @ Asc + (beta / tsc) * P, X], [X.T, -2 * cp.diag(lam)]])
            cons2.append(0.5 * (L + L.T) << -tt * np.eye(k + m))
        for (cv, mm) in boxes:
            c_ = (Si @ cv).reshape(-1, 1)
            cons2.append(cp.bmat([[np.array([[mm ** 2 * (1 - 1e-4)]]), c_.T], [c_, P]]) >> 0)
        cons2 += [tt <= 1, cp.trace(P) <= 1e3]
        try:
            pr2 = cp.Problem(cp.Maximize(tt), cons2); pr2.solve(solver="CLARABEL", max_iter=300)
            st += f"; margin {float(tt.value):.3g}" if tt.value is not None else f"; margin {pr2.status}"
        except Exception:
            st += "; margin solver_error"
        return None, st
    if P.value is None or prob.status not in ("optimal", "optimal_inaccurate"):
        return None, st
    Po = Sm @ (0.5 * (P.value + P.value.T)) @ Sm; Po = 0.5 * (Po + Po.T)
    lamo = np.maximum(np.asarray(lam.value).reshape(-1), 1e-12) * tsc
    Pinv = np.linalg.inv(Po)
    worst = max(float(cv @ Pinv @ cv) / mm ** 2 for (cv, mm) in boxes)
    if worst > 1 - 1e-4:
        w = worst / (1 - 1e-4); Po = Po * w; lamo = lamo * w
    return dict(P=Po, lam=lamo), st


if __name__ == "__main__":
    t_start = time.time()
    opts = np.array([4, 0, 0, 0, 0, KP], float) if KP > 0 else None
    Z, Vth = S["Z"], S["Vth"]
    x, r = fs.equilibrium(1.0, Z, Vth, opts)
    log = []; proved = []
    for dd in DDS:
        for dv in DVS:
            t0 = time.time()
            ms = [mode_sectors(x[i], x[2 * n + i], x[3 * n + i], dd, dv) for i in range(n)]
            As, B, Cm, kk, boxes, info = build_pw(H, D, Z, ms, dd, dv)
            vt = max(lf.vertex_test(A, B, Cm, kk, samples=max(200, 2000 // len(As))) for A in As)
            rec = dict(dd=dd, dv=dv, n_vertex_systems=len(As), saturated_subboxes=[q["n_sub_s"] for q in info], mode_gap=[q["mode_gap"] for q in info],
                       channels=int(len(kk)), vertex_max_real=vt)
            if vt < 0:
                sol, st = solve_poly(As, B, Cm, kk, boxes); rec["solver"] = st
                if sol is not None:
                    vs = [lf.verify(A, B, Cm, kk, boxes, sol["P"], sol["lam"]) for A in As]
                    rec.update({k_: all(v[k_] for v in vs) for k_ in ("lmi_neg_def", "P_pos_def", "boxes_ok", "lam_pos", "ok")})
                    rec["worst_box_use"] = max(v["worst_box_use"] for v in vs)
                    if rec.get("ok"): proved.append((rec, sol))
            else:
                rec["solver"] = "skipped (vertex test failed)"
            rec["ok"] = bool(rec.get("ok", False)); rec["seconds"] = round(time.time() - t0, 1)
            print(json.dumps(rec), flush=True); log.append(rec)
    faults = []
    FL = ("sag 0.05", "sag 0.3", "sag 0.5", "bus inv1", "bus inv2")
    for fname in FL:
        Zf, Vf = S["faults"][fname]
        t, X = fs.trajectory(x, 1.0, H, D, Zf, Vf, Z, Vth, Tf=1.0, T=0.02, every=1, opts=opts, dt=1e-5)
        X = X[np.isfinite(X).all(1)]
        best = 0.0; bb = None
        for rec, sol in proved:
            c = lf.cert_cct(sol["P"], X, x, 1e-5)[0]
            if c > best: best, bb = c, (rec["dd"], rec["dv"])
        faults.append(dict(fault=fname, certified_cct_s=best, with_box=bb))
    for f in faults:
        f["simulated_cct_s"] = float(C.fleet_cct(S, f["fault"], H[None], D[None], opts)[0])
        print(f, flush=True)
    out = dict(network=net, kp=KP, H=H.tolist(), D=D.tolist(), beta=lf.BETA, eq_residual=r, box_sweep=log, faults=faults,
               n_proved=len(proved), n_boxes=len(log),
               proved_with_saturation=sum(1 for rr, _ in proved if sum(rr["saturated_subboxes"]) > 0),
               largest_proved_with_saturation=max([(rr["dd"], rr["dv"]) for rr, _ in proved if sum(rr["saturated_subboxes"]) > 0], default=None,
                                                  key=lambda t: t[0] * t[1]),
               seconds=time.time() - t_start)
    tag = f"certify_pw_{net}_kp{KP:g}" + ("" if len(sys.argv) <= 3 else f"_H{HH:g}_D{DDm:g}")
    json.dump(out, open(C.HERE / f"{tag}.json", "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != "box_sweep"}))
