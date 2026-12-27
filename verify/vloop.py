"""When does the 2-state certificate stay sound for a 3-state model with a voltage loop? A composite (singular
perturbation / ISS) Lyapunov proof with an explicit tau_star per cell.

3-state family (EMF magnitude E is now a state; everything else is verify/model.py):
    delta' = W0 w,   2H w' = P0 - P(delta, E, Vg) - D w,   tau_v E' = E_ref(t) - E,   E(0) = 1,
where the voltage controller may drive the reference anywhere in [E_MIN, E_MAX] while the fault is on (any signal: a
voltage-error loop, a boost, or the anti-windup variant that holds the reference while the current limiter is
active), and E_ref = 1 after clearing. With E_MIN <= 1 <= E_MAX, E(t) stays in [E_MIN, E_MAX] for every tau_v.

Composite function: V3 = W(delta, w) + c (E - 1)^2, with W = H w^2 + V(delta) the 2-state energy (E = 1, the same
potential as cells3d.py) and c = L_E^2 tau_v / (8 D).  After clearing, with |P(delta, E, 1) - P(delta, 1, 1)| <=
L_E |E - 1| (L_E: analytic Lipschitz bound in E over the cell, below),
    dW/dt = -D w^2 + w (P(delta, 1, 1) - P(delta, E, 1)) <= L_E^2 (E - 1)^2 / (4 D),
    d/dt c (E - 1)^2 = -2 c (E - 1)^2 / tau_v = -L_E^2 (E - 1)^2 / (4 D),
so dV3/dt <= 0. Hence W(t) <= V3(t) <= W(t_c) + c (E(t_c) - 1)^2 for all t after clearing, and if the right side is
< 0 the angle never reaches u_lo or delta_L (same barrier argument as joint.py). This holds for every tau_v with
    tau_v < tau_star = 8 D_lo * m / (L_E^2 * dE^2),    m = -sup W over the clearing box,  dE = max |E - 1|.
The fault-on part is the validated interval integration of cells3d.py with E as a bounded time-varying input in
[E_MIN, E_MAX] (sound for every tau_v, since E(t) stays in that interval). A cell is reported with tau_star = min over
the steps up to its 2-state proved time T2 (cells3d.json, min over the fine Xg cells it contains); if some step before
T2 has m <= 0 the cell is NOT proved for any tau_v (reported as such).

L_E (Lipschitz of P in E at fixed delta, V, Xg): unsaturated |dP/dE| <= (2 E_hi + V) / |Z|; saturated (|I| = IMAX)
|P(E1) - P(E2)| <= IMAX |E1 - E2| + E_hi |I1 - I2| and the limiter map dE -> I has Lipschitz constant at most
1/|Z| + R / (|Z| Xmin) (as in cells.lipschitz_bound), with |dE1 - dE2| = |E1 - E2| at fixed delta. 5% extra.
Not covered: the integrator loop of the generalization study (it regulates Vt = 1 after clearing, so E does not
return to 1); see the comparison in RESULT_P2.md. Rounding is not directed.
"""
import math, json, pathlib, sys, time
import numpy as np
from model import W0, R, XV, IMAX
from cells3d import potential_box, lip_x, x_edges, H_, D_, VF_, INFL
from joint import potential_joint, G_sup

E_MIN, E_MAX = 1.0, 1.25          # reference range while the fault is on (E_MAX as in the generalization study)
DT = 2e-4
NE = 4                            # E slices in the fault-on power enclosure
NX = 4
HERE = pathlib.Path(__file__).parent


def pwE(d, Em, V, X):
    c = math.cos(d); s = math.sin(d)
    dr = Em * c - V; di = Em * s
    zi = XV + X; den = R * R + zi * zi
    ir = (dr * R + di * zi) / den; ii = (di * R - dr * zi) / den
    if ir * ir + ii * ii > IMAX * IMAX:
        xt = math.sqrt(max((dr * dr + di * di) / (IMAX * IMAX) - R * R, 0.0))
        den = R * R + xt * xt
        ir = (dr * R + di * xt) / den; ii = (di * R - dr * xt) / den
    return Em * (c * ir + s * ii)


def lip_d(xl, V, Ehi):
    """|dP/d delta| bound, cells.lipschitz_bound with E replaced by Ehi (bound grows with E)."""
    Zm = abs(complex(R, XV + xl)); Xmin = XV + xl
    return 1.05 * max(Ehi * (Ehi + V) / Zm + Ehi * Ehi / Zm, Ehi * IMAX + Ehi * Ehi / Zm + R * Ehi * Ehi / (Zm * Xmin))


def lip_E(xl, V, Ehi):
    Zm = abs(complex(R, XV + xl)); Xmin = XV + xl
    return 1.05 * max((2 * Ehi + V) / Zm, IMAX + Ehi * (1 / Zm + R / (Zm * Xmin)))


def P_enc(a, b, V, xl, xh, el, eh, Ld, Lx, Le):
    xs = [xl + (xh - xl) * i / NX for i in range(NX + 1)] if xh > xl else [xl]
    es = [el + (eh - el) * i / NE for i in range(NE + 1)] if eh > el else [el]
    vals = [pwE(d, e, V, x) for d in (a, b) for x in xs for e in es]
    pad = Ld * (b - a) / 2 + (Lx * (xh - xl) / (2 * NX) if xh > xl else 0.0) * (eh / 1.0) \
        + (Le * (eh - el) / (2 * NE) if eh > el else 0.0)
    return min(vals) - pad, max(vals) + pad


def f_enc(dl, dh, wl, wh, p0, hl, hh, dml, dmh, V, xl, xh, el, eh, Ld, Lx, Le):
    Pl, Ph = P_enc(dl, dh, V, xl, xh, el, eh, Ld, Lx, Le)
    dw = (dml * wl, dml * wh, dmh * wl, dmh * wh)
    nl = p0 - Ph - max(dw); nh = p0 - Pl - min(dw)
    c = (nl / (2 * hl), nl / (2 * hh), nh / (2 * hl), nh / (2 * hh))
    return W0 * wl, W0 * wh, min(c), max(c)


def box_run(hl, hh, dml, dmh, xl, xh, p0, Vf, pre, pot, T2, ehi_fn, iss_fn):
    """Fault-on enclosure up to T2 with E(t) in [1, ehi_fn(t + DT)] on the step [t, t + DT]; at every step the
    composite check sup W + iss_fn(t) < 0 on the step box. Returns (reached T2, smallest -sup W, always saturated)."""
    if pre is None or pot is None or T2 <= 0:
        return False, 0.0, False, 0.0
    eh_max = max(ehi_fn(T2), 1.0)
    Ld = lip_d(xl, Vf, eh_max); Lx = lip_x(xl); Le = lip_E(xl, Vf, eh_max)
    Zmax = abs(complex(R, XV + xh))
    dl, dh = pre["d0_lo"], pre["d0_hi"]; wl = wh = 0.0
    u_lo, dL = pot["u_lo"], pot["delta_L"]
    t = 0.0; k = 0; mmin = np.inf; sat = True
    while t < T2 - 1e-12:
        el, eh = 1.0, ehi_fn(t + DT)
        fl = f_enc(dl, dh, wl, wh, p0, hl, hh, dml, dmh, Vf, xl, xh, el, eh, Ld, Lx, Le)
        Bdl, Bdh = dl + min(0, DT * fl[0]), dh + max(0, DT * fl[1])
        Bwl, Bwh = wl + min(0, DT * fl[2]), wh + max(0, DT * fl[3])
        for _ in range(30):
            g = f_enc(Bdl, Bdh, Bwl, Bwh, p0, hl, hh, dml, dmh, Vf, xl, xh, el, eh, Ld, Lx, Le)
            nd = (dl + min(0, DT * g[0]), dh + max(0, DT * g[1])); nw = (wl + min(0, DT * g[2]), wh + max(0, DT * g[3]))
            if nd[0] >= Bdl and nd[1] <= Bdh and nw[0] >= Bwl and nw[1] <= Bwh:
                break
            pd = 0.1 * (nd[1] - nd[0]) + 1e-12; pw_ = 0.1 * (nw[1] - nw[0]) + 1e-15
            Bdl, Bdh = min(Bdl, nd[0] - pd), max(Bdh, nd[1] + pd)
            Bwl, Bwh = min(Bwl, nw[0] - pw_), max(Bwh, nw[1] + pw_)
        else:
            return False, 0.0, False, t
        if not (Bdl > dL and Bdh < u_lo):
            return False, 0.0, False, t
        Wsup = hh * max(Bwl ** 2, Bwh ** 2) + G_sup(pot, Bdl, Bdh)
        if not Wsup + iss_fn(t) < 0.0:
            return False, 0.0, False, t
        mmin = min(mmin, -Wsup)
        # saturation check for the anti-windup variant (E = 1): |I_unlimited| >= |e^{jd} - Vf| / |Z|max, and
        # |e^{jd} - Vf| is smallest at the angle of the box closest to 0
        dmin = 0.0 if Bdl <= 0.0 <= Bdh else min(abs(Bdl), abs(Bdh))
        if math.sqrt(1 + Vf * Vf - 2 * Vf * math.cos(min(dmin, math.pi))) / Zmax <= IMAX:
            sat = False
        dl, dh = dl + DT * g[0], dh + DT * g[1]
        wl, wh = wl + DT * g[2], wh + DT * g[3]
        k += 1; t = k * DT
    return True, mmin, sat, T2


TAU_EDGES = [1e-3, 2e-3, 5e-3, 1e-2, 2e-2, 5e-2, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0]   # last interval is [5 s, infinity)
Q = 0.9                           # a tau_v range counts as covered when its proved time is at least Q * T2


def cell_result(hl, hh, dml, dmh, xl, xh, p0, Vf, pre, pot, T2_table):
    """T2: the 2-state proved time of this cell with the same enclosure (E = 1). T2 is the edge of that proof, so a
    perturbed model can at best come close to it; each tau_v class gets its own proved time T3.
    fast: every tau_v in (0, tau_star]: E anywhere in [1, E_MAX] during the fault, composite term c (E - 1)^2 with
          c = L^2 tau_v / (8 D); tau_star from the smallest margin up to Q T2 (0 if Q T2 is not reached).
    slow: tau_v in [t1, t2]: E <= 1 + dE (1 - exp(-t / t1)) and c <= L^2 t2 / (8 D); tau_min = smallest edge from
          which every higher interval reaches Q T2.
    aw:   anti-windup (reference held while the limiter is active): proved for every tau_v if the E = 1 enclosure is
          saturated at every step up to T2 (then E = 1 until clearing and after it)."""
    run = lambda T, eh, iss: box_run(hl, hh, dml, dmh, xl, xh, p0, Vf, pre, pot, T, eh, iss)
    one, zero = (lambda t: 1.0), (lambda t: 0.0)
    T2 = run(0.25, one, zero)[3]
    dE = E_MAX - 1.0
    LeP = lip_E(xl, 1.0, E_MAX)
    T3_fast = run(0.25, lambda t: E_MAX, zero)[3]
    tau_star = 0.0
    if T2 > 0 and T3_fast >= Q * T2 - 1e-12:
        m = run(Q * T2, lambda t: E_MAX, zero)[1]
        tau_star = 8.0 * dml * m / (LeP ** 2 * dE ** 2)
    aw = run(T2, one, zero)[2] if T2 > 0 else False
    T3_slow = []
    edges = TAU_EDGES + [math.inf]
    for t1, t2 in zip(edges[:-1], edges[1:]):
        if math.isinf(t2):   # tau (1 - exp(-t / tau))^2 <= t^2 / tau <= t^2 / t1
            ehi = lambda t, t1=t1: 1.0 + dE * min(1.0, t / t1)
            iss = lambda t, t1=t1: LeP ** 2 * dE ** 2 * (t + DT) ** 2 / (t1 * 8.0 * dml)
        else:
            ehi = lambda t, t1=t1: 1.0 + dE * (1.0 - math.exp(-t / t1))
            iss = lambda t, t1=t1, t2=t2: LeP ** 2 * t2 * (dE * (1.0 - math.exp(-(t + DT) / t1))) ** 2 / (8.0 * dml)
        T3_slow.append(run(0.25, ehi, iss)[3])
    good = [T2 > 0 and x >= Q * T2 - 1e-12 for x in T3_slow]
    i = len(good)
    while i > 0 and good[i - 1]:
        i -= 1
    tau_min = TAU_EDGES[i] if i < len(good) else None
    return dict(T2=T2, T2_table=float(T2_table), T3_fast=T3_fast, tau_star=tau_star, aw_proved=bool(aw),
                T3_slow=T3_slow, tau_min=tau_min)


P0 = 1.0


def task(job):
    xl, xh, T2cell = job
    xl_, xh_ = xl * (1 - INFL), xh * (1 + INFL)
    pre = potential_box(xl_, xh_, P0, P0)
    pot = potential_joint(xl_, xh_, P0, P0)
    return [[[cell_result(H_[j], H_[j + 1], D_[k], D_[k + 1], xl_, xh_, P0, vf, pre, pot, T2cell[j][k][v])
              for v, vf in enumerate(VF_)] for k in range(len(D_) - 1)] for j in range(len(H_) - 1)]


def coarse_T2(nsub=4):
    """2-state proved time on coarse Xg cells: min over the fine cells3d.json cells inside each coarse cell."""
    A = json.load(open(HERE / "cells3d.json"))
    fine = np.array(A["cell"]); fx = np.array(A["x_edges"]); cx = x_edges(nsub)
    out = []
    for a, b in zip(cx[:-1], cx[1:]):
        idx = [i for i in range(len(fx) - 1) if fx[i] >= a - 1e-12 and fx[i + 1] <= b + 1e-12]
        out.append(fine[idx].min(axis=0))
    return cx, np.array(out)


if __name__ == "__main__":
    from multiprocessing import Pool
    cx, T2 = coarse_T2()
    jobs = [(cx[i], cx[i + 1], T2[i].tolist()) for i in range(len(cx) - 1)]
    t0 = time.time()
    with Pool(8) as pool:
        res = list(pool.imap(task, jobs, chunksize=1))
    out = dict(what="voltage-loop family vs the 2-state certificate, per (Xg, H, D) cell and sag depth: fast side "
                    "(every tau_v <= tau_star), slow side (every tau_v >= tau_min), anti-windup variant",
               E_MIN=E_MIN, E_MAX=E_MAX, P0=P0, x_edges=cx, scr_edges=[(1.0 / x if x > 0 else None) for x in cx],
               H=H_, D=D_, VF=VF_, dt=DT, tau_edges=TAU_EDGES, Q=Q, T2_table=T2.tolist(), cells=res, seconds=time.time() - t0)
    json.dump(out, open(HERE / "vloop.json", "w"), indent=1)
    flat = [c for a in res for b in a for d in b for c in d]
    print(f"{len(flat)} cell-sags; fast side covered {sum(c['tau_star'] > 0 for c in flat)}; anti-windup proved "
          f"{sum(c['aw_proved'] for c in flat)}; slow side covered {sum(c['tau_min'] is not None for c in flat)}; "
          f"{time.time() - t0:.0f}s")
