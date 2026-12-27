"""Fast voltage loops: a two-timescale (singular perturbation) certificate for the 3-state EMF-lag model.

Model (everything else is verify/model.py):
    delta' = W0 w,   2H w' = P0 - P(delta, E, Vg) - D w,   tau_v E' = h(delta, Vg) - E,
with the current limiter of model.py acting on the EMF E. h is the quasi-steady-state EMF of a terminal-voltage
regulator with Vref = 1 pu: the E at which the terminal voltage Vt = |Vg + (R + j Xg) I| would be 1 pu with the
limiter inactive, clipped to [E_LO, E_HI] = [0.5, 1.25] (the EMF range of the generalization study). In closed form,
with Z2 = R^2 + (XV + Xg)^2, N = Z2 - XV^2 Vg^2, K = (R^2 + Xg^2) N, b = XV Vg (Xg cos d + R sin d):
    h_u = N / (sqrt(b^2 + K) + b)       (the positive root of |j XV Vg + (R + j Xg) E e^{jd}|^2 = Z2),
    dh_u/dd = -b_d h_u / sqrt(b^2 + K), b_d = XV Vg (R cos d - Xg sin d).
tau_v E' = h - E is a first-order loop of time constant tau_v toward h; E starts at h(ds, 1) (pre-fault
equilibrium of the reduced model), h is evaluated at Vg = Vf while the fault is on and at Vg = 1 after clearing.

Reduced (slow) model: E = h(delta, Vg), power P_h(d) = P(d, h(d, Vg), Vg). Its energy W_h = H w^2 + V_h(d),
V_h(d) = -(1/W0) int_d^{u_lo} (P_h(s, 1) - P0) ds, built from interval enclosures of P_h (verify/iv.py), exactly as
cells3d.py / joint.py build W for E = 1 (bracket of ds, u_lo, G >= V_h, Vlow <= V_h, left barrier delta_L).

Composite function (Kokotovic): V_eps = W_h + c e^2, e = E - h(delta, 1)   (= (1 - d) W_h + d e^2 up to the
factor 1 / (1 - d), d / (1 - d) = c). After clearing, with L >= |dP/dE| and a >= W0 |dh/dd| on a region R of angles
and EMF values the state cannot leave,
    dW_h/dt = -D w^2 + w (P_h(d) - P(d, E)) <= -D w^2 + L |w| |e|          (slow flow + interaction)
    d(e^2)/dt = -2 e^2 / tau_v - 2 e (dh/dd) W0 w <= -2 e^2 / tau_v + 2 a |e| |w|   (boundary layer + cross term)
    dV_eps/dt <= -D w^2 + (L + 2 c a) |w| |e| - (2 c / tau_v) e^2 <= 0   iff   (L + 2 c a)^2 <= 8 D c / tau_v.
For a > 0 the c that work form [c1, c2], c1 = 2 L^2 / (s + sqrt(s^2 - 16 a^2 L^2)), c2 = (s + sqrt(...)) / (8 a^2),
s = 8 D / tau_v - 4 a L, which exist iff tau_v <= D / (a L); for a = 0, c >= L^2 tau_v / (8 D). The condition is
monotone in tau_v, so one check at tau_star covers every tau_v in (0, tau_star].
Region: if V_eps(t_c) <= v < 0, the angle stays in R(v), the component of {Vlow <= v} around ds (its ends have
V_h >= Vlow > v), and E stays between its clearing value and h over R(v). a and L are taken over R(v) (so they
depend on c through v; c is found as the smallest fixed point, starting from c1 of the smallest region).
Fault-on: the validated first-order integration of cells3d.py with E as a bounded input:
  track: E in [h_f(B) - r, h_f(B) + r] on each step box B, r_{k+1} = exp(-DT/tau*) r_k + tau* (1 - exp(-DT/tau*)) A_k,
         A_k = W0 sup|dh_f/dd|(B) sup|w|(B), r on the step = max(r_k, tau* A_k), r_0 = sup |h_pre - h_f| at the start
         (|e|' <= -|e|/tau + |h'|; every bound grows with tau, so tau* covers (0, tau*]);
  band:  E anywhere in [E0_lo, E_HI] during the fault (E0_lo = lower bound of the pre-fault EMF), any signal.
At every step the clearing check: the box stays in (delta_L, u_lo) of the reduced potential and, with
e_c = sup |E - h(d, 1)| over the step, sup W_h(B) + c e_c^2 < 0 for a c that passes the region test above.
tau* = 0 means the reduced model itself (E = h at all times after the first step): T_red.
T2: the 2-state (E = 1) proved time of the same coarse cell with the same code (E = 1, cells3d potential).
Rounding: iv.py rounds outward by one ulp per operation (4 for sin/cos); the fault-on enclosure and the potential
tables of cells3d.py are not directed-rounded (as in the rest of the repo).
"""
import math, json, os, pathlib, sys, time
import numpy as np
import iv
from model import W0, R, XV, IMAX
from cells3d import potential_box, lip_x, x_edges, H_, D_, VF_, INFL, S, DS_, COARSE
from joint import potential_joint, G_sup
from vloop import P_enc, lip_d, lip_E

E_LO, E_HI = 0.5, 1.25
DT = 2e-4
TMAX = 0.25
NXS = 64                          # Xg slices for the reduced potential and the h tables
NXL = 4                           # Xg slices for the |dP/dE| table
LB_ANG = 5                        # S intervals per angle bin of the |dP/dE| table
NEB = 150                         # EMF bins of the |dP/dE| table over [E_LO, E_HI]
ANG_MIN = -1.6                    # tables are built for angles above this (entries below: no bound, never certified)
TAUS = [0.0, 0.001, 0.002, 0.005, 0.01, 0.02, 0.04, 0.06, 0.08, 0.1, 0.15, 0.2, 0.3]
FRACS = [0.9, 0.75, 0.5]
HERE = pathlib.Path(__file__).parent


# ----------------------------------------------------------------------------------------------- interval pieces
def h_iv(d, Vg, X):
    """Enclosure of h (clipped) and an upper bound of |dh/dd| for d, X intervals (arrays), Vg scalar."""
    Z2 = iv.add(iv.iv(R * R), iv.sqr(iv.add(iv.iv(XV), X)))
    N = iv.sub(Z2, iv.iv(XV * XV * Vg * Vg))
    K = iv.mul(iv.add(iv.iv(R * R), iv.sqr(X)), N)
    cd, sd = iv.cos(d), iv.sin(d)
    b = iv.scale(iv.add(iv.mul(X, cd), iv.scale(sd, R)), XV * Vg)
    bd = iv.scale(iv.sub(iv.scale(cd, R), iv.mul(X, sd)), XV * Vg)
    # h_u = N / f(b, K), f = sqrt(b^2 + K) + b increasing in b and K (written K / (sqrt(b^2 + K) - b) for b < 0)
    def f(bb, KK):
        rt = np.sqrt(bb * bb + KK)
        return np.where(bb >= 0, rt + bb, KK / (rt - bb))
    den_max = f(b[1], K[1]) * (1 + 1e-13); den_min = f(b[0], K[0]) * (1 - 1e-13)
    if np.any(den_min <= 0):
        raise ValueError("nonpositive denominator in h")
    hu_lo = N[0] / den_max * (1 - 1e-13); hu_hi = N[1] / den_min * (1 + 1e-13)
    h_lo = np.clip(hu_lo, E_LO, E_HI); h_hi = np.clip(hu_hi, E_LO, E_HI)
    rt_lo = iv.sqrt(iv.add(iv.sqr(b), K))[0]
    hd = np.nextafter(iv.absmax(bd) * np.minimum(hu_hi, E_HI) / rt_lo, np.inf)
    hd = np.where((hu_lo >= E_HI) | (hu_hi <= E_LO), 0.0, hd)
    return h_lo, h_hi, hd


def P_iv(d, E, Vg, X):
    """Enclosures of P and dP/dE (limiter of model.py) for d, E, X intervals, Vg scalar."""
    with np.errstate(all="ignore"):
        Xs = iv.add(iv.iv(XV), X)
        Z2 = iv.add(iv.iv(R * R), iv.sqr(Xs))
        cd, sd = iv.cos(d), iv.sin(d)
        E2 = iv.sqr(E)
        # unsaturated
        q = iv.sub(iv.scale(cd, R), iv.mul(Xs, sd))                      # R cos d - Xs sin d
        Pu = iv.div(iv.sub(iv.scale(E2, R), iv.scale(iv.mul(E, q), Vg)), Z2)
        PEu = iv.div(iv.sub(iv.scale(E, 2 * R), iv.scale(q, Vg)), Z2)
        # saturated
        M = iv.sub(iv.add(E2, iv.iv(Vg * Vg)), iv.scale(iv.mul(E, cd), 2 * Vg))
        Mpos = (np.maximum(M[0], 1e-12), np.maximum(M[1], 1e-12))
        Xt = iv.sqrt(iv.sub(iv.scale(Mpos, 1.0 / (IMAX * IMAX)), iv.iv(R * R)))
        Xt = (np.maximum(Xt[0], 1e-9), np.maximum(Xt[1], 1e-9))
        qs = iv.sub(iv.scale(cd, R), iv.mul(Xt, sd))
        Ns = iv.sub(iv.scale(E2, R), iv.scale(iv.mul(E, qs), Vg))
        Ps = iv.scale(iv.div(Ns, Mpos), IMAX * IMAX)
        ME = iv.sub(iv.scale(E, 2.0), iv.scale(cd, 2 * Vg))
        XtE = iv.div(ME, iv.scale(Xt, 2 * IMAX * IMAX))
        NE = iv.add(iv.sub(iv.scale(E, 2 * R), iv.scale(qs, Vg)), iv.scale(iv.mul(iv.mul(E, sd), XtE), Vg))
        PEs = iv.scale(iv.div(iv.sub(iv.mul(NE, Mpos), iv.mul(Ns, ME)), iv.sqr(Mpos)), IMAX * IMAX)
        lim = iv.scale(Z2, IMAX * IMAX)
        unsat = M[1] <= lim[0]
        sat = M[0] > lim[1]
    Plo = np.where(unsat, Pu[0], np.where(sat, Ps[0], np.minimum(Pu[0], Ps[0])))
    Phi = np.where(unsat, Pu[1], np.where(sat, Ps[1], np.maximum(Pu[1], Ps[1])))
    Lm = np.where(unsat, iv.absmax(PEu), np.where(sat, iv.absmax(PEs), np.maximum(iv.absmax(PEu), iv.absmax(PEs))))
    bad = ~unsat & ~(np.isfinite(Ps[0]) & np.isfinite(Ps[1]) & np.isfinite(PEs[0]) & np.isfinite(PEs[1]))
    Plo = np.where(bad, -np.inf, Plo); Phi = np.where(bad, np.inf, Phi); Lm = np.where(bad, np.inf, Lm)
    return Plo, Phi, Lm


# ----------------------------------------------------------------------------------------------- reduced potential
def base_tables(xl, xh):
    """P_h enclosure (Vg = 1), h tables (post-fault and every sag) and the |dP/dE| table over the Xg cell."""
    xs = np.linspace(xl, xh, NXS + 1)
    i_min = int(np.searchsorted(S, ANG_MIN))
    da, db = S[i_min:-1], S[i_min + 1:]
    nI = len(S) - 1; n = len(da)
    Plo = np.full(nI, -np.inf); Phi = np.full(nI, np.inf)
    hp_lo = np.full(nI, E_LO); hp_hi = np.full(nI, E_HI); hp_d = np.full(nI, np.inf)
    hf = {vf: [np.full(nI, E_LO), np.full(nI, E_HI), np.full(nI, np.inf)] for vf in VF_}
    pl_, ph_ = np.full(n, np.inf), np.full(n, -np.inf)
    a_lo, a_hi, a_d = np.full(n, np.inf), np.full(n, -np.inf), np.zeros(n)
    f_ = {vf: [np.full(n, np.inf), np.full(n, -np.inf), np.zeros(n)] for vf in VF_}
    for i in range(NXS):
        X = (np.full(n, xs[i]), np.full(n, xs[i + 1]))
        hl, hh_, hd = h_iv((da, db), 1.0, X)
        a_lo = np.minimum(a_lo, hl); a_hi = np.maximum(a_hi, hh_); a_d = np.maximum(a_d, hd)
        lo, hi, _ = P_iv((da, db), (hl, hh_), 1.0, X)
        pl_ = np.minimum(pl_, lo); ph_ = np.maximum(ph_, hi)
        for vf in VF_:
            p, q, r = h_iv((da, db), vf, X)
            f_[vf][0] = np.minimum(f_[vf][0], p); f_[vf][1] = np.maximum(f_[vf][1], q); f_[vf][2] = np.maximum(f_[vf][2], r)
    Plo[i_min:] = pl_; Phi[i_min:] = ph_
    hp_lo[i_min:] = a_lo; hp_hi[i_min:] = a_hi; hp_d[i_min:] = a_d
    for vf in VF_:
        for j in range(3):
            hf[vf][j][i_min:] = f_[vf][j]
    nb = nI // LB_ANG
    ea = np.linspace(E_LO, E_HI, NEB + 1)
    A = S[:-1:LB_ANG][:nb]; B = S[LB_ANG::LB_ANG][:nb]
    ok = A >= ANG_MIN
    Lt = np.full((nb, NEB), np.inf); Lt[ok] = 0.0
    xs2 = np.linspace(xl, xh, NXL + 1); m = int(ok.sum())
    for i in range(NXL):
        X = (np.full(m, xs2[i]), np.full(m, xs2[i + 1]))
        for k in range(NEB):
            _, _, Lm = P_iv((A[ok], B[ok]), (np.full(m, ea[k]), np.full(m, ea[k + 1])), 1.0, X)
            Lt[ok, k] = np.maximum(Lt[ok, k], Lm)
    return dict(Plo=Plo, Phi=Phi, hp_lo=hp_lo, hp_hi=hp_hi, hp_d=hp_d, hf=hf, Ltab=Lt, Lbins_E=ea)


def reduced_tables(base, pl, ph):
    """Reduced-model potential for the P0 cell [pl, ph] from base_tables()."""
    with np.errstate(invalid="ignore"):
        g = base["Plo"] - ph; gh = base["Phi"] - pl
    g = np.where(np.isnan(g), -np.inf, g); gh = np.where(np.isnan(gh), np.inf, gh)
    pot = potential_from_bounds(g, gh)
    if pot is None:
        return None
    pot.update(base)
    i0, i1 = ang_idx(pot["d0_lo"], pot["d0_hi"])
    pot["E0"] = (float(base["hp_lo"][i0:i1 + 1].min()), float(base["hp_hi"][i0:i1 + 1].max()))
    return pot


def potential_from_bounds(g, gh):
    """cells3d.potential_box + joint.potential_joint logic, from lower (g) and upper (gh) bounds of P_h - P0."""
    a = int(np.searchsorted(S, -0.5)) - 1
    if gh[a] >= 0:
        return None
    j = a
    while j < len(g) and gh[j] < 0:
        j += 1
    m = j
    while m < len(g) and not g[m] > 0:
        m += 1
    q = m
    while q < len(g) and g[q] > 0:
        q += 1
    if m >= len(g) or q == m:
        return None
    ds_lo, ds_hi = S[j], S[m]
    u = S[q]
    u_lo = -np.pi + np.floor((u + np.pi) / COARSE + 1e-9) * COARSE
    iu = int(np.floor((u_lo + np.pi) / DS_ + 1e-6))
    while S[iu] > u_lo:
        iu -= 1
    if iu <= m:
        return None
    G = np.full(len(S), np.inf)
    tail = np.concatenate([np.cumsum(g[:iu][::-1])[::-1], [0.0]])
    G[:iu + 1] = -tail * DS_ / W0
    Vlow = np.full(len(S), -np.inf)
    tail = np.concatenate([np.cumsum(gh[:iu][::-1])[::-1], [0.0]])
    Vlow[:iu + 1] = -tail * DS_ / W0
    i = int(np.floor((ds_lo + np.pi) / DS_))
    while i >= 0 and not Vlow[i] >= 0.0:
        i -= 1
    if i < 0:
        return None
    iL = i
    im = int(np.argmin(Vlow[iL:iu + 1])) + iL
    # suffix max on the left piece (iL..im) and prefix max on the right piece (im..iu): region queries by bisection
    left = Vlow[iL:im + 1][::-1]; left_max = np.maximum.accumulate(left)        # index 0 = im, going left
    right = Vlow[im:iu + 1]; right_max = np.maximum.accumulate(right)
    return dict(G=G, iu=iu, u_lo=float(S[iu]), ds_lo=float(ds_lo), ds_hi=float(ds_hi),
                d0_lo=float(ds_lo - COARSE - DS_), d0_hi=float(ds_hi), delta_L=float(S[iL]), iL=iL, im=im,
                left_max=left_max, right_max=right_max)


def ang_idx(a, b):
    i0 = max(int(math.floor((a + math.pi) / DS_)), 0)
    i1 = min(int(math.ceil((b + math.pi) / DS_)) - 1, len(S) - 2)
    return i0, max(i1, i0)


def region(pot, v):
    """Table-node index range [lo, hi] of the component of {Vlow <= v} around the minimum; None if v below it."""
    lm, rm = pot["left_max"], pot["right_max"]
    if lm[0] > v:
        return None
    nl = int(np.searchsorted(lm, v, side="right"))    # nodes im, im-1, ..., im-nl+1 have running max <= v
    nr = int(np.searchsorted(rm, v, side="right"))
    lo = pot["im"] - nl + 1; hi = pot["im"] + nr - 1
    # the next node on each side has Vlow > v (or is a barrier); the state stays strictly inside (lo - 1, hi + 1)
    return lo - 1, hi + 1


def post_check(pot, Dlo, tau, Wsup, el, eh, Bdl, Bdh):
    """Clearing check at one step for every tau_v in (0, tau]. Returns (ok, reason, info)."""
    i0, i1 = ang_idx(Bdl, Bdh)
    hpl = float(pot["hp_lo"][i0:i1 + 1].min()); hph = float(pot["hp_hi"][i0:i1 + 1].max())
    ec = max(eh - hpl, hph - el, 0.0)
    if tau == 0.0:
        return (Wsup < 0.0), ("energy" if Wsup >= 0 else "ok"), None
    if not Wsup < 0.0:
        return False, "energy", None
    c = 0.0
    for it in range(60):
        v = Wsup + c * ec * ec
        if not v < 0.0:
            return False, "iss", dict(c=c, ec=ec)
        rg = region(pot, v)
        if rg is None or not (S[rg[0]] <= Bdl and Bdh <= S[rg[1]]):
            return False, "region", dict(c=c)
        j0, j1 = max(rg[0], 0), min(rg[1], len(S) - 2)
        a = W0 * float(pot["hp_d"][j0:j1 + 1].max())
        Elo = min(el, float(pot["hp_lo"][j0:j1 + 1].min())); Ehi = max(eh, float(pot["hp_hi"][j0:j1 + 1].max()))
        b0, b1 = j0 // LB_ANG, min(j1 // LB_ANG, pot["Ltab"].shape[0] - 1)
        ea = pot["Lbins_E"]
        k0 = max(int(np.searchsorted(ea, Elo, side="right")) - 1, 0); k1 = min(int(np.searchsorted(ea, Ehi, side="left")) - 1, NEB - 1)
        L = float(pot["Ltab"][b0:b1 + 1, k0:k1 + 1].max())
        if not np.isfinite(L):
            return False, "lipschitz", None
        if a == 0.0:
            c1, c2 = L * L * tau / (8 * Dlo), math.inf
        else:
            s = 8 * Dlo / tau - 4 * a * L
            disc = s * s - 16 * a * a * L * L
            if s <= 0 or disc < 0:
                return False, "interconnection", dict(a=a, L=L, tau_limit=Dlo / (a * L), c=c)
            rt = math.sqrt(disc)
            c1, c2 = 2 * L * L / (s + rt), (s + rt) / (8 * a * a)
        if c1 <= c * (1 + 1e-12) + 1e-300 and c <= c2:
            return True, "ok", dict(c=c, a=a, L=L, ec=ec)
        if c > c2:
            return False, "interconnection", dict(a=a, L=L, tau_limit=Dlo / (a * L) if a > 0 else None, c=c)
        c = c1 * (1 + 1e-9)
    return False, "noconv", None


# ----------------------------------------------------------------------------------------------- fault-on run
def f_enc2(dl, dh, wl, wh, pl, ph, hl, hh, dml, dmh, V, xl, xh, el, eh, Ld, Lx, Le):
    Pl, Ph = P_enc(dl, dh, V, xl, xh, el, eh, Ld, Lx, Le)
    dw = (dml * wl, dml * wh, dmh * wl, dmh * wh)
    nl = pl - Ph - max(dw); nh = ph - Pl - min(dw)
    c = (nl / (2 * hl), nl / (2 * hh), nh / (2 * hl), nh / (2 * hh))
    return W0 * wl, W0 * wh, min(c), max(c)


def run(hl, hh, dml, dmh, xl, xh, pl, ph, Vf, pot, mode, tau):
    """Proved time. mode 'two' (E = 1, pot from joint.potential_joint), 'track' or 'band' (pot from reduced_tables).
    Returns (T, reason at the first failing step, info)."""
    if pot is None:
        return 0.0, "no_potential", None
    Ehmax = 1.0 if mode == "two" else E_HI
    Ld = lip_d(xl, Vf, Ehmax); Lx = lip_x(xl); Le = lip_E(xl, Vf, Ehmax)
    dl, dh = pot["d0_lo"], pot["d0_hi"]; wl = wh = 0.0
    u_lo, dL = pot["u_lo"], pot["delta_L"]
    if mode != "two":
        hf_lo, hf_hi, hf_d = pot["hf"][Vf]
        i0, i1 = ang_idx(dl, dh)
        E0l, E0h = pot["E0"]
        r = max(E0h - float(hf_lo[i0:i1 + 1].min()), float(hf_hi[i0:i1 + 1].max()) - E0l, 0.0)
        decay = math.exp(-DT / tau) if tau > 0 else 0.0
    t = 0.0; k = 0

    def erange(Bdl, Bdh, Bwl, Bwh):
        if mode == "two":
            return 1.0, 1.0, 0.0
        if mode == "band":
            return pot["E0"][0], E_HI, 0.0
        j0, j1 = ang_idx(Bdl, Bdh)
        A = W0 * float(hf_d[j0:j1 + 1].max()) * max(abs(Bwl), abs(Bwh))
        rs = max(r, tau * A)
        return max(E_LO, float(hf_lo[j0:j1 + 1].min()) - rs), min(E_HI, float(hf_hi[j0:j1 + 1].max()) + rs), A

    while t < TMAX - 1e-12:
        el, eh, _ = erange(dl, dh, wl, wh)
        fl = f_enc2(dl, dh, wl, wh, pl, ph, hl, hh, dml, dmh, Vf, xl, xh, el, eh, Ld, Lx, Le)
        Bdl, Bdh = dl + min(0, DT * fl[0]), dh + max(0, DT * fl[1])
        Bwl, Bwh = wl + min(0, DT * fl[2]), wh + max(0, DT * fl[3])
        for _ in range(30):
            el, eh, A = erange(Bdl, Bdh, Bwl, Bwh)
            g = f_enc2(Bdl, Bdh, Bwl, Bwh, pl, ph, hl, hh, dml, dmh, Vf, xl, xh, el, eh, Ld, Lx, Le)
            nd = (dl + min(0, DT * g[0]), dh + max(0, DT * g[1])); nw = (wl + min(0, DT * g[2]), wh + max(0, DT * g[3]))
            if nd[0] >= Bdl and nd[1] <= Bdh and nw[0] >= Bwl and nw[1] <= Bwh:
                break
            pd = 0.1 * (nd[1] - nd[0]) + 1e-12; pw_ = 0.1 * (nw[1] - nw[0]) + 1e-15
            Bdl, Bdh = min(Bdl, nd[0] - pd), max(Bdh, nd[1] + pd)
            Bwl, Bwh = min(Bwl, nw[0] - pw_), max(Bwh, nw[1] + pw_)
        else:
            return t, "enclosure", None
        if not (Bdl > dL and Bdh < u_lo):
            return t, "barrier", None
        Wsup = hh * max(Bwl ** 2, Bwh ** 2) + G_sup(pot, Bdl, Bdh)
        if mode == "two":
            if not Wsup < 0.0:
                return t, "energy", None
        else:
            ok, why, info = post_check(pot, dml, tau, Wsup, el, eh, Bdl, Bdh)
            if not ok:
                return t, why, info
            r = decay * r + tau * (1.0 - decay) * A
        dl, dh = dl + DT * g[0], dh + DT * g[1]
        wl, wh = wl + DT * g[2], wh + DT * g[3]
        k += 1; t = k * DT
    return TMAX, "tmax", None


def cell_result(hl, hh, dml, dmh, xl, xh, pl, ph, Vf, pot2, potr, T2_table):
    T2 = run(hl, hh, dml, dmh, xl, xh, pl, ph, Vf, pot2, "two", 0.0)[0]
    out = dict(T2=T2, T2_table=T2_table)
    for mode in ("track", "band"):
        Ts, why = [], []
        for tau in TAUS:
            if Ts and Ts[-1] == 0.0:
                Ts.append(0.0); why.append(why[-1]); continue
            T, w, info = run(hl, hh, dml, dmh, xl, xh, pl, ph, Vf, potr, mode, tau)
            Ts.append(T); why.append([w, info])
        mono = all(Ts[i + 1] <= Ts[i] + 1e-12 for i in range(1, len(Ts) - 1))
        ts = {}
        for f in FRACS:
            ok = [i for i in range(1, len(TAUS)) if T2 > 0 and Ts[i] >= f * T2 - 1e-12]
            # tau_star: largest ladder value such that every ladder value up to it passes
            j = 0
            while j + 1 < len(TAUS) and (j + 1) in ok:
                j += 1
            ts[str(f)] = TAUS[j] if j > 0 else 0.0
        out[mode] = dict(T=Ts, why=why, monotone=mono, tau_star=ts, T_red=Ts[0])
    return out


# ----------------------------------------------------------------------------------------------- driver
def coarse_T2_table(nsub=4):
    A = json.load(open(HERE / "cells3d.json"))
    fine = np.array(A["cell"]); fx = np.array(A["x_edges"]); cx = x_edges(nsub)
    out = []
    for a, b in zip(cx[:-1], cx[1:]):
        idx = [i for i in range(len(fx) - 1) if fx[i] >= a - 1e-12 and fx[i + 1] <= b + 1e-12]
        out.append(fine[idx].min(axis=0))
    return cx, np.array(out)


def task(job):
    """One Xg cell, every P0 cell in job: every (H, D) cell and sag depth."""
    xl, xh, pcells, T2t = job
    xl_, xh_ = xl * (1 - INFL), xh * (1 + INFL)
    t0 = time.time()
    base = base_tables(xl_, xh_)
    tt = time.time() - t0
    outs = []
    for pl, ph in pcells:
        pl_, ph_ = (pl - INFL, ph + INFL) if ph > pl else (pl, ph)
        pot2 = potential_joint(xl_, xh_, pl_, ph_)
        potr = reduced_tables(base, pl_, ph_)
        T2c = T2t if (pl, ph) == (1.0, 1.0) else None
        res = [[[cell_result(H_[j], H_[j + 1], D_[k], D_[k + 1], xl_, xh_, pl_, ph_, vf, pot2, potr,
                             (None if T2c is None else T2c[j][k][v]))
                 for v, vf in enumerate(VF_)] for k in range(len(D_) - 1)] for j in range(len(H_) - 1)]
        info = None if potr is None else dict(ds=[potr["ds_lo"], potr["ds_hi"]], u_lo=potr["u_lo"],
                                              delta_L=potr["delta_L"], E0=list(potr["E0"]),
                                              hp_d_max=float(potr["hp_d"][potr["iL"]:potr["iu"]].max()))
        outs.append(dict(xl=xl, xh=xh, pl=pl, ph=ph, cells=res, reduced=info))
    return dict(outs=outs, table_seconds=tt, seconds=time.time() - t0)


if __name__ == "__main__":
    from multiprocessing import Pool
    which = sys.argv[1] if len(sys.argv) > 1 else "A"
    cx, T2t = coarse_T2_table()
    PALL = [(0.4, 0.5), (0.5, 0.6), (0.6, 0.7), (0.7, 0.8), (0.8, 0.9), (0.9, 1.0)]
    if which == "A":                       # rated power P0 = 1.0
        pcells = [(1.0, 1.0)]; name = "vloop2.json"
    elif which == "P":                     # P0 cells, e.g.  python vloop2.py P 0,1  (indices into PALL)
        idx = [int(i) for i in sys.argv[2].split(",")] if len(sys.argv) > 2 else list(range(len(PALL)))
        pcells = [PALL[i] for i in idx]; name = "vloop2_p0_" + "_".join(map(str, idx)) + ".json"
    elif which == "test":
        i = int(sys.argv[2]); r = task((cx[i], cx[i + 1], [(1.0, 1.0)], T2t[i].tolist()))
        json.dump(r, open(sys.argv[3], "w"), default=float); sys.exit(0)
    jobs = [(cx[i], cx[i + 1], pcells, T2t[i].tolist()) for i in range(len(cx) - 1)]
    nproc = int(os.environ.get("NPROC", "3"))
    t0 = time.time()
    with Pool(nproc) as pool:
        res = []
        for r in pool.imap(task, jobs, chunksize=1):
            res.append(r); print(f"{len(res)}/{len(jobs)} ({time.time() - t0:.0f}s)", flush=True)
    out = dict(what="two-timescale certificate of the 3-state EMF-lag model (Vt-regulator manifold h), per (Xg, P0, H, D) "
                    "cell and sag depth; T = proved time for every tau_v in (0, tau*] per tau* in taus",
               E_LO=E_LO, E_HI=E_HI, x_edges=cx, H=H_, D=D_, VF=VF_, dt=DT, tmax=TMAX, taus=TAUS, fracs=FRACS,
               pcells=pcells, jobs=res, seconds=time.time() - t0)
    json.dump(out, open(HERE / name, "w"), indent=1, default=float)
    print("wrote", name, f"{time.time() - t0:.0f}s")
