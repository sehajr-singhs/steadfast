"""Junction temperature of one SiC MOSFET switch position, and a rigorous upper bound on it during and after a fault.

Device: Infineon FF6MR12W2M1H_B11 (EasyDUAL 2B, 1200 V, CoolSiC trench MOSFET half bridge, IDN = 150 A,
IDRM = 300 A), final datasheet revision 1.10, 2025-03-14,
https://www.infineon.com/assets/row/public/documents/24/49/infineon-ff6mr12w2m1h-b11-datasheet-de.pdf
Every device number below is from that datasheet; "table" = a tabulated value, "figure" = read off a plotted curve
(read by eye from the rendered page, rounded in the conservative direction, so treat the last digit as approximate).

Loss model (per switch position, sinusoidal phase current with RMS I and peak Ipk = sqrt(2) I, synchronous
rectification, the same die carries the MOSFET and its body diode):
  conduction   P_c  = 1/2 R_on(Tj) k(Ipk) I^2           (each switch is on half the time on average:
                                                          mean of d(t) i(t)^2 = I^2 / 2 for d = (1 + m sin)/2)
  switching    P_sw = f_sw [ (a_ts + a_rr)/2 + (b_ts + b_rr) Ipk / pi ]
                    = f_sw [ (1/2pi) int_{i>0} E_ts(i) + (1/2pi) int_{i<0} E_rec(|i|) ]  with the linear upper bounds
                      E_ts(i) <= a_ts + b_ts i, E_rec(i) <= a_rr + b_rr i on 0 <= i <= 300 A (V = 600 V, the test voltage)
  dead time    P_dt = 2 f_sw t_dead V_SD,max Ipk / pi    (body diode conducts in both dead times of a period while
                                                          this die is the freewheeling one)
  P_loss = P_c + P_sw + P_dt.  The conduction part is the I_rms^2 R_on(Tj) term, the switching part f_sw E_sw(V, I).

Thermal network: datasheet Foster model Z_thJH (4 terms, junction to heat sink, grease 1 W/(m K)); a 2-state Foster
model fitted to it as an upper envelope (Z2(t) >= Z4(t) for 0 <= t <= 1 s, checked with a monotone bracket); the heat
sink is held at T_H (its time constant is far longer than the 0.25 s fault window; a modelling assumption).

Bound (comparison principle, nonnegative Foster impulse response): if P(s) <= Pbar on [0, t] then
    Tj(t) <= T_H + F(t) + Pbar Z(t),       F(t) = max sum_i theta_i exp(-t / tau_i)
over the initial node temperatures theta_i of the datasheet network with sum theta_i = dT0 = Tj0 - T_H and
0 <= theta_i <= r_i P12. The caps hold if the loss has stayed at or below P12 (the loss bound at the static 1.2 pu cap)
before the fault: each Foster node is a first-order lag driven by r_i P(t) >= 0 (pre-fault assumption, stated in
RESULT_PHYS.md). The max is a fractional knapsack: fill the slowest nodes first. Tj0 above T_H + Rth P12 cannot occur
under that assumption and gets t_th = 0. Pbar uses R_on at the temperature limit T_LIM: if the bound stays below T_LIM
then Tj never reached T_LIM, so R_on(Tj) <= R_on(T_LIM) held throughout (bootstrap by continuity).
After clearing the limit returns to 1.2 pu; for s >= t, by superposition,
    Tj(s) <= T_H + F(s) + P12 Z4(s) + (Pbar - P12) (Z4(s) - Z4(s - t)).
"""
import json, math, pathlib
import numpy as np

HERE = pathlib.Path(__file__).parent

DEV = dict(
    part="Infineon FF6MR12W2M1H_B11", rev="final datasheet rev 1.10, 2025-03-14",
    url="https://www.infineon.com/assets/row/public/documents/24/49/infineon-ff6mr12w2m1h-b11-datasheet-de.pdf",
    VDSS=1200.0, IDN=150.0, IDRM=300.0,                          # table 3 [V, A, A]
    Ron_T=[25.0, 125.0, 175.0], Ron_mohm=[5.4, 8.7, 11.6],       # table 5, ID = 150 A, VGS = 18 V, typ
    Ron_k300=0.13,          # figure RDS(on) = f(ID): R(300 A)/R(150 A) - 1 <= 0.13 at 25/125/175 C (175 C: 13.1/11.6)
    E_on_150=2.67e-3, E_off_150=0.445e-3, E_rec_150=1.16e-3,    # table 5/7, 150 A, 600 V, Tvj = 175 C, RGon 2.7 ohm, tdead 1 us
    a_ts=0.6e-3, b_ts=(7.0e-3 - 0.6e-3) / 300.0,  # figures Eon,Eoff = f(ID), 175 C: Eon(300 A) ~ 5.3 mJ, Eoff(300 A) ~ 1.7 mJ,
                                                  # Eon+Eoff(15 A) ~ 0.58 mJ; curves convex, so the line through
                                                  # (0, 0.6 mJ) and (300 A, 7.0 mJ) is above them on 0..300 A
    a_rr=0.6e-3, b_rr=(2.1e-3 - 0.6e-3) / 300.0,  # figure Erec = f(ISD), 175 C, tdead 1 us: 2.05 mJ at 300 A, 0.55 at 15 A
    VSD_max=5.5,            # table 7: VSD max 5.35 V at 150 A, 25 C (VGS = -3 V); figure at 300 A, 25 C ~ 4.8 V
    Rth_JH=0.346,           # table 5, per MOSFET, grease 1 W/(m K)
    foster_r=[0.0201, 0.0845, 0.22, 0.0214], foster_tau=[0.00132, 0.0202, 0.202, 2.09],   # figure Zth = f(t), r_i [K/W], tau_i [s]
    Tvj_op_max=175.0,       # table 5; the note says Tvj,op > 150 C only at overload conditions (AN 2021-13)
    TH_rating=65.0,         # table 3, IDDC rated at TH = 65 C
)
DESIGN = dict(
    f_sw=20e3,              # switching frequency [Hz], design choice
    t_dead=1.0e-6,          # dead time [s], = the datasheet's switching-loss test condition
    V_dc=600.0,             # DC link [V], = the datasheet's switching-loss test voltage (no voltage scaling needed)
    T_H=65.0,               # heat sink temperature [C], = the datasheet's IDDC rating condition, held constant
    T_LIM=150.0,            # junction limit [C]: the normal Tvj,op limit (above 150 C only at overload per AN 2021-13)
    I_base_pk=300.0 / 1.8,  # 1 pu peak current [A]: 1.8 pu (the highest limit studied) reaches IDRM = 300 A
)
IMAX_GRID = [1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8]
TJ0_EDGES = [65.0 + 5.0 * k for k in range(18)]          # 65, 70, ..., 150
DT = 2e-4
TMAX = 0.25


def ron(Tj):
    """R_on [ohm] at 150 A: chords through the table points (the curve is convex, so chords are above it)."""
    return 1e-3 * float(np.interp(Tj, DEV["Ron_T"], DEV["Ron_mohm"]))


def kI(ipk):
    return 1.0 + DEV["Ron_k300"] * max(0.0, (ipk - 150.0) / 150.0)


def loss(Tj, i_pu):
    """Upper bound of the per-die loss [W] at junction temperature Tj with phase current amplitude i_pu (RMS, pu)."""
    ipk = DESIGN["I_base_pk"] * i_pu; irms = ipk / math.sqrt(2.0)
    f = DESIGN["f_sw"]
    pc = 0.5 * ron(Tj) * kI(ipk) * irms ** 2
    psw = f * ((DEV["a_ts"] + DEV["a_rr"]) / 2 + (DEV["b_ts"] + DEV["b_rr"]) * ipk / math.pi)
    pdt = 2 * f * DESIGN["t_dead"] * DEV["VSD_max"] * ipk / math.pi
    return pc + psw + pdt


def Z(t, r, tau):
    t = np.asarray(t, float)
    return sum(ri * (1 - np.exp(-t / ti)) for ri, ti in zip(r, tau))


def Z4(t):
    return Z(t, DEV["foster_r"], DEV["foster_tau"])


def fit_2state():
    """2-state Foster upper envelope of the datasheet Z4 on [0, 1 s] (LP over r for a grid of tau pairs)."""
    from scipy.optimize import linprog
    tg = np.concatenate([[0.0], np.geomspace(1e-6, 1.0, 6000)])
    tobj = np.geomspace(1e-3, TMAX, 200)
    z4n = Z4(tg[1:])                                 # bracket: Z2(t_k) >= Z4(t_{k+1}) covers [t_k, t_{k+1}]
    best = None
    for t1 in np.geomspace(5e-4, 5e-2, 41):
        for t2 in np.geomspace(5e-2, 3.0, 41):
            A = -np.stack([1 - np.exp(-tg[1:-1, None] / np.array([t1, t2])[None, :])])[0]   # rows k = 1..n-1
            b = -z4n[1:]
            c = (1 - np.exp(-tobj[:, None] / np.array([t1, t2])[None, :])).sum(axis=0)
            res = linprog(c, A_ub=A, b_ub=b, bounds=[(0, None), (0, None)], method="highs")
            if res.status == 0:
                obj = float(c @ res.x - Z4(tobj).sum())
                if best is None or obj < best[0]:
                    best = (obj, [float(x) for x in res.x], [float(t1), float(t2)])
    _, r, tau = best
    r = [x * (1 + 1e-9) for x in r]
    # small-t part [0, t_1]: Z4(t) <= s4 t (concave), Z2(t) >= s2 t - c2 t^2
    s4 = sum(a / b for a, b in zip(DEV["foster_r"], DEV["foster_tau"]))
    s2 = sum(a / b for a, b in zip(r, tau)); c2 = sum(a / (2 * b * b) for a, b in zip(r, tau))
    small_ok = s2 > s4 and tg[1] <= (s2 - s4) / c2
    z2 = Z(tg[1:-1], r, tau)
    ok = bool(np.all(z2 >= z4n[1:]) and small_ok)
    tw = np.geomspace(1e-3, TMAX, 400)
    over = Z(tw, r, tau) / Z4(tw)
    return dict(r=r, tau=tau, envelope_ok=ok, small_t_ok=bool(small_ok), s2=s2, s4=s4,
                overestimate_ratio_1ms_250ms=dict(max=float(over.max()), median=float(np.median(over)), min=float(over.min())),
                Z2_250ms=float(Z(TMAX, r, tau)), Z4_250ms=float(Z4(TMAX)))


def free_split(dT0, P12):
    """Initial node temperatures that maximise the free response at every t (slowest nodes filled first, caps r_i P12).
    None if dT0 exceeds the sum of the caps (not reachable under the pre-fault assumption)."""
    caps = [r * P12 for r in DEV["foster_r"]]
    if dT0 > sum(caps) + 1e-12:
        return None
    th = [0.0] * len(caps); left = max(dT0, 0.0)
    for i in sorted(range(len(caps)), key=lambda i: -DEV["foster_tau"][i]):
        th[i] = min(caps[i], left); left -= th[i]
    return th


def t_thermal(imax, tj0_hi, fit, post=True):
    """Largest t on the DT grid (<= TMAX) such that for every fault length up to t the bound stays below T_LIM
    during the fault (2-state envelope) and, if post, after clearing (datasheet 4-term network, 1.2 pu limit)."""
    TH, TL = DESIGN["T_H"], DESIGN["T_LIM"]
    dT0 = tj0_hi - TH
    Pb = loss(TL, imax); P12 = loss(TL, 1.2)
    th0 = free_split(dT0, P12)
    if th0 is None:
        return 0.0

    def F(t):
        t = np.asarray(t, float)
        return sum(a * np.exp(-t / b) for a, b in zip(th0, DEV["foster_tau"]))
    n = int(round(TMAX / DT))
    tk = np.arange(n + 1) * DT
    # fault window, bracket per step [t_k, t_{k+1}]: free term at t_k, Z2 at t_{k+1}
    ub = TH + F(tk[:-1]) + Pb * Z(tk[1:], fit["r"], fit["tau"])
    ok_fault = ub < TL
    if not ok_fault[0]:
        return 0.0
    kf = n if ok_fault.all() else int(np.argmin(ok_fault))      # steps [0, kf) fine -> t up to kf*DT
    if not post:
        return kf * DT
    # post-fault: B(s; t) is increasing in t, so bisection over the grid index of t is valid
    sg = np.concatenate([np.arange(0, 2.0, 1e-4), np.arange(2.0, 60.0, 5e-3), [60.0]])

    def post_ok(k):
        t = k * DT
        s = sg[sg >= t]
        if len(s) < 2:
            return True
        s0, s1 = s[:-1], s[1:]
        b = TH + F(s0) + P12 * Z4(s1) + (Pb - P12) * (Z4(s1) - Z4(np.maximum(s0 - t, 0.0)))
        tail = TH + float(F(60.0)) + P12 * DEV["Rth_JH"] + (Pb - P12) * (DEV["Rth_JH"] - float(Z4(60.0 - t)))
        return bool(np.all(b < TL) and tail < TL)
    if not post_ok(0):
        return 0.0
    lo, hi = 0, kf
    if post_ok(hi):
        return hi * DT
    while hi - lo > 1:
        m = (lo + hi) // 2
        if post_ok(m): lo = m
        else: hi = m
    return lo * DT


if __name__ == "__main__":
    fit = fit_2state()
    print("2-state fit", fit)
    assert fit["envelope_ok"], "2-state model is not an upper envelope"
    nT = len(TJ0_EDGES) - 1
    tab_fault = np.zeros((len(IMAX_GRID), nT)); tab = np.zeros((len(IMAX_GRID), nT))
    for a, im in enumerate(IMAX_GRID):
        for b in range(nT):
            tab_fault[a, b] = t_thermal(im, TJ0_EDGES[b + 1], fit, post=False)
            tab[a, b] = t_thermal(im, TJ0_EDGES[b + 1], fit, post=True)
    loss_tab = {f"{im:.1f}": dict(P_bar_at_TLIM=loss(DESIGN["T_LIM"], im), P_at_100C=loss(100.0, im),
                                  Tj_ss_bound=DESIGN["T_H"] + DEV["Rth_JH"] * loss(DESIGN["T_LIM"], im)) for im in IMAX_GRID}
    out = dict(device=DEV, design=DESIGN, imax_grid=IMAX_GRID, tj0_edges=TJ0_EDGES, dt=DT, tmax=TMAX, fit=fit,
               losses=loss_tab, t_th_fault_only=tab_fault.tolist(), t_th=tab.tolist(),
               note="t_th[i][j]: thermal proof for limit IMAX_GRID[i] and every Tj0 in [TJ0_EDGES[j], TJ0_EDGES[j+1]], "
                    "fault window and post-fault at 1.2 pu; capped at tmax")
    json.dump(out, open(HERE / "thermal.json", "w"), indent=1)
    for im in IMAX_GRID:
        print(im, {k: round(v, 1) for k, v in loss_tab[f"{im:.1f}"].items()})
    print("t_th [ms] rows Imax, cols Tj0 upper edge", TJ0_EDGES[1:])
    for a, im in enumerate(IMAX_GRID):
        print(im, " ".join(f"{1e3 * v:5.1f}" for v in tab[a]))
    print("fault-only differs from with-post in", int((tab_fault != tab).sum()), "entries")
