"""Phasor-level reduced models of the two EMT3 controllers (adapters/emt3/ctrl.c), for the per-architecture certificate.

Both controllers obey the swing equation exactly or nearly so (see ctrl.h): droop, with mp = 1/D and power-filter corner
D/(2H), is exactly 2H w' = P* - P - D w with P the controller's measured power; dVOC, with eta = w0/D and the same filter,
is 2H w' = P* - p/v^2 - D w when the oscillator amplitude v is quasi-static. What differs is the electrical power P as a
function of the angle delta between the controller frame and the grid EMF, and that is where the current limiter acts.

Network (quasi-static 60 Hz phasors, the EMT plant's own values, plant.c / emt3_host.c): bridge -R1+jX1- node n
(filter capacitor Bc with damping Rd in series) -R2+jX2- PCC (30 pu shunt resistor) -Rg+jXg- grid EMF Vg.

(b) droop + cascaded PI ("droop"). Two quasi-static modes.
  V mode (current reference inside the 1.2 pu circle): the voltage PI holds the capacitor node at vref e^{j delta},
      vref = 1 - nq Q (5% Q-V droop on the filtered Q). P = Re(v_n conj(i2)).
  C mode (current reference on the circle): the converter current is Imax along the direction of the unsaturated
      reference, cmd = ff i2 + j Bc v_n + kpv (vref - v_n) + c0, where c0 = kiv xv is the voltage-PI integrator, FROZEN
      (conditional integration) at the value it had when the limit was hit. In V-mode steady state the integrator holds
      c0 = I1 - ff i2 - j Bc v_n, so c0 is a function of the angle at which the limiter engaged: the pre-fault
      equilibrium for a fault, the saturation angle for a post-fault re-entry. The current loop (300 Hz) is taken as
      ideal. C mode is self-consistent where |cmd| >= Imax; it exits to V mode where |cmd| < Imax.
  The current in C mode is nearly locked to the controller frame (cmd is dominated by ff i2 and c0, both close to the
  current itself), so P ~ Imax Vth cos(delta + phi) FALLS with the angle: no synchronising power. This is the
  mechanism behind the EMT3 optimism, and the virtual-reactance limiter of verify/model.py does not have it.
(c) dVOC with the threshold virtual impedance ("dvoc"). Quasi-static oscillator amplitude v from the Q-V law
  q / v^2 = alpha (1 - v^2) (Q* = 0), bridge voltage u = v e^{j delta} - Zv(|I1|) I1 with
  Zv = kr (|I1| - ith)(1 + j sigma) above ith. P_eff = Re(v conj I1) / v^2 (the oscillator's own power, divided by v^2 as
  in the dVOC law). The EMT shows that this limiter is NOT quasi-static: as soon as it engages, the algebraic virtual
  impedance on the delayed measured current goes into a limit cycle (probe.py: power ripple about 1 pu rms, current
  1.4 to 2 pu). The reduced model therefore has a VI-active power BAND, fitted to the EMT probes (fit_reduced.py), not a
  single curve.

All functions are vectorised over delta (numpy arrays) for one (Xg, P0, Vg).
"""
import numpy as np

W0 = 2 * np.pi * 60.0
RSH = 30.0
RG = 0.02
IMAX = 1.2

DROOP = dict(X1=0.05, R1=0.005, Bc=0.05, Rd=0.5, X2=0.15, R2=0.005, nq=0.05, ff=0.5,
             kpv=0.05 / W0 * 2 * np.pi * 50 * 16.0, imax=IMAX)
DVOC = dict(X1=0.05, R1=0.005, Bc=0.05, Rd=0.5, X2=0.10, R2=0.005, alpha=10.0, ith=1.1, sigma=5.0,
            kr=(1.0 / 1.2 - 0.15) / (0.1 * np.sqrt(26.0)), imax=IMAX)


def thevenin(Xg, Vg, R2, X2):
    """Grid seen from the capacitor node: V_th = Vg k, impedance R2 + j X2 + (Rg + j Xg) || Rsh."""
    zg = RG + 1j * Xg
    k = RSH / (zg + RSH)
    return Vg * k, R2 + 1j * X2 + zg * RSH / (zg + RSH)


# ------------------------------------------------------------------------------------------------ droop
def droop_V(delta, Xg, Vg, c=DROOP, iters=6):
    """V mode in the controller frame: returns P, I1, i2, v_n, cmd-consistency |I1| (vectorised)."""
    vth, zn = thevenin(Xg, Vg, c["R2"], c["X2"])
    yc = 1.0 / (c["Rd"] - 1j / c["Bc"])
    e = vth * np.exp(-1j * np.asarray(delta, float))
    vref = np.ones_like(e.real)
    for _ in range(iters):
        i2 = (vref - e) / zn
        q = (vref * np.conj(i2)).imag
        vref = 1.0 - c["nq"] * q
    i2 = (vref - e) / zn
    vn = vref + 0j
    i1 = i2 + yc * vn
    return (vn * np.conj(i2)).real, i1, i2, vn


def droop_c0(delta_e, Xg, c=DROOP):
    """Frozen integrator value c0 if the limiter engages at angle delta_e from V-mode steady state at Vg = 1."""
    _, i1, i2, vn = droop_V(delta_e, Xg, 1.0, c)
    return i1 - c["ff"] * i2 - 1j * c["Bc"] * vn


def droop_C(delta, Xg, Vg, c0, c=DROOP, iters=60):
    """C mode: |I1| = Imax along cmd. Returns P, consistent (|cmd| >= Imax), I1, v_n."""
    delta = np.asarray(delta, float)
    vth, zn = thevenin(Xg, Vg, c["R2"], c["X2"])
    yc = 1.0 / (c["Rd"] - 1j / c["Bc"])
    e = vth * np.exp(-1j * delta)
    c0 = np.broadcast_to(np.asarray(c0, complex), delta.shape)
    phi = np.angle(c0) + 0.0 * delta
    q = np.zeros_like(delta)
    for k in range(iters):
        i1 = c["imax"] * np.exp(1j * phi)
        vn = (i1 + e / zn) / (1.0 / zn + yc)
        i2 = (vn - e) / zn
        q = (vn * np.conj(i2)).imag
        vref = 1.0 - c["nq"] * q
        cmd = c["ff"] * i2 + 1j * c["Bc"] * vn + c["kpv"] * (vref - vn) + c0
        new = np.angle(cmd)
        d = np.angle(np.exp(1j * (new - phi)))
        phi = phi + (0.7 if k < iters - 10 else 1.0) * d
    conv = np.abs(d) < 1e-6
    i1 = c["imax"] * np.exp(1j * phi)
    vn = (i1 + e / zn) / (1.0 / zn + yc)
    i2 = (vn - e) / zn
    P = (vn * np.conj(i2)).real
    return P, (np.abs(cmd) >= c["imax"]) & conv, i1, vn, conv


def droop_modes(delta, Xg, P0, Vg, c=DROOP):
    """All self-consistent quasi-static powers at each angle: dict name -> (P, consistent mask).
    V: V mode; Cf: C mode with c0 frozen at the pre-fault equilibrium of P0; Cs: C mode re-entered at the post-fault
    saturation angle."""
    out = {}
    P, i1, _, _ = droop_V(delta, Xg, Vg, c)
    out["V"] = (P, np.abs(i1) <= c["imax"])
    ds = droop_equilibrium(Xg, P0, c)
    if ds is not None:
        Pc, ok, *_ = droop_C(delta, Xg, Vg, droop_c0(ds, Xg, c), c)
        out["Cf"] = (Pc, ok)
    dsat = droop_sat_angle(Xg, ds if ds is not None else 0.0, c)
    if dsat is not None:
        Pc, ok, *_ = droop_C(delta, Xg, Vg, droop_c0(dsat, Xg, c), c)
        out["Cs"] = (Pc, ok)
    return out


_GRID = np.linspace(-0.5, np.pi, 20001)


def droop_equilibrium(Xg, P0, c=DROOP):
    P, i1, _, _ = droop_V(_GRID, Xg, 1.0, c)
    ok = (P >= P0) & (np.abs(i1) <= c["imax"])
    if not ok.any():
        return None
    return float(_GRID[np.argmax(ok)])


def droop_sat_angle(Xg, start, c=DROOP):
    """First angle above `start` (the pre-fault equilibrium) where the V-mode current reaches Imax."""
    _, i1, _, _ = droop_V(_GRID, Xg, 1.0, c)
    hit = (np.abs(i1) > c["imax"]) & (_GRID >= start)
    return float(_GRID[np.argmax(hit)]) if hit.any() else None


# ------------------------------------------------------------------------------------------------ dVOC
def _dvoc_net(Xg, Vg, c):
    vth, zn = thevenin(Xg, Vg, c["R2"], c["X2"])
    yc = 1.0 / (c["Rd"] - 1j / c["Bc"])
    zrest = 1.0 / (1.0 / zn + yc)              # node n to ground: capacitor branch || line to the grid
    vrest = vth * (zrest / zn)                  # open-circuit voltage at node n
    return vrest, c["R1"] + 1j * c["X1"] + zrest


def dvoc_qs(delta, Xg, Vg, c=DVOC, zc=None, vi=True):
    """Quasi-static dVOC in the oscillator frame. Amplitude v solves q / v^2 = alpha (1 - v^2) (bisection on v);
    for each v the current magnitude m solves m |zt + Zv(m)| = |v - e| (bisection, monotone in m).
    zc: if given, a constant effective impedance replaces the virtual impedance (the chatter mode, fit_reduced.py).
    Returns P_eff = p / v^2, |I1|, v."""
    delta = np.atleast_1d(np.asarray(delta, float))
    vrest, zt = _dvoc_net(Xg, Vg, c)
    e = vrest * np.exp(-1j * delta)

    def current(v):
        if zc is not None:
            return (v - e) / (zt + zc)
        if not vi:
            return (v - e) / zt
        a = np.abs(v - e); lo = np.zeros_like(a); hi = a / abs(zt) + 1e-9
        for _ in range(50):
            m = 0.5 * (lo + hi)
            zv = c["kr"] * np.maximum(m - c["ith"], 0.0) * (1 + 1j * c["sigma"])
            big = m * np.abs(zt + zv) > a
            hi = np.where(big, m, hi); lo = np.where(big, lo, m)
        m = 0.5 * (lo + hi)
        zv = c["kr"] * np.maximum(m - c["ith"], 0.0) * (1 + 1j * c["sigma"])
        return (v - e) / (zt + zv)

    def f(v):
        i1 = current(v)
        return c["alpha"] * (1 - v * v) - (v * np.conj(i1)).imag / (v * v)

    lo = np.full(delta.shape, 0.2); hi = np.full(delta.shape, 1.6)
    flo = f(lo)
    for _ in range(50):
        m = 0.5 * (lo + hi); fm = f(m)
        same = np.sign(fm) == np.sign(flo)
        lo = np.where(same, m, lo); flo = np.where(same, fm, flo); hi = np.where(same, hi, m)
    v = 0.5 * (lo + hi)
    i1 = current(v)
    p = (v * np.conj(i1)).real
    return p / (v * v), np.abs(i1), v
