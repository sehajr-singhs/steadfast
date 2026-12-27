"""Black-box port contract for the voltage loop, tested on inner-loop structures implemented here.

What the vloop2.py proof uses about the voltage loop (and nothing else). With h = the Vt-regulator manifold of
vloop2.py (h_f with Vg = Vf while the fault is on, h with Vg = 1 after clearing) and e = E - h(delta(t)):
  C0 rest:      before the fault the loop rests at E = h(ds, 1) (the steady state of a loop that regulates Vt to 1 pu
                with the limiter inactive);
  C1 range:     E(t) in [E_LO, E_HI] = [0.5, 1.25] at all times; during the fault E(t) in [E0, E_HI] for the band
                variant (E0 = pre-fault EMF), or within h_f +- r(t) for the track variant;
  C2 tracking:  after clearing, d|e|/dt <= -|e| / tau_c + |dh/dt| for some tau_c (the boundary-layer inequality of
                the proof: a first-order contraction toward the manifold with time constant at most tau_c; for a
                smooth loop this is the closed-loop voltage bandwidth 1 / tau_c with no overshoot past h);
  C3:           tau_c <= tau* of the cell (then the cell's proved time for tau* applies; band variant if C1 holds
                only as the band).
Measured here from simulated trajectories of each structure (so evidence on those trajectories, not a proof that
the structure meets the contract everywhere): C0 as |E(0-) - h(ds)| after a 3 s settle with no fault; C1 as the
EMF range; C2 as tau_c = max over post-fault samples with |e| > 2e-3 of |e| / (|dh/dt| - d|e|/dt) (inf if some such
sample has d|e|/dt >= |dh/dt|, i.e. the loop moves away from the manifold or stands still while |e| > 0).
Structures:
  S1 cascaded voltage / current PI with a circular current-reference limiter (phasor form; outer PI on the filtered
     terminal voltage gives the reactive current reference iq*, limited to sqrt(IMAX^2 - id^2) with conditional
     integration; inner PI on the filtered reactive current sets the EMF magnitude, clipped to [0.5, 1.25] with
     conditional integration; 2 ms measurement filters), two tunings (fast, slow);
  S2 the 3-state anti-windup model: tau E' = h - E while the current limiter is inactive, E held while it is active
     (tau = 20 ms and 80 ms);
  S3 the generalization study's loop: E = clip(1 + xi, 0.5, 1.25), xi' = 20 (1 - Vt), xi held at the cap
     (pre-loaded to the reduced equilibrium so that C0 holds).
Faults: one random member per (Xg, H, D) cell (P0 = 1.0) at each sag depth, fault length = the cell's proved time
T(tau*) - 1 ms for the smallest ladder tau* >= the measured tau_c (when such a proof exists), otherwise T_red - 1 ms.
"""
import json, math, pathlib, time
import numpy as np
from model import W0, R, XV, IMAX
from vloop2 import E_LO, E_HI, TAUS
from vloop2_sound import h_pt, net, reduced_eq, load_points

HERE = pathlib.Path(__file__).parent
TF_MEAS = 2e-3


def dq(I, d):
    Idq = I * np.exp(-1j * d)
    return Idq.real, -Idq.imag          # id, iq (iq > 0: reactive current out of the converter)


class Lag:
    def __init__(self, tau, aw=False):
        self.tau, self.aw = tau, aw
    def init(self, d, Xg):
        return [h_pt(d, 1.0, Xg)]
    def E(self, x):
        return x[0]
    def rhs(self, x, d, Vg, Xg, P, Vt, sat, I):
        dE = (h_pt(d, Vg, Xg) - x[0]) / self.tau
        if self.aw:
            dE = np.where(sat, 0.0, dE)
        return [dE]


class Study:
    KI = 20.0
    def init(self, d, Xg):
        return [h_pt(d, 1.0, Xg) - 1.0]
    def E(self, x):
        return np.clip(1.0 + x[0], 0.5, E_HI)
    def rhs(self, x, d, Vg, Xg, P, Vt, sat, I):
        dxi = self.KI * (1 - Vt)
        return [np.where((1 + x[0] >= E_HI) & (dxi > 0), 0.0, dxi)]


class Cascade:
    """x = [E_int, iq_int, vt_f, iq_f, id_f]."""
    def __init__(self, kpv, kiv, kpi, kii):
        self.kpv, self.kiv, self.kpi, self.kii = kpv, kiv, kpi, kii
    def init(self, d, Xg):
        E = h_pt(d, 1.0, Xg)
        _, Vt, _, I = net(d, E, 1.0, Xg)
        idv, iqv = dq(I, d)
        return [E.copy(), iqv.copy(), Vt.copy(), iqv.copy(), idv.copy()]
    def _ref(self, x):
        iqr = x[1] + self.kpv * (1 - x[2])
        lim = np.sqrt(np.maximum(IMAX ** 2 - x[4] ** 2, 0.0))
        return np.clip(iqr, -lim, lim), (iqr > lim) | (iqr < -lim)
    def E(self, x):
        iqr, _ = self._ref(x)
        return np.clip(x[0] + self.kpi * (iqr - x[3]), 0.5, E_HI)
    def rhs(self, x, d, Vg, Xg, P, Vt, sat, I):
        idv, iqv = dq(I, d)
        iqr, clipped = self._ref(x)
        ev = 1 - x[2]
        diq = np.where(clipped & (np.sign(ev) == np.sign(x[1] + self.kpv * ev)), 0.0, self.kiv * ev)
        Eraw = x[0] + self.kpi * (iqr - x[3])
        ei = iqr - x[3]
        dE = np.where(((Eraw >= E_HI) & (ei > 0)) | ((Eraw <= 0.5) & (ei < 0)), 0.0, self.kii * ei)
        return [dE, diq, (Vt - x[2]) / TF_MEAS, (iqv - x[3]) / TF_MEAS, (idv - x[4]) / TF_MEAS]


def simulate(loop, H, D, Xg, tf, Vf, P0=1.0, T=4.0, dt=5e-5, settle=0.0, rec_every=4):
    ds, du = reduced_eq(Xg, P0)
    d = ds.copy(); w = np.zeros_like(d); x = loop.init(ds, Xg)
    def f(d, w, x, t):
        Vg = np.where(t < tf, Vf, 1.0) if settle == 0.0 else np.where((t >= settle) & (t < settle + tf), Vf, 1.0)
        E = loop.E(x)
        P, Vt, sat, I = net(d, E, Vg, Xg)
        return W0 * w, (P0 - P - D * w) / (2 * H), loop.rhs(x, d, Vg, Xg, P, Vt, sat, I)
    n = int(T / dt); rec = []; dmax = d.copy()
    for k in range(n):
        t = k * dt
        a = f(d, w, x, t)
        xb = [xi + dt / 2 * ai for xi, ai in zip(x, a[2])]
        b = f(d + dt / 2 * a[0], w + dt / 2 * a[1], xb, t + dt / 2)
        xc = [xi + dt / 2 * bi for xi, bi in zip(x, b[2])]
        c = f(d + dt / 2 * b[0], w + dt / 2 * b[1], xc, t + dt / 2)
        xe = [xi + dt * ci for xi, ci in zip(x, c[2])]
        e = f(d + dt * c[0], w + dt * c[1], xe, t + dt)
        d = d + dt / 6 * (a[0] + 2 * b[0] + 2 * c[0] + e[0]); w = w + dt / 6 * (a[1] + 2 * b[1] + 2 * c[1] + e[1])
        x = [xi + dt / 6 * (p + 2 * q + 2 * r + s) for xi, p, q, r, s in zip(x, a[2], b[2], c[2], e[2])]
        dmax = np.maximum(dmax, d)
        if k % rec_every == 0:
            rec.append((t + dt, d.copy(), loop.E(x).copy()))
    ok = (dmax < du) & (np.abs(d - ds) < 0.05) & np.isfinite(d)
    return ok, rec, ds


def measure(rec, tf, Xg, Vf, E0):
    """Contract quantities from a recorded run (vectorized over members; tf per member)."""
    t = np.array([r[0] for r in rec]); d = np.array([r[1] for r in rec]); E = np.array([r[2] for r in rec])
    on = t[:, None] < tf[None, :]
    dtr = t[1] - t[0]
    post = t[:, None] >= tf[None, :] + 2.5 * dtr          # skip the samples next to the switch
    Emin_on = np.where(on, E, np.inf).min(axis=0); Emax_on = np.where(on, E, -np.inf).max(axis=0)
    h = h_pt(d, 1.0, Xg[None, :])
    ae = np.abs(E - h)
    dae = np.gradient(ae, t, axis=0); dh = np.abs(np.gradient(h, t, axis=0))
    m = post & (ae > 2e-3)
    den = dh - dae
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(m & (den > 0), ae / den, 0.0)
    viol = m & (den <= 0)
    tau_c = np.where(viol.any(axis=0), np.inf, ratio.max(axis=0))
    frac_viol = viol.sum(axis=0) / np.maximum(m.sum(axis=0), 1)
    return dict(Emin_on=Emin_on, Emax_on=Emax_on, band_ok=(Emin_on >= E0 - 1e-6) & (Emax_on <= E_HI + 1e-9),
                range_ok=(E.min(axis=0) >= E_LO - 1e-9) & (E.max(axis=0) <= E_HI + 1e-9),
                tau_c=tau_c, frac_viol=frac_viol, e_end=ae[-1])


def rest_error(loop, Xg, settle=3.0):
    ok, rec, ds = simulate(loop, np.full(len(Xg), 2.0), np.full(len(Xg), 10.0), Xg, 0.0, 1.0, T=settle, dt=1e-4,
                           rec_every=1000)
    return np.abs(rec[-1][2] - h_pt(ds, 1.0, Xg)), np.abs(rec[-1][1] - ds)


LOOPS = dict(S1_cascade_fast=lambda: Cascade(kpv=0.5, kiv=60.0, kpi=0.5, kii=200.0),
             S1_cascade_slow=lambda: Cascade(kpv=0.2, kiv=15.0, kpi=0.3, kii=60.0),
             S2_aw_20ms=lambda: Lag(0.02, aw=True), S2_aw_80ms=lambda: Lag(0.08, aw=True),
             S3_study_ki20=lambda: Study())


if __name__ == "__main__":
    t0 = time.time()
    V, pts = load_points(seed=13)
    pts = [p for p in pts if p["r"]["track"]["T_red"] > 1e-3]
    out = {}
    for name, mk in LOOPS.items():
        loop = mk()
        Xr = np.array(sorted({round(p["Xg"], 6) for p in pts}))
        eE, eD = rest_error(loop, Xr)
        res = dict(rest_E_err_max=float(eE.max()), rest_delta_err_max=float(eD.max()), by_sag={}, cases=0, slips=0,
                   covered=0, covered_slips=0)
        for Vf in V["VF"]:
            q = [p for p in pts if p["Vf"] == Vf]
            arr = lambda key: np.array([p[key] for p in q])
            Xg = arr("Xg")
            # first pass: measure tau_c at the reduced-model time
            tf1 = np.array([p["r"]["track"]["T_red"] - 1e-3 for p in q])
            ok1, rec1, ds = simulate(loop, arr("H"), arr("D"), Xg, tf1, Vf)
            E0 = h_pt(ds, 1.0, Xg)
            m1 = measure(rec1, tf1, Xg, Vf, E0)
            # second pass: fault at the proved time of the smallest ladder tau* >= tau_c, if proved
            tf2, cov, var = [], [], []
            for i, p in enumerate(q):
                tc = m1["tau_c"][i]
                key = "band"                                   # the band variant is the black-box statement
                ks = [k for k in range(1, len(TAUS)) if TAUS[k] >= tc]
                Tp = p["r"][key]["T"][ks[0]] if (ks and m1["band_ok"][i] and m1["range_ok"][i]) else 0.0
                tf2.append(Tp - 1e-3 if Tp > 1e-3 else tf1[i]); cov.append(Tp > 1e-3)
            tf2 = np.array(tf2); cov = np.array(cov)
            ok2, rec2, _ = simulate(loop, arr("H"), arr("D"), Xg, tf2, Vf)
            res["by_sag"][str(Vf)] = dict(
                members=len(q), slips_at_T_red=int((~ok1).sum()), contract_covered=int(cov.sum()),
                covered_slips=int((~ok2 & cov).sum()), uncovered_slips_at_T_red=int((~ok2 & ~cov).sum()),
                tau_c_median=float(np.median(m1["tau_c"][np.isfinite(m1["tau_c"])])) if np.isfinite(m1["tau_c"]).any() else None,
                tau_c_max=float(np.max(m1["tau_c"])), tau_c_inf=int((~np.isfinite(m1["tau_c"])).sum()),
                frac_viol_max=float(m1["frac_viol"].max()), band_ok=int(m1["band_ok"].sum()),
                range_ok=int(m1["range_ok"].sum()), Emax_on_max=float(m1["Emax_on"].max()),
                Emin_on_min=float(m1["Emin_on"].min()), e_end_max=float(m1["e_end"].max()))
            res["cases"] += len(q); res["slips"] += int((~ok1).sum())
            res["covered"] += int(cov.sum()); res["covered_slips"] += int((~ok2 & cov).sum())
            print(name, Vf, res["by_sag"][str(Vf)], f"{time.time() - t0:.0f}s", flush=True)
        out[name] = res
    json.dump(dict(what="port-contract measurements of five inner-loop structures against vloop2.json", loops=out,
                   seconds=time.time() - t0), open(HERE / "vloop2_contract.json", "w"), indent=1, default=float)
    print("done", f"{time.time() - t0:.0f}s")
