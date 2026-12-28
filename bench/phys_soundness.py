"""Soundness check of the physics proofs (RESULT_PHYS.md) by simulation, through the real C guard.

Part 1, thermal-aware current limit (hf_guard_current_limit):
  random SCR interval (one value or +-e), (H, D), P0 (rated or random in 0.2..1), Tj0 (60..120 C), t_req (5..60 ms).
  If proved: simulate the swing model with the fault-on limit imax for a fault of (proved time - 1 ms) on all three
  sags, at the SCR ends and a random SCR inside, limit back at 1.2 pu at clearing (4 s). Slip = soundness failure.
  The current magnitude trajectory |I(t)| then drives the datasheet 4-term Foster network with the loss model of
  thermal.py, R_on(Tj) evaluated at the simulated Tj (not at the limit), from two initial splits of Tj0 - T_H: the
  worst one used by the proof and one proportional to r_i. After 4 s the last current is held to 60 s.
  Thermal violation = Tj >= T_LIM at any time.
Part 2, unbalanced faults (hf_guard_admit_fault): random SCR interval, (H, D), fault class; if proved, simulate (RK4, 0.2 ms) the
  sequence model at (proved time - 1 ms) for the three characteristic voltages with the exact limiter allocation, with
  (a) the real ripple E|I2| cos(2 W0 t + phi) for 4 phases phi and (b) the adversarial constant disturbance -E|I2|.
Part 3, bracket assumption (as bench/cell3d_soundness.py): model ds inside the proof's initial bracket, du >= u_lo.
Saved to bench/phys_soundness.json.
"""
import ctypes, json, math, pathlib, sys, time
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "verify")); sys.path.insert(0, str(HERE.parent / "verify" / "phys"))
from model import power, equilibria, W0, E, R, XV                    # noqa: E402
import thermal as th                                                 # noqa: E402
from unbalanced import seq, i2_dem                                   # noqa: E402

C3 = json.load(open(HERE.parent / "verify" / "cells3d.json"))
HB = json.load(open(HERE.parent / "verify" / "phys" / "headroom_B.json"))
UB = json.load(open(HERE.parent / "verify" / "phys" / "unbalanced_k0.5.json"))
H_, D_, VF = C3["H"], C3["D"], C3["VF"]
KAPPA = UB["kappa"]
FAULTS = {1: "SLG", 2: "LL", 3: "LLG"}


class Dec(ctypes.Structure):
    _fields_ = [("admitted", ctypes.c_int), ("cct_lb", ctypes.c_float), ("proved", ctypes.c_int)]


class Prop(ctypes.Structure):
    _fields_ = [("scr_est", ctypes.c_float), ("scr_rel_err", ctypes.c_float), ("H", ctypes.c_float), ("D", ctypes.c_float)]


class Lim(ctypes.Structure):
    _fields_ = [("proved", ctypes.c_int), ("imax", ctypes.c_float), ("cct_lb", ctypes.c_float), ("cct_fixed", ctypes.c_float)]


lib = ctypes.CDLL(str(HERE.parent / "guard" / "steadfast_guard.dll"))
f = ctypes.c_float
lib.hf_guard_current_limit.restype = Lim; lib.hf_guard_current_limit.argtypes = [f] * 7
lib.hf_guard_admit_fault.restype = Dec; lib.hf_guard_admit_fault.argtypes = [ctypes.POINTER(Prop), f, ctypes.c_int]
rng = np.random.default_rng(7)


def cur(delta, V, Xg, imax):
    dE = E * np.exp(1j * delta) - V
    return np.minimum(np.abs(dE) / np.abs(R + 1j * (XV + Xg)), imax)


def sim(P0, H, D, SCR, V1f, Tf, imax_f, rip_cos=0.0, phi=0.0, rip_adv=0.0, T=4.0, dt=2e-4, want_I=False):
    """RK4 of the swing model. Fault-on: source V1f, limit imax_f, disturbance d(t) on the electrical power.
    Post-fault: source 1, limit 1.2, no disturbance. Returns (rode_through, |I| samples every 1 ms or None)."""
    P0, H, D, SCR, V1f, Tf, imax_f, rip_cos, phi, rip_adv = np.broadcast_arrays(
        *[np.asarray(a, float) for a in (P0, H, D, SCR, V1f, Tf, imax_f, rip_cos, phi, rip_adv)])
    Xg = 1.0 / SCR
    ds, du = equilibria(P0, Xg)
    d = ds.copy(); w = np.zeros_like(d); dmax = d.copy()
    Is = []
    nrec = int(round(1e-3 / dt))

    def rhs(t, d, w):
        on = t < Tf
        V = np.where(on, V1f, 1.0); im = np.where(on, imax_f, 1.2)
        P, _ = power(d, V, Xg, im)
        P = P + np.where(on, rip_cos * np.cos(2 * W0 * t + phi) - rip_adv, 0.0)
        return W0 * w, (P0 - P - D * w) / (2 * H)
    for k in range(int(round(T / dt))):
        t = k * dt
        if want_I and k % nrec == 0:
            on = t < Tf
            Is.append(cur(d, np.where(on, V1f, 1.0), Xg, np.where(on, imax_f, 1.2)))
        a = rhs(t, d, w); b = rhs(t + dt / 2, d + dt / 2 * a[0], w + dt / 2 * a[1])
        c = rhs(t + dt / 2, d + dt / 2 * b[0], w + dt / 2 * b[1]); e = rhs(t + dt, d + dt * c[0], w + dt * c[1])
        d = d + dt / 6 * (a[0] + 2 * b[0] + 2 * c[0] + e[0]); w = w + dt / 6 * (a[1] + 2 * b[1] + 2 * c[1] + e[1])
        dmax = np.maximum(dmax, d)
    return dmax < du, (np.array(Is) if want_I else None)


def loss_vec(Tj, i_pu):
    """thermal.loss vectorized: the same loss model, R_on at the actual (simulated) Tj."""
    ipk = th.DESIGN["I_base_pk"] * i_pu; irms = ipk / math.sqrt(2.0); fsw = th.DESIGN["f_sw"]
    ron = 1e-3 * np.interp(Tj, th.DEV["Ron_T"], th.DEV["Ron_mohm"])
    k = 1.0 + th.DEV["Ron_k300"] * np.maximum(0.0, (ipk - 150.0) / 150.0)
    pc = 0.5 * ron * k * irms ** 2
    psw = fsw * ((th.DEV["a_ts"] + th.DEV["a_rr"]) / 2 + (th.DEV["b_ts"] + th.DEV["b_rr"]) * ipk / math.pi)
    pdt = 2 * fsw * th.DESIGN["t_dead"] * th.DEV["VSD_max"] * ipk / math.pi
    return pc + psw + pdt


def bracket_ok(P0, scr, table, edges, pidx=0, nx=None):
    ds, du = equilibria(P0, 1.0 / scr)
    nx = len(edges) - 1
    i = int(np.clip(np.searchsorted(edges, 1.0 / scr) - 1, 0, nx - 1))
    b = table["brackets"][pidx * nx + i]
    return b is not None and b["d0_lo"] <= float(ds) <= b["d0_hi"] and float(du) >= b["u_lo"]


def batched_sim(rows, chunk=600, want_I=False, **kw):
    """rows: dict of equal-length arrays (P0, H, D, SCR, V1, Tf, IM, cos, phi, adv). Simulated in chunks."""
    n = len(rows["H"]); oks = []; Is = []
    for a in range(0, n, chunk):
        sl = slice(a, a + chunk)
        ok, I = sim(rows["P0"][sl], rows["H"][sl], rows["D"][sl], rows["SCR"][sl], rows["V1"][sl], rows["Tf"][sl],
                    rows["IM"][sl], rows["cos"][sl], rows["phi"][sl], rows["adv"][sl], want_I=want_I)
        oks.append(ok)
        if want_I:
            Is.append(I)
    return np.concatenate(oks), (np.concatenate(Is, axis=1) if want_I else None)


def thermal_batch(I, tj0):
    """thermal_sim for many runs at once: I [t, runs], tj0 [runs]; two initial splits each. Max Tj per (split, run)."""
    r = np.array(th.DEV["foster_r"]); tau = np.array(th.DEV["foster_tau"])
    TH = th.DESIGN["T_H"]; P12 = th.loss(th.DESIGN["T_LIM"], 1.2)
    thw = np.array([th.free_split(t - TH, P12) for t in tj0]); thp = np.outer(tj0 - TH, r / r.sum())
    theta = np.concatenate([thw, thp]); Iall = np.concatenate([I, I], axis=1)
    tmax = TH + theta.sum(axis=1)
    dt = 1e-4; a = np.exp(-dt / tau)
    for row in Iall:
        for _ in range(10):
            Pl = loss_vec(TH + theta.sum(axis=1), row)
            theta = theta * a + np.outer(Pl, r * (1 - a))
            tmax = np.maximum(tmax, TH + theta.sum(axis=1))
    dt = 1e-3; a = np.exp(-dt / tau); last = Iall[-1]
    for _ in range(56000):
        Pl = loss_vec(TH + theta.sum(axis=1), last)
        theta = theta * a + np.outer(Pl, r * (1 - a))
        tmax = np.maximum(tmax, TH + theta.sum(axis=1))
    return tmax


def new_rows():
    return {k: [] for k in ("P0", "H", "D", "SCR", "V1", "Tf", "IM", "cos", "phi", "adv")}


def add(rows, **kv):
    for k in rows:
        rows[k].append(kv.get(k, 0.0))


def part1(n):
    stats = dict(samples=n, proved=0, raised=0, faults=0, slips=0, thermal_runs=0, thermal_violations=0,
                 max_Tj=0.0, bracket_checks=0, bracket_violations=0, imax_hist={})
    PB = HB["p_edges"]; rows = new_rows(); tj = []
    for s in range(n):
        scr = float(np.exp(rng.uniform(np.log(1.5), np.log(40.0))))
        e = 0.0 if rng.random() < 0.5 else float(rng.uniform(0.02, 0.2))
        lo, hi = scr * (1 - e), scr * (1 + e)
        if lo < 1.5:
            lo = 1.5; hi = max(hi, lo)
        p0 = 1.0 if rng.random() < 0.5 else float(rng.uniform(0.2, 1.0))
        H = float(rng.uniform(0.5, 8.0)); D = float(rng.uniform(5.0, 40.0)); tj0 = float(rng.uniform(60.0, 120.0))
        treq = float(rng.uniform(0.005, 0.06))
        L = lib.hf_guard_current_limit(lo, hi, p0, H, D, tj0, treq)
        if not L.proved or L.cct_lb < 1.5e-3:
            continue
        stats["proved"] += 1; stats["raised"] += int(L.imax > 1.2 + 1e-6)
        stats["imax_hist"][f"{L.imax:.1f}"] = stats["imax_hist"].get(f"{L.imax:.1f}", 0) + 1
        Tf = float(L.cct_lb) - 1e-3
        scrs = [lo, hi, float(np.exp(rng.uniform(np.log(lo), np.log(hi))))] if hi > lo else [lo]
        for sv in scrs:
            for V in VF:
                add(rows, P0=p0, H=H, D=D, SCR=sv, V1=V, Tf=Tf, IM=float(L.imax)); tj.append(max(tj0, 65.0))
            if p0 == 1.0:
                stats["bracket_checks"] += 1; stats["bracket_violations"] += int(not bracket_ok(1.0, sv, C3, C3["x_edges"]))
            pidx = [k for k in range(len(PB) - 1) if PB[k] <= p0 <= PB[k + 1]][0]
            stats["bracket_checks"] += 1
            stats["bracket_violations"] += int(not bracket_ok(p0, sv, HB, HB["x_edges"], pidx))
    rows = {k: np.array(v, float) for k, v in rows.items()}
    print("part1 rows", len(rows["H"]), flush=True)
    ok, I = batched_sim(rows, want_I=True)
    stats["faults"] = int(len(ok)); stats["slips"] = int((~ok).sum())
    tm = np.concatenate([thermal_batch(I[:, a:a + 600], np.array(tj[a:a + 600])) for a in range(0, I.shape[1], 600)])
    stats["thermal_runs"] = int(len(tm)); stats["thermal_violations"] = int((tm >= th.DESIGN["T_LIM"]).sum())
    stats["max_Tj"] = float(tm.max())
    return stats


def part2(n):
    stats = dict(samples=n, proved=0, faults_cos=0, slips_cos=0, faults_adv=0, slips_adv=0, bracket_checks=0,
                 bracket_violations=0, by_fault={})
    rows = new_rows(); tag = []
    for s in range(n):
        scr = float(np.exp(rng.uniform(np.log(1.5), np.log(40.0))))
        e = 0.0 if rng.random() < 0.5 else float(rng.uniform(0.02, 0.2))
        if scr * (1 - e) < 1.5:
            scr = 1.5 / (1 - e)
        H = float(rng.uniform(0.5, 8.0)); D = float(rng.uniform(5.0, 40.0)); ft = int(rng.integers(1, 4))
        p = Prop(scr, e, H, D)
        d = lib.hf_guard_admit_fault(ctypes.byref(p), 0.0, ft)
        if not d.proved or d.cct_lb < 1.5e-3:
            continue
        stats["proved"] += 1
        bf = stats["by_fault"].setdefault(FAULTS[ft], dict(proved=0, faults=0, slips=0)); bf["proved"] += 1
        Tf = float(d.cct_lb) - 1e-3
        lo, hi = scr * (1 - e), scr * (1 + e)
        scrs = [lo, hi, float(np.exp(rng.uniform(np.log(lo), np.log(hi))))] if e > 0 else [scr]
        for sv in scrs:
            for Vc in VF:
                v1, v2 = seq(FAULTS[ft], Vc)
                i2 = min(i2_dem(v2, 1.0 / sv), KAPPA * 1.2)
                for phi in (0.0, np.pi / 2, np.pi, 3 * np.pi / 2):
                    add(rows, P0=1.0, H=H, D=D, SCR=sv, V1=v1, Tf=Tf, IM=1.2 - i2, cos=E * i2, phi=phi); tag.append((ft, 0))
                add(rows, P0=1.0, H=H, D=D, SCR=sv, V1=v1, Tf=Tf, IM=1.2 - i2, adv=E * i2); tag.append((ft, 1))
            stats["bracket_checks"] += 1; stats["bracket_violations"] += int(not bracket_ok(1.0, sv, UB, UB["x_edges"]))
    rows = {k: np.array(v, float) for k, v in rows.items()}
    print("part2 rows", len(rows["H"]), flush=True)
    ok, _ = batched_sim(rows)
    tag = np.array(tag)
    stats["faults_cos"] = int((tag[:, 1] == 0).sum()); stats["slips_cos"] = int((~ok[tag[:, 1] == 0]).sum())
    stats["faults_adv"] = int((tag[:, 1] == 1).sum()); stats["slips_adv"] = int((~ok[tag[:, 1] == 1]).sum())
    for ft, name in FAULTS.items():
        if name in stats["by_fault"]:
            m = tag[:, 0] == ft
            stats["by_fault"][name]["faults"] = int(m.sum()); stats["by_fault"][name]["slips"] = int((~ok[m]).sum())
    return stats


if __name__ == "__main__":
    n1 = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    n2 = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    t0 = time.time()
    out = dict(part1_current_limit=part1(n1), part2_unbalanced=part2(n2), seconds=None)
    out["seconds"] = time.time() - t0
    json.dump(out, open(HERE / "phys_soundness.json", "w"), indent=1)
    print(json.dumps(out, indent=1))
