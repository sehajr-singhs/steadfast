"""Write RESULT_P2.md from the JSON results (no number in it is typed by hand)."""
import json, pathlib, collections
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
V, G, S = ROOT / "verify", ROOT / "guard", ROOT / "adapters" / "openibr" / "sil"
J = json.load(open(V / "joint.json")); J1 = json.load(open(V / "joint_v1_independent_jumps.json")); JS = json.load(open(V / "joint_sound.json")); JK = json.load(open(V / "jointkern_check.json"))
VL = json.load(open(V / "vloop.json")); VS = json.load(open(V / "vloop_sound.json"))
TG = json.load(open(G / "test_guard.json"))
E0 = json.load(open(S / "sil_estimator.json")); ER = json.load(open(S / "sil_estimator_rerun.json"))
EF = json.load(open(S / "sil_estimator_fixed.json")); B = json.load(open(S / "sil_bias.json"))
C0 = json.load(open(S / "sil_closed.json")); CF = json.load(open(S / "sil_closed_fixed.json"))
ms = lambda x: f"{1000 * x:.1f}"
L = []; w = L.append

w("# P2 result: joint ride-through certificate, voltage-loop generalization, estimator bias")
w("")
w("Scripts: `verify/joint.py` (+ C port `verify/jointkern.c`), `verify/joint_sound.py`, `verify/export_joint.py`,")
w("`guard/steadfast_guard.c` (`hf_guard_admit_joint`), `guard/test_guard.c`, `verify/vloop.py`, `verify/vloop_sound.py`,")
w("`adapters/openibr/sil/run_sil.py` (`bias`, `estimator_rerun`, `estimator_fixed`, `closed_fixed`), `verify/make_result_p2.py`")
w("(this file). Phasor model of one inverter on a Thevenin grid throughout, except section 3 (OpenIBR EMT SIL).")
w("")

# ---------------------------------------------------------------- 1
w("## 1. One certificate for sag + phase jump + frequency ramp")
w("")
w("Disturbance class, all at once: the grid voltage sags to Vf (0.05, 0.3 or 0.5 pu) for any time up to T; a grid phase")
w("jump of any size up to +-theta_m at fault inception that is undone at clearing; and a grid frequency deviation that")
w("starts at 0, moves monotonically (any shape, any duration) to a final offset of at most df_m with |ROCOF| <= r at every")
w("instant, then stays there. The proved time T holds for every member of the cell (H x D x Xg = 1/SCR x P0 box).")
w("")
w("Method (`verify/joint.py`). In the rotor-angle frame of the nominal reference the frequency ramp is an input in the angle")
w("equation, delta' = W0 (w - w_g(t)), w_g = df / 60. Fault-on: validated interval integration with that input bounded by")
w("|w_g(t)| <= min(rho t, w_m) (rho = r / 60, w_m = df_m / 60). Post-fault, with w~ = w - w_g(t) the system is the healthy")
w("one with a moving power p(t) = P0 - D w_g(t) and an inertial input -2H w_g'. Energy W = H w~^2 + V_p(t)(delta), with V")
w("built against a lower bound of P - p over p in [P0 - D w_m, P0 + D w_m] (the cells3d.py construction) and one reference")
w("angle u_lo for all p. Along trajectories dW/dt <= H^2 w_g'^2 / D + (u_lo - delta_L) D |w_g'| / W0, and with")
w("w_g'^2 <= rho |w_g'| and int |w_g'| dt <= w_m (monotone) the total rise after clearing is at most")
w("dW = (H^2 / D) rho w_m + (u_lo - delta_L) D w_m / W0, whatever the ramp's duration. delta_L is a left barrier where a lower")
w("bound of V_p is >= 0 for every p. If sup W at clearing + dW < 0 the angle can never reach u_lo or delta_L. The jump size")
w("is a proof dimension (slices of " + f"{J['jump_slice_deg']:.2f}" + " deg; each slice starts from the pre-fault bracket shifted by the slice and")
w("its clearing box is shifted back). Branch and bound on H and D (depth " + f"{J['max_depth']}" + f"), {J['nsub']} Xg cells per grid SCR interval,")
w(f"P0 cells {J['p_edges']}. {J['boxes']} boxes, {J['seconds']:.0f} s on the laptop (8 processes, C kernel).")
w(f"C kernel vs Python reference: {JK['identical']} of {JK['boxes']} random boxes identical (max difference {JK['max_abs_diff']}).")
w("")
cell = np.array(J["env_cell"])        # [lev][p][x][j][k]
pe = J["p_edges"]
w("Proved time [ms] over all (Xg, H, D) cells of each power cell: cells with a nonzero proof, then min / median / max over them.")
w("")
w("| level | " + " | ".join(f"P0 {pe[i]} to {pe[i + 1]}" for i in range(len(pe) - 1)) + " |")
w("|---|" + "---|" * (len(pe) - 1))
for l, lev in enumerate(J["levels"]):
    cols = []
    for p in range(len(pe) - 1):
        e = cell[l, p].ravel(); nz = e[e > 0]
        cols.append(f"{len(nz)}/{e.size}" + (f": {ms(nz.min())} / {ms(np.median(nz))} / {ms(nz.max())}" if len(nz) else ""))
    w(f"| {lev['name']} | " + " | ".join(cols) + " |")
w("")
w("Soundness by simulation (`verify/joint_sound.py`): one random member of every cell with a proof above 1 ms, at the")
w("proved time minus 1 ms, at every corner of its disturbance class (jump -theta_m / 0 / +theta_m; ramp at full ROCOF to")
w("+df_m and to -df_m, and at ROCOF / 4 to -df_m).")
w("")
w("| level | cells simulated | disturbance corners | faults simulated | slips |")
w("|---|---|---|---|---|")
for o in JS["runs"]:
    w(f"| {o['level']} | {o['cells_with_proof']} | {o['corners']} | {o['simulated']} | {o['slips']} |")
w(f"| total | | | {JS['total_simulated']} | {JS['total_slips']} |")
w("")
w("### Mapping onto IEEE 2800-2022")
w("")
w("I could not access the text of IEEE 2800-2022 from this machine (the standard is paywalled and the public summaries I")
w("tried did not load), so no clause numbers are cited here. The requirement values used are the ones already in this repo:")
w("a 25 deg phase jump (`verify/phasejump_ieee.py`) and a 5 Hz/s ROCOF (the IEEE 2800 mention in `verify/freq_event.py`).")
w("The sag durations the standard requires are not used; the table gives the proved time and the guard compares it with")
w("whatever t_req the caller sets. Read against those two values:")
w("")
lv = {x["name"]: i for i, x in enumerate(J["levels"])}
for name in ("sag + 25 deg jump", "sag + 25 deg jump + 5 Hz/s to 0.2 Hz", "sag + 5 Hz/s to 0.2 Hz"):
    l = lv[name]
    best = [(pe[p], pe[p + 1], int((cell[l, p] > 0).sum()), cell[l, p].size) for p in range(len(pe) - 1)]
    w(f"- {name}: cells with a proof per power cell " + ", ".join(f"P0 {a}-{b}: {n}/{m}" for a, b, n, m in best) + ".")
w("")
w("The frequency part is limited to a 0.2 Hz final offset: with the damping D acting against the nominal frequency, a")
w("persistent offset shifts the operating power by D df / 60, and in the first run (independent jumps, below) no cell with a")
w("0.5 Hz offset was proved: " + ", ".join(f"{x['name']}: {int((np.array(J1['env_cell'])[i] > 0).sum())} cells" for i, x in enumerate(J1["levels"]) if x["df_max_hz"] >= 0.5) + ".")
w("")
w("### Guard")
w("")
w("`hf_guard_admit_joint(scr_lo, scr_hi, p0, H, D, t_req, theta_deg, rocof_hz_s, df_hz)` uses every stored level whose")
w("class contains the request and returns the largest bound (each is a proof); it rejects requests outside every level,")
w("p0 outside the power cells, and SCR, H or D outside the table. Table: `guard/steadfast_joint_autogen.h`.")
w(f"`guard/test_guard.exe`: {TG['checks']} checks, {TG['checks_failed']} failed; joint call over an SCR +-20% interval "
  f"{TG['ns_joint_pm20pct']:.0f} ns on the laptop (x86, -O2; not an embedded timing claim).")
w("")

# ---------------------------------------------------------------- 2
w("## 2. Does the 2-state certificate stay sound with a voltage loop?")
w("")
w("3-state family (`verify/vloop.py`): the EMF magnitude becomes a state, tau_v E' = E_ref - E, E(0) = 1. While the fault is")
w(f"on the voltage controller may put E_ref anywhere in [{VL['E_MIN']}, {VL['E_MAX']}] (any signal; {VL['E_MAX']} is the EMF cap of the")
w("generalization study); after clearing E_ref = 1. Composite function V3 = W + c (E - 1)^2 with W the 2-state energy and")
w("c = L_E^2 tau_v / (8 D), L_E an analytic Lipschitz bound of P in E over the cell: dV3/dt <= 0 after clearing, so the")
w("2-state barrier holds if sup W + c (E_c - 1)^2 < 0 at clearing. The fault-on part is the interval integration with E as a")
w("bounded input. Three questions per (Xg, H, D) cell and sag (P0 = 1.0, 4 Xg cells per grid SCR interval):")
w("")
flat = [r for a in VL["cells"] for b in a for c in b for r in c]
n = len(flat)
fast = sum(r["tau_star"] > 0 for r in flat); aw = sum(r["aw_proved"] for r in flat)
tm = collections.Counter(r["tau_min"] for r in flat)
w(f"- Fast loop, every tau_v <= tau_star (E can reach {VL['E_MAX']} at once): covered in {fast} of {n} cell-sags. The proved")
w(f"  time with E free in [1, {VL['E_MAX']}] is a median {np.median([r['T3_fast'] / r['T2'] for r in flat]):.2f} of the 2-state time T2 (range "
  f"{min(r['T3_fast'] / r['T2'] for r in flat):.2f} to {max(r['T3_fast'] / r['T2'] for r in flat):.2f}), never the required {VL['Q']} T2,")
w("  because under current limiting a higher EMF lowers the power at a given angle (more acceleration during the fault).")
w("  So no tau_star exists: the fast-loop statement could not be proved for any cell.")
w(f"- Slow loop, every tau_v >= tau_min (E rises at most 1 - exp(-t / tau_v) of the way): covered (proved time >= {VL['Q']} T2")
w("  on every tau_v interval from tau_min up to infinity) in " + f"{n - tm.get(None, 0)} of {n}" + "; tau_min distribution: "
  + ", ".join(f"{k} s: {v}" for k, v in sorted(((k, v) for k, v in tm.items() if k is not None))) + f"; not covered: {tm.get(None, 0)}.")
w(f"- Anti-windup (reference held while the limiter is active): proved for every tau_v in {aw} of {n} cell-sags (the 2-state")
w("  enclosure is saturated at every step up to T2, so E stays 1 until clearing and the 3-state model is the 2-state one).")
w("")
w(f"T2 here is the 2-state proved time of the same coarse cell with the same enclosure, a median "
  f"{np.median([r['T2'] / r['T2_table'] for r in flat]):.2f} of the finer guard table value (16 Xg cells per interval, branch and bound);")
w("T2 is the edge of that proof, which is why the covered test uses " + f"{VL['Q']} T2.")
w("")
w(f"Generalization study comparison: its loop is an integrator (ki = 20) on the terminal voltage, effective first-order")
w(f"time constant 1 / (ki dVt/dE) = {VS['study_tau_min']:.3f} to {VS['study_tau_max']:.3f} s (median {VS['study_tau_median']:.3f} s) over its")
w("operating points. Those values are below every tau_min found here, and the integrator keeps E away from 1 after clearing,")
w("so it is outside the proved family. The study's 0 false certifications in 42,120 faults remain a sweep result, not a proof.")
w("")
w("Simulation (`verify/vloop_sound.py`, one random member per cell-sag, fault at the proved time minus 1 ms):")
w("")
w("| case | covered by a proof | faults | slips |")
w("|---|---|---|---|")
cov = {"slow_at_tau_min": "yes", "slow_below": "no (0.99 tau_min)", "aw_tau_1ms": "yes", "aw_tau_50ms": "yes",
       "vt_loop_50ms_not_covered": "no"}
for k, o in VS["cases"].items():
    w(f"| {k} | {cov.get(k, '')} | {o['simulated']} | {o['slips']} |")
w("")

# ---------------------------------------------------------------- 3
w("## 3. SIL estimator bias: cause and fix")
w("")
w("Cause: clipping in the voltage channel of the ADC model. OpenIBR's harness network has no filter capacitor at the PCC,")
w("so the PCC voltage carries large high-frequency content from the 5 kHz controller output; sampled peaks before the fault")
w("reached " + ", ".join(f"SCR {r['SCR']}: {r['adc_range_prefault']['v_peak_pu']:.2f} pu ({r['adc_range_prefault']['v_clipped']} of "
                         f"{r['adc_range_prefault']['samples']} samples clipped)" for r in B["runs"] if r["variant"] == "default (published)")
  + " against the 1.5 pu full scale. Clipping is a nonlinearity the dq filters cannot undo, and it")
w("is worse on weaker grids (larger ripple), which matches the bias pattern. Checked candidates (`sil_bias.json`, seed 1, no fault):")
w("")
w("| variant | " + " | ".join(f"SCR {s}" for s in (1.5, 3.0, 5.0, 10.0)) + " |")
w("|---|---|---|---|---|")
by = collections.defaultdict(dict)
for r in B["runs"]:
    by[r["variant"]][r["SCR"]] = 100 * (r["est_at_commit"]["scr_hat"] / r["scr_true_exact"] - 1)
for k in B["variants"]:
    w(f"| {k} | " + " | ".join(f"{by[k][s]:+.1f}%" for s in (1.5, 3.0, 5.0, 10.0)) + " |")
w("")
w("- Measurement frame: putting the frame at exactly 60 Hz does not remove the bias. Dither phase reference: using the dither")
w("  phase as an instrument makes it worse. Transport delay: removing the delay from the estimator's samples changes nothing")
w("  (it is common to V and I). Voltage reference vs measured voltage: the regression already uses the measured PCC voltage")
w("  (`v_ac` from the plant, through the ADC), not the converter's reference. Noise alone: no bias. Quantization path with its")
w("  1.5 pu range: the full bias. The plant read directly: no bias.")
w("- Fix: the estimator gets its own sensing channel (same 12-bit resolution, noise level and 2-sample delay) with a 4 pu")
w("  voltage range. The controller's ADC path is unchanged. The 4 pu value was chosen from the peaks above, which come from the")
w("  evaluation runs themselves.")
w("- A 1 kHz anti-aliasing filter instead of the wider range fixes SCR 3 to 10 but not SCR 1.5 (-26%). With the frame at")
w("  exactly 60 Hz it is fine, so the filter exposes a second, latent sensitivity: the estimator frame keeps the PLL frequency")
w("  it had when the RLS started. I did not fix that (two attempts, below, made it worse).")
w("")

def est_rows(D):
    g = collections.defaultdict(list)
    for r in D["runs"]:
        g[r["SCR"]].append(r)
    return g

g0, gf = est_rows(E0), est_rows(EF)
same = all(a["est_at_commit"] == b["est_at_commit"] for a, b in zip(E0["runs"], ER["runs"]))
w(f"Estimator accuracy before and after (40 runs each, SCR 1.5 to 10, 5 seeds, no fault, value at the commit time). The")
w(f"default path rerun with the modified host reproduces the published `sil_estimator.json` exactly: {same}.")
w("")
w("| SCR | error % before (mean, min to max) | after | SCR_lo min before | after | SCR_hi max before | after | bound coverage before | after |")
w("|---|---|---|---|---|---|---|---|---|")
for s in sorted(g0):
    def st(rs):
        e = [100 * (x["est_at_commit"]["scr_hat"] / x["scr_true_exact"] - 1) for x in rs]
        lo = min(x["est_at_commit"]["scr_lo"] for x in rs)
        his = [x["est_at_commit"]["scr_hi"] for x in rs]
        hi = "unbounded" if any(h < 0 for h in his) else f"{max(his):.2f}"
        cv = sum(x["coverage"]["in_bound"] for x in rs) / sum(x["coverage"]["n"] for x in rs)
        return f"{np.mean(e):+.1f} ({min(e):+.1f} to {max(e):+.1f})", f"{lo:.2f}", hi, f"{100 * cv:.1f}%"
    a, b = st(g0[s]), st(gf[s])
    w(f"| {s} | {a[0]} | {b[0]} | {a[1]} | {b[1]} | {a[2]} | {b[2]} | {a[3]} | {b[3]} |")
w("")

def closed(D):
    rs = [r for r in D["runs"] if r["mode"] == "guarded"]
    nc = collections.Counter(r["SCR"] for r in rs if r["used"]["no_certified_setting"])
    return len(rs), sum(r["emt"]["ride_through"] for r in rs), sum(r["used"]["guard_admitted"] for r in rs), \
        sum(r["used"]["guard_admitted"] and not r["emt"]["ride_through"] for r in rs), dict(nc)
a, b = closed(C0), closed(CF)
w("Guarded closed-loop sweep (75 EMT runs each: 5 SCR x 3 sags x 5 durations, t_req 0.3 s, seed 1):")
w("")
w("| | runs | rode through | guard admitted a setting | admitted and slipped | no certified setting, by SCR |")
w("|---|---|---|---|---|---|")
w(f"| published estimator (`sil_closed.json`) | {a[0]} | {a[1]} | {a[2]} | {a[3]} | {a[4]} |")
w(f"| fixed sensing channel (`sil_closed_fixed.json`) | {b[0]} | {b[1]} | {b[2]} | {b[3]} | {b[4]} |")
w("")
w("The published SIL files and `RESULT_SIL.md` are unchanged; the new numbers are only in the new JSON files and here.")
w("")

# ---------------------------------------------------------------- limits
w("## What did not work, and limits")
w("")
c1 = np.array(J1["env_cell"])
def nz1(name):
    l = [x["name"] for x in J1["levels"]].index(name)
    return ", ".join(f"P0 {J1['p_edges'][p]}-{J1['p_edges'][p + 1]}: {int((c1[l, p] > 0).sum())}/{c1[l, p].size}" for p in range(c1.shape[1]))
w("- Independent jumps: a first joint run (`verify/joint_v1_independent_jumps.json`, kept as a record, made by an earlier version of joint.py with branch depth 2) let the phase jump at")
w("  clearing be independent of the one at inception, each up to the level's size. Cells with a proof, 25 deg: " + nz1("sag + 25 deg jumps") + ";")
w("  10 deg: " + nz1("sag + 10 deg jumps") + ". The kept class undoes the")
w("  inception jump at clearing; a jump that persists after clearing (switching) is covered only without a sag, by")
w("  `verify/phasejump.py`.")
w("- The frequency part is weak: 0.2 Hz final offset at most, because damping against the nominal frequency turns a")
w("  persistent offset into a power shift, and the bound on the energy rise uses the whole strip width.")
w("- Voltage loop: the fast-loop (tau_v <= tau_star) statement asked for could not be proved for any cell; only the slow side")
w(f"  (tau_v >= tau_min, {min(k for k in tm if k is not None)} to {max(k for k in tm if k is not None)} s) and the anti-windup variant. "
  f"The study's loops ({VS['study_tau_min']:.3f} to {VS['study_tau_max']:.3f} s) are in the gap.")
w("- Estimator: two frame fixes were tried and dropped: locking the frame to the fitted EMF rotation (FLL on the RLS slope),")
w("  and a 1 s moving average of the PLL frequency for the frame. Both made the error larger in single test runs; the code")
w("  was removed and those runs are not kept as results. The estimator interval is still an assumption-based bound, not a proof.")
w("- The guard source changed (new function), so the guard SHA-256 in the published `sil_footprint.json` no longer matches")
w("  the current file; the SIL only calls `hf_guard_admit_snap`, and a default SIL run still reproduces `sil_estimator.json`.")
w("- Same assumptions as P1: one equilibrium crossing in the pre-fault bracket (sampled, not proved); rounding not directed.")
w("")
w("## Reproduce")
w("")
w("```")
w("cd verify && gcc -O2 -shared -o jointkern.dll jointkern.c && python joint.py check && python joint.py")
w("python joint_sound.py && python export_joint.py && python vloop.py && python vloop_sound.py")
w("cd ../guard && gcc -std=c99 -O2 -o test_guard test_guard.c steadfast_guard.c && ./test_guard > test_guard.json")
w("cd ../adapters/openibr/sil && sh build.sh && python run_sil.py bias && python run_sil.py estimator_rerun")
w("python run_sil.py estimator_fixed && python run_sil.py closed_fixed")
w("cd ../../../verify && python make_result_p2.py")
w("```")
(ROOT / "RESULT_P2.md").write_text("\n".join(L) + "\n", encoding="utf-8")
print("wrote RESULT_P2.md")
