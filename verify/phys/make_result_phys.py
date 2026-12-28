"""Write RESULT_PHYS.md from the JSON files (nothing typed by hand except prose)."""
import json, pathlib
import numpy as np

HERE = pathlib.Path(__file__).parent
ROOT = HERE.parent.parent
T = json.load(open(HERE / "thermal.json")); S = json.load(open(HERE / "headroom_summary.json"))
A = json.load(open(HERE / "headroom_A.json")); B = json.load(open(HERE / "headroom_B.json"))
U = json.load(open(HERE / "unbalanced_k0.5.json")); U0 = json.load(open(HERE / "unbalanced_k0.json"))
C3 = json.load(open(HERE.parent / "cells3d.json")); K = json.load(open(HERE / "check_kernel.json"))
SND = json.load(open(ROOT / "bench" / "phys_soundness.json")); G = json.load(open(ROOT / "guard" / "test_guard.json"))
TI = json.load(open(ROOT / "bench" / "phys_tightness.json")); RC = json.load(open(ROOT / "bench" / "repro_check.json"))
dev, des = T["device"], T["design"]
IM = T["imax_grid"]; TJ = T["tj0_edges"]
BANDS = [(64, 80, "1.5 to 2"), (48, 64, "2 to 3"), (32, 48, "3 to 5"), (16, 32, "5 to 10"), (0, 16, "10 to inf")]
HC = ["0.5 to 1", "1 to 2", "2 to 4", "4 to 8"]; DC = ["5 to 10", "10 to 20", "20 to 40"]
L = []
w = L.append


def ms(x):
    return f"{1e3 * x:.1f}"


w("# Physics extensions: electro-thermal current headroom and unbalanced faults\n")
w("Scripts: `verify/phys/thermal.py`, `verify/phys/cellphys.c` (box integrator), `verify/phys/physcommon.py`, "
  "`verify/phys/check_kernel.py`, `verify/phys/headroom.py`, `verify/phys/combine_headroom.py`, `verify/phys/unbalanced.py`, "
  "`verify/phys/export_phys.py`, `bench/phys_soundness.py`, `bench/phys_tightness.py`, `guard/steadfast_guard.c`, `guard/test_guard.c`, "
  "`verify/phys/make_result_phys.py` (this file). Data: `verify/phys/*.json`, `bench/phys_soundness.json`, `bench/phys_tightness.json`, `guard/test_guard.json`.\n")
w("Same phasor model of one generic grid-forming inverter as the rest of the repository. Not EMT, not hardware.\n")

g = S["gain_rated"]
w("## Summary\n")
w(f"- Thermal-aware short-term current limit: over {g['cells']} rated-power cells (80 SCR cells x 12 (H, D) cells x "
  f"{len(g['feasible_tj0_cells'])} Tj0 cells from {g['feasible_tj0_cells'][0][0]:.0f} to {g['feasible_tj0_cells'][-1][1]:.0f} C) the certified "
  f"ride-through time with the best proved limit is a median {g['median_ratio']:.2f} times the one at the fixed 1.2 pu cap "
  f"(range {g['min_ratio']:.2f} to {g['max_ratio']:.2f}; median gain {g['median_gain_ms']:.1f} ms, largest {g['max_gain_ms']:.1f} ms). "
  f"The thermal-aware limit is never worse than the fixed one (cells where the fixed one is better: {g['cells_where_fixed_better']}), "
  f"since 1.2 pu is one of the candidates.")
p1 = SND["part1_current_limit"]; p2 = SND["part2_unbalanced"]
w(f"- Soundness by simulation through the C guard: {p1['faults']} faults at the proved time minus 1 ms with the chosen limit "
  f"({p1['raised']} of {p1['proved']} proved samples above 1.2 pu): **{p1['slips']} slips**; {p1['thermal_runs']} junction "
  f"temperature runs on the datasheet's 4-term network: **{p1['thermal_violations']} thermal violations** (max Tj {p1['max_Tj']:.1f} C, limit {des['T_LIM']:.0f} C).")
w(f"- Unbalanced faults (SLG, LL, LLG) with a dual-sequence limit |I1| + |I2| <= 1.2 pu and the 2-omega ripple as a bounded "
  f"disturbance: proved on the same 80 x 12 cells. Simulation: {p2['faults_cos'] + p2['faults_adv']} faults "
  f"({p2['faults_cos']} with the real ripple at 4 phases, {p2['faults_adv']} with the worst constant disturbance): "
  f"**{p2['slips_cos'] + p2['slips_adv']} slips**.")
ub = np.array(U["env_cell"]); bal = np.array(C3["env_cell"])
for f, ft in enumerate(U["faults"]):
    r = ub[:, f] / np.maximum(bal, 1e-9)
    w(f"  - {ft}: proved time / balanced proved time (min over the three voltages each, same cell): median {np.median(r):.2f}, range {r.min():.2f} to {r.max():.2f}.")
w(f"- Guard: {G['checks']} checks, {G['checks_failed']} failed. New calls `hf_guard_current_limit` and `hf_guard_admit_fault`; "
  "every earlier function is unchanged.\n")

w("## 1. Electro-thermal headroom\n")
w("### Device and loss model\n")
w(f"Device: **{dev['part']}**, {dev['rev']}, [{dev['url']}]({dev['url']}). 1200 V, IDN = {dev['IDN']:.0f} A, "
  f"IDRM = {dev['IDRM']:.0f} A, SiC trench MOSFET half bridge. The model is one switch position (one MOSFET die with its body diode).\n")
w("| parameter | value | source |\n|---|---|---|")
w(f"| R_DS(on), ID = 150 A, VGS = 18 V | {dev['Ron_mohm'][0]} / {dev['Ron_mohm'][1]} / {dev['Ron_mohm'][2]} mOhm at {dev['Ron_T'][0]:.0f} / {dev['Ron_T'][1]:.0f} / {dev['Ron_T'][2]:.0f} C | table 5 |")
w(f"| R_on(Tj) between them | chords (the R_DS(on)(Tj) curve is convex, so chords lie above it) | figure R_DS(on) = f(Tvj) |")
w(f"| current factor k(Ipk) | 1 + {dev['Ron_k300']} max(0, (Ipk - 150 A)/150 A) | figure R_DS(on) = f(ID): 13.1/11.6 at 175 C, 300 A |")
w(f"| E_on + E_off <= a + b i | a = {dev['a_ts'] * 1e3:.2f} mJ, b = {dev['b_ts'] * 1e6:.2f} uJ/A (7.0 mJ at 300 A) | figures E_on, E_off = f(ID), 175 C, 600 V, RGon 2.7 ohm, RGoff 0.51 ohm; table at 150 A: {dev['E_on_150'] * 1e3:.2f} + {dev['E_off_150'] * 1e3:.3f} mJ |")
w(f"| E_rec <= a + b i | a = {dev['a_rr'] * 1e3:.2f} mJ, b = {dev['b_rr'] * 1e6:.2f} uJ/A (2.1 mJ at 300 A) | figure E_rec = f(ISD), 175 C, tdead 1 us; table at 150 A: {dev['E_rec_150'] * 1e3:.2f} mJ |")
w(f"| body diode V_SD | <= {dev['VSD_max']} V | table 7 (max 5.35 V at 150 A) and figure (about 4.8 V at 300 A) |")
w(f"| Z_thJH Foster, 4 terms | r = {dev['foster_r']} K/W, tau = {dev['foster_tau']} s (sum {sum(dev['foster_r']):.3f} = R_thJH {dev['Rth_JH']}) | figure Z_th = f(t), table 5 |")
w(f"| Tvj,op | up to {dev['Tvj_op_max']:.0f} C, above 150 C only under overload (AN 2021-13) | table 5 and note |")
w(f"| switching frequency f_sw | {des['f_sw'] / 1e3:.0f} kHz | design choice |")
w(f"| dead time | {des['t_dead'] * 1e6:.1f} us | = the datasheet's switching-loss test condition |")
w(f"| DC link | {des['V_dc']:.0f} V | = the datasheet's switching test voltage, so no voltage scaling of E_sw |")
w(f"| heat sink T_H | {des['T_H']:.0f} C, constant over the event | = the datasheet's IDDC rating condition |")
w(f"| junction limit T_LIM | {des['T_LIM']:.0f} C | the normal Tvj,op limit (the overload extension to 175 C is not used) |")
w(f"| 1 pu current | {des['I_base_pk']:.1f} A peak ({des['I_base_pk'] / 2 ** 0.5:.1f} A rms) | chosen so that 1.8 pu reaches IDRM = 300 A, which keeps every current inside the datasheet curves |")
w("")
w("Loss per die, sinusoidal current of RMS I (pu x base) and peak Ipk, synchronous rectification:\n")
w("    P_loss = 1/2 R_on(Tj) k(Ipk) I^2  +  f_sw [ (a_ts + a_rr)/2 + (b_ts + b_rr) Ipk / pi ]  +  2 f_sw t_dead V_SD Ipk / pi\n")
w("The first term is the conduction loss I_rms^2 R_on(Tj) of the leg shared by the two switches (each conducts half the time "
  "on average); the second is f_sw E_sw(V, I) averaged over the half cycle in which this die hard-switches (E_on + E_off) or "
  "recovers (E_rec); the third is body-diode conduction in the two dead times per period.\n")
w("| limit [pu] | loss bound at T_LIM [W] | loss at 100 C [W] | steady-state Tj bound [C] |\n|---|---|---|---|")
for k, v in T["losses"].items():
    w(f"| {k} | {v['P_bar_at_TLIM']:.1f} | {v['P_at_100C']:.1f} | {v['Tj_ss_bound']:.1f} |")
w("\nSo the static 1.2 pu cap is a continuous rating with margin (steady state at most "
  f"{T['losses']['1.2']['Tj_ss_bound']:.1f} C), and 1.5 pu or more is not continuous-safe. The question is how long the higher limits are safe.\n")
fit = T["fit"]
w("### 2-state Foster model\n")
w(f"Fitted to the datasheet's 4-term Z_th as an upper envelope (linear program over r for a grid of tau pairs): "
  f"r = ({fit['r'][0]:.5f}, {fit['r'][1]:.5f}) K/W, tau = ({fit['tau'][0]:.5f}, {fit['tau'][1]:.5f}) s. "
  f"Z2(t) >= Z4(t) checked for 0 <= t <= 1 s with a monotone bracket (Z2 at each grid point against Z4 at the next) plus "
  f"a slope argument near t = 0: {fit['envelope_ok']}. Over 1 to 250 ms Z2/Z4 is a median {fit['overestimate_ratio_1ms_250ms']['median']:.3f} "
  f"(max {fit['overestimate_ratio_1ms_250ms']['max']:.3f}). At 250 ms: Z2 = {fit['Z2_250ms']:.4f}, Z4 = {fit['Z4_250ms']:.4f} K/W.\n")
w("### Thermal proof\n")
w("For a limit Imax during a fault of length t and 1.2 pu after it, the junction temperature is bounded by\n")
w("    Tj(s) <= T_H + F(s) + Pbar Z2(s)                                          (during the fault, s <= t)")
w("    Tj(s) <= T_H + F(s) + P12 Z4(s) + (Pbar - P12) (Z4(s) - Z4(s - t))      (after clearing, s >= t, up to 60 s plus a tail bound)\n")
w("Pbar and P12 are the loss bounds at Imax and 1.2 pu with R_on at T_LIM (valid as long as Tj stays below T_LIM, which the bound "
  "itself then proves, by continuity). F(s) is the largest free response of the datasheet network over every split of "
  "Tj0 - T_H between its nodes, with each node capped at r_i P12. The cap is the pre-fault assumption: before the fault the "
  "current stayed within the static 1.2 pu cap, so each Foster node (a first-order lag driven by r_i P >= 0) is at most r_i P12. "
  f"Under it Tj0 cannot exceed {T['losses']['1.2']['Tj_ss_bound']:.1f} C, and hotter Tj0 cells get no proof. The worst split fills "
  "the slowest nodes first. The proved thermal time t_th is the longest t (0.2 ms grid, cap 250 ms) with both bounds below T_LIM.\n")
tt = np.array(T["t_th"])
feas = [c for c in range(len(TJ) - 1) if tt[0, c] > 0]
w("t_th [ms] (250.0 = the cap; Tj0 cell [lo, hi] C, the proof uses hi):\n")
w("| limit [pu] | " + " | ".join(f"{TJ[c]:.0f}-{TJ[c + 1]:.0f}" for c in feas) + " |")
w("|---|" + "---|" * len(feas))
for i, im in enumerate(IM):
    w(f"| {im:.1f} | " + " | ".join(ms(tt[i, c]) for c in feas) + " |")
w(f"\nTj0 cells above {TJ[feas[-1] + 1]:.0f} C: t_th = 0 for every limit (not reachable under the pre-fault assumption).\n")
w("### Energy proof with a raised fault-on limit\n")
w("The limit applies during the fault and returns to 1.2 pu at clearing, so the post-fault energy function and basin "
  "condition are exactly those of `verify/cells3d.py`; only the fault-on power enclosure changes (the angle and Xg Lipschitz "
  "bounds are re-derived with the larger limit). `cellphys.c` with limit 1.2 pu and no disturbance reproduces `cellkern.c` "
  f"exactly on {K['identical_to_cellkern']} of {K['boxes']} random boxes (max difference {K['max_abs_diff']}); the 1.2 pu slice of the "
  f"new rated table equals `verify/cells3d.json` in {S['check_imax12_equals_cells3d']['identical']} of {S['check_imax12_equals_cells3d']['total']} values.\n")
w("Rated power, 80 SCR cells x 12 (H, D) cells, min over the three sags, energy proof only [ms]:\n")
w("| fault-on limit [pu] | median | min | max | median ratio to 1.2 pu |\n|---|---|---|---|---|")
for k, v in S["energy_rated_by_imax_ms"].items():
    w(f"| {k} | {v['median']:.1f} | {v['min']:.1f} | {v['max']:.1f} | {v['median_ratio_to_1p2']:.2f} |")
w("\n### Combined: certified CCT, thermal-aware limit vs the fixed 1.2 pu cap\n")
w("Per cell the proved time with limit Imax is min(energy proof, thermal proof). Fixed cap: Imax = 1.2. Thermal-aware: "
  "the best Imax in the grid 1.2, 1.3, ..., 1.8 for that cell and Tj0 cell.\n")
w("| Tj0 cell [C] | median fixed [ms] | median thermal-aware [ms] | median ratio | limit chosen (count of cells per pu value) |\n|---|---|---|---|---|")
for k, v in S["gain_by_tj0"].items():
    h = ", ".join(f"{a}: {b}" for a, b in v["imax_used_hist"].items() if b)
    w(f"| {k} | {v['median_fixed_ms']:.1f} | {v['median_aware_ms']:.1f} | {v['median_ratio']:.2f} | {h} |")
w("\nPer sag depth (the tables use the minimum over the three sags, which is almost always the deepest):\n")
w("| sag [pu] | median fixed [ms] | median thermal-aware [ms] | median ratio | max ratio | max gain [ms] | cells where the thermal proof caps 1.8 pu |\n|---|---|---|---|---|---|---|")
for k, v in S["per_sag"].items():
    w(f"| {k} | {v['median_fixed_ms']:.1f} | {v['median_aware_ms']:.1f} | {v['median_ratio']:.2f} | {v['max_ratio']:.2f} | {v['max_gain_ms']:.1f} | {v['thermal_caps_1p8']} |")
w("\nWhole SCR grid interval (min over its 16 sub-cells), H 4 to 8 s, D 20 to 40, fixed / thermal-aware [ms]:\n")
first = next(iter(S["gain_by_band"].values()))["H4-8_D20-40_fixed_aware_ms_by_tj0"]
w("| SCR | " + " | ".join(first.keys()) + " |")
w("|---|" + "---|" * len(first))
for a, b, n in BANDS:
    key = {"1.5 to 2": "1.5-2", "2 to 3": "2-3", "3 to 5": "3-5", "5 to 10": "5-10", "10 to inf": "10-inf"}[n]
    row = S["gain_by_band"][key]["H4-8_D20-40_fixed_aware_ms_by_tj0"]
    w(f"| {n} | " + " | ".join(f"{x[0]} / {x[1]}" for x in row.values()) + " |")
w("\nLargest proved limit I_max(Tj0, t) [pu] over the whole SCR interval 3 to 5, per (H, D) cell (0 = nothing proved, "
  "not even 1.2 pu):\n")
for tk, tab in S["imax_table"].items():
    w(f"t = {tk}:\n")
    w("| Tj0 cell | " + " | ".join(f"H {h}, D {d}" for h in HC for d in DC) + " |")
    w("|---|" + "---|" * 12)
    for c, lim in tab.items():
        w(f"| {c} | " + " | ".join(f"{x:.1f}" for row in lim for x in row) + " |")
    w("")
w("Pre-fault power cells (coarser SCR cells, nsub 4, depth 2), medians over SCR and (H, D) cells and feasible Tj0 cells:\n")
w("| P0 cell [pu] | median fixed [ms] | median thermal-aware [ms] | median ratio | largest proved [ms] |\n|---|---|---|---|---|")
for k, v in S["p0_table"].items():
    w(f"| {k} | {v['median_fixed_ms']:.1f} | {v['median_aware_ms']:.1f} | {v['median_ratio']:.2f} | {v['max_aware_ms']:.1f} |")
w(f"\nCompute: rated table {A['boxes']} boxes, P0 table {B['boxes']} boxes (C kernel, 3 processes on a shared laptop).\n")

w("## 2. Unbalanced faults\n")
w("Fault classes as source sags with characteristic voltage V (Bollen's sag types, inverter behind a delta winding so no "
  "zero sequence): SLG V1 = (2 + V)/3, |V2| = (1 - V)/3; LL V1 = (1 + V)/2, |V2| = (1 - V)/2; LLG V1 = (1 + 2V)/3, |V2| = (1 - V)/3; "
  "V = 0.05, 0.3, 0.5 as in the balanced study.\n")
w("- Negative sequence: zero internal negative-sequence EMF behind the same virtual impedance, demanded current "
  "|V2| / |R + j(XV + Xg)|.")
w("- Limiter: |I1| + |I2| <= Imax = 1.2 pu. This is the peak form: the peak phase current over all phases and times is exactly "
  "|I1| + |I2|, so it is the variant that protects the switches. The circular form |I1|^2 + |I2|^2 <= Imax^2 lets a phase reach "
  "sqrt(2) Imax. Allocation: |I2| = min(demand, kappa Imax) with kappa = 0.5 (grid codes ask for negative-sequence current), "
  "positive sequence keeps its circular limiter with I1max = Imax - |I2|.")
w("- Swing equation power at the internal EMF (as in `model.py`): mean = positive-sequence power, plus a 2-omega ripple of "
  "amplitude E |I2|. The certificate treats the ripple as any disturbance |d(t)| <= E |I2|max during the fault. After "
  "clearing V2 = 0, I2 = 0 and the limit is 1.2 pu again, so the post-fault certificate is the published one.")
w("- Proof: the fault-on enclosure takes the positive-sequence source V1, the limit interval [Imax - I2hi, Imax - I2lo] over the "
  "Xg box (4 slices, Lipschitz pad Ls (i1hi - i1lo)/8) and the ripple bound; same cells, depth 3.\n")
w("Lipschitz bound in the limit s (saturated branch; unsaturated P does not depend on s): with A = E e^{j delta} conj(dE), "
  "P = (Re A R s^2 - Im A s sqrt(|dE|^2 - R^2 s^2)) / |dE|^2. Saturation means |dE| > s |R + j(XV + Xg)|, so "
  "sqrt(|dE|^2 - R^2 s^2) > s XV and s/|dE| < 1/XV, giving |dP/ds| <= E (1 + 2R/XV + R^2/XV^2) = E (1 + R/XV)^2 "
  f"(used with 5% extra). P is continuous where the limiter switches.\n")
w("Proved time [ms], whole SCR grid interval (min over sub-cells), min over the three voltages, rated power, by (H, D) cell:\n")
w("| H cell [s] | D cell | class | " + " | ".join(f"SCR {n}" for _, _, n in BANDS) + " |")
w("|---|---|---|" + "---|" * len(BANDS))
for j in range(4):
    for k in range(3):
        for lab, arr in [("balanced", bal)] + [(ft, ub[:, f]) for f, ft in enumerate(U["faults"])]:
            w(f"| {HC[j]} | {DC[k]} | {lab} | " + " | ".join(ms(arr[a:b, j, k].min()) for a, b, _ in BANDS) + " |")
w("")
ucell = np.array(U["cell"]); bcell = np.array(C3["cell"]); u0 = np.array(U0["cell"]) if "cell" in U0 else None
w("Same characteristic voltage, unbalanced proved time / balanced proved time (all 960 cells):\n")
w("| class | V | median | min | max | kappa = 0 (no negative-sequence current, depth 2): median |\n|---|---|---|---|---|---|")
for f, ft in enumerate(U["faults"]):
    for v, V in enumerate(U["VF"]):
        r = ucell[:, f, :, :, v] / np.maximum(bcell[..., v], 1e-9)
        r0 = u0[:, f, :, :, v] / np.maximum(bcell[..., v], 1e-9)
        w(f"| {ft} | {V} | {np.median(r):.2f} | {r.min():.2f} | {r.max():.2f} | {np.median(r0):.2f} |")
w(f"\nCompute: kappa 0.5 {U['boxes']} boxes, kappa 0 {U0['boxes']} boxes.\n")

w("## Soundness check by simulation (`bench/phys_soundness.py`)\n")
w("RK4 at 0.2 ms, 4 s, through the compiled guard. A slip is the angle passing the model's post-fault unstable equilibrium.\n")
w("| check | samples | proved | faults simulated | slips | other |\n|---|---|---|---|---|---|")
w(f"| current limit: random SCR (point or +-2..20%), (H, D), P0 (rated or 0.2..1), Tj0 60..120 C, t_req 10..250 ms; fault = proved time - 1 ms at the chosen limit, 3 sags, SCR ends and one inside | {p1['samples']} | {p1['proved']} ({p1['raised']} above 1.2 pu; {p1['imax_hist']}) | {p1['faults']} | {p1['slips']} | thermal: {p1['thermal_runs']} runs (simulated |I(t)| into the 4-term datasheet network, R_on at the simulated Tj, worst and proportional initial split, 60 s), {p1['thermal_violations']} above {des['T_LIM']:.0f} C, max {p1['max_Tj']:.1f} C |")
w(f"| unbalanced: random SCR, (H, D), class; real ripple at phases 0, 90, 180, 270 deg | {p2['samples']} | {p2['proved']} | {p2['faults_cos']} | {p2['slips_cos']} | by class {p2['by_fault']} |")
w(f"| unbalanced: same, worst constant disturbance -E abs(I2) | | | {p2['faults_adv']} | {p2['slips_adv']} | |")
w(f"| bracket assumption (model ds inside the proof's initial bracket, du >= u_lo) | | | {p1['bracket_checks'] + p2['bracket_checks']} checks | | {p1['bracket_violations'] + p2['bracket_violations']} violations |")
w("\nFaults with a proved time under 1.5 ms are skipped.\n")
tb = TI["balanced"]
w("## Tightness and where the small gain comes from (`bench/phys_tightness.py`, simulation, not a proof)\n")
w(f"At {TI['points']} random rated-power points, simulated CCT (bisection to about 1 ms, min over the three sags): with the fault-on "
  f"limit at 1.8 pu it is a median {tb['sim_ratio_18_over_12']['median']:.2f} times the 1.2 pu value (range {tb['sim_ratio_18_over_12']['min']:.2f} "
  f"to {tb['sim_ratio_18_over_12']['max']:.2f}; medians {tb['median_sim_ms_12']:.1f} and {tb['median_sim_ms_18']:.1f} ms). The proved ratio at the same "
  f"points is a median {tb['proved_ratio_18_over_12']['median']:.2f}. So the small gain is the model's physics, not proof conservatism: the "
  "virtual-reactance limiter keeps the fault current mostly reactive, and during a deep sag extra current adds little active power. "
  f"Proved / simulated: {tb['proved_over_sim_12']:.2f} (1.2 pu) and {tb['proved_over_sim_18']:.2f} (1.8 pu); proved above simulated: {tb['proved_above_sim']}.\n")
w("| class | median simulated CCT, worst constant disturbance [ms] | simulated / balanced simulated | proved / simulated | proved above simulated |\n|---|---|---|---|---|")
for ft in U["faults"]:
    v = TI[ft]
    w(f"| {ft} | {v['median_sim_ms_worst_disturbance']:.1f} | {v['sim_over_balanced_sim']:.2f} | {v['proved_over_sim']:.2f} | {v['proved_above_sim']} |")
w("")
w("Published results with the rebuilt guard (`bench/repro_check.py`): " + "; ".join(f"`{k}` exit {v['exit_code']}, JSON identical {v['identical_to_committed']}" for k, v in RC.items()) + ".\n")
w("## Guard\n")
w("`hf_guard_current_limit(scr_lo, scr_hi, p0, H, D, tj0, t_req)` returns the largest proved limit in 1.2..1.8 pu for the "
  "required time (or proved = 0 and 1.2 pu), the proved time at that limit and at 1.2 pu. "
  "`hf_guard_admit_fault(p, t_req, fault_type)` with HF_FAULT_BAL (= `hf_guard_admit`, unchanged), SLG, LL, LLG or ANY (minimum over the four). "
  "Tables in `guard/steadfast_phys_autogen.h` (`verify/phys/export_phys.py`).\n")
w(f"`guard/test_guard.c`: {G['checks']} checks, {G['checks_failed']} failed. Mean time per call on this laptop (x86, gcc -O2, shared machine; "
  "not an embedded timing claim):\n")
w("| call | ns |\n|---|---|")
for k in ("ns_admit_rel_err_0.2", "ns_range_point", "ns_range_pm20pct", "ns_derate_fixed_HD", "ns_derate_any_HD",
          "ns_current_limit", "ns_admit_fault_LL", "ns_admit_fault_ANY"):
    w(f"| {k[3:]} | {G[k]:.0f} |")
w("\n## Limits\n")
for s in [
    "Phasor model of one generic inverter, as everywhere in this repository. Not EMT, not hardware. The unbalanced model is "
    "sequence phasors with an algebraic negative-sequence loop; inner current loops and the DC link are not modelled.",
    "Thermal: datasheet typical values and curves read by eye from the rendered datasheet (rounded conservatively); module-to-module "
    "spread, aging, and the heat sink's own transient are not covered. The heat sink is taken as constant at 65 C (or cooler).",
    "Linear upper bounds on E_sw(I) and E_rec(I) rely on the curves being convex between 15 and 300 A, as plotted. The R_on(Tj) chords "
    "rely on the plotted convexity. The loss model ignores the effect of the modulation index on per-switch loss sharing beyond the average.",
    "Pre-fault assumption for the thermal proof: the current stayed within 1.2 pu before the fault, so each Foster node is at most "
    "r_i P12. A second fault soon after a first one that used a raised limit violates it; the supervisor must then fall back to 1.2 pu "
    "or track the node states.",
    "Tj0 is an input. The guard trusts it; a real converter estimates it (NTC plus a thermal observer) with an error that must be "
    "added before calling the guard.",
    "Not proved, checked by sampling: the single-crossing bracket assumption of `cells3d.py` (bracket column above). Float rounding "
    "is not directed. Proved times are capped at 250 ms.",
    "The ripple is treated as an arbitrary bounded disturbance, which is conservative: a real 2-omega ripple averages out over 8.3 ms. "
    "No power-measurement filter is assumed; a filter would shrink the ripple bound.",
    "The kappa = 0 sensitivity run used branch-and-bound depth 2, the kappa = 0.5 run depth 3.",
]:
    w(f"- {s}")
(ROOT / "RESULT_PHYS.md").write_text("\n".join(L) + "\n", encoding="utf-8")
print("wrote RESULT_PHYS.md", len(L), "lines")

# README section, between <!-- PHYS --> markers
R = []
r = R.append
r("<!-- PHYS -->")
r("## Electro-thermal current headroom and unbalanced faults (`verify/phys/`)\n")
r(f"Junction temperature of one switch position of the {dev['part']} SiC module (public datasheet, {dev['rev']}): loss "
  "model from the datasheet (conduction I_rms^2 R_on(Tj), switching f_sw E_sw(V, I), recovery and dead time), a 2-state Foster "
  "model fitted as an upper envelope of the datasheet's 4-term Z_th, and an interval bound on Tj during and after the fault. "
  "The energy certificate is re-proved with the current limit raised to 1.2 to 1.8 pu during the fault (back to 1.2 pu at clearing).\n")
r(f"- Thermal-aware short-term limit vs the fixed 1.2 pu cap, rated power, {g['cells']} (SCR, H, D, Tj0) cells: certified "
  f"ride-through a median {g['median_ratio']:.2f} times longer (range {g['min_ratio']:.2f} to {g['max_ratio']:.2f}, largest gain {g['max_gain_ms']:.1f} ms). "
  f"Simulation agrees that the gain is small (simulated CCT at 1.8 pu is a median {TI['balanced']['sim_ratio_18_over_12']['median']:.2f} times "
  "the 1.2 pu value): the virtual-reactance limiter keeps fault current mostly reactive, so more current buys little active power in a deep sag.")
r(f"- Thermal proof: with Tj0 = {TJ[0]:.0f} to {TJ[1]:.0f} C, 1.8 pu is thermally proved for {ms(tt[-1, 0])} ms; from "
  f"{TJ[feas[-1]]:.0f} to {TJ[feas[-1] + 1]:.0f} C for {ms(tt[-1, feas[-1]])} ms; "
  f"{max([im for i, im in enumerate(IM) if all(tt[i, c] >= T['tmax'] - 1e-9 for c in feas)]):.1f} pu holds for the full 250 ms cap at every reachable Tj0 "
  f"(Tj0 above {T['losses']['1.2']['Tj_ss_bound']:.1f} C is not reachable under the pre-fault assumption that the current stayed within 1.2 pu).")
r(f"- Simulation through the C guard: {p1['faults']} faults at the proved time minus 1 ms with the chosen limit, {p1['slips']} slips; "
  f"{p1['thermal_runs']} Tj runs on the datasheet network, {p1['thermal_violations']} above {des['T_LIM']:.0f} C (max {p1['max_Tj']:.1f} C).")
r("- Unbalanced SLG, LL, LLG faults: positive and negative sequence (Bollen sag types), limiter |I1| + |I2| <= 1.2 pu (the "
  "form that bounds every phase peak), negative sequence given up to half of it, 2-omega ripple as a bounded disturbance. "
  "Proved time relative to the balanced proof of the same cell (min over the three voltages): " +
  "; ".join(f"{ft} median {np.median(ub[:, f] / np.maximum(bal, 1e-9)):.2f}" for f, ft in enumerate(U["faults"])) +
  f". Simulation: {p2['faults_cos'] + p2['faults_adv']} faults (real ripple and worst constant disturbance), {p2['slips_cos'] + p2['slips_adv']} slips.")
r(f"- Guard: `hf_guard_current_limit(scr_lo, scr_hi, p0, H, D, tj0, t_req)` and `hf_guard_admit_fault(p, t_req, fault_type)`; "
  f"earlier calls unchanged. {G['checks']} checks, {G['checks_failed']} failed.\n")
r("Tables, parameters with sources, and limits: `RESULT_PHYS.md`.\n")
r("```\ncd verify/phys && gcc -O2 -shared -o cellphys.dll cellphys.c && python thermal.py && python check_kernel.py")
r("python headroom.py A && python headroom.py B && python unbalanced.py 0.5 && python unbalanced.py 0 && python combine_headroom.py && python export_phys.py")
r("cd ../../guard && gcc -std=c99 -O2 -o test_guard test_guard.c steadfast_guard.c && ./test_guard && gcc -std=c99 -O2 -shared -o steadfast_guard.dll steadfast_guard.c")
r("cd ../bench && python phys_soundness.py && python phys_tightness.py && cd ../verify/phys && python make_result_phys.py\n```")
r("<!-- /PHYS -->")
rd = (ROOT / "README.md").read_text(encoding="utf-8")
sec = "\n".join(R)
if "<!-- PHYS -->" in rd:
    a = rd.index("<!-- PHYS -->"); b = rd.index("<!-- /PHYS -->") + len("<!-- /PHYS -->")
    rd = rd[:a] + sec + rd[b:]
else:
    rd = rd.rstrip("\n") + "\n\n" + sec + "\n"
(ROOT / "README.md").write_text(rd, encoding="utf-8")
print("README section written")
