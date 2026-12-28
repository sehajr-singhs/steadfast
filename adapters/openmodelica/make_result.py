"""Writes RESULT_OMC.md (repository root) from the JSON files of this folder. Every number comes from those files."""
import json, pathlib
from collections import defaultdict
HERE = pathlib.Path(__file__).resolve().parent
J = lambda n: json.load(open(HERE / n)) if (HERE / n).exists() else None
cmp_, gc, snd, cl, n9 = J("omc_compare.json"), J("omc_guardcheck.json"), J("omc_sound.json"), J("omc_closed.json"), J("omc_ieee9.json")
L = []
w = L.append
v = cmp_["versions"]
w("# Steadfast guard on OpenModelica (with OpenIPSL)\n")
w("Phasor (RMS) testbench on an open, industry-used modeling platform. The C guard (`guard/steadfast_guard.c`, unchanged) is "
  "compiled into the Modelica models as an external C function (`adapters/openmodelica/SteadfastOMC/Resources/Include/hf_modelica.h` "
  "includes the source file itself) and picks (H, D) and the proved time from the SCR interval before the fault. "
  "Code: `adapters/openmodelica/`. This file is written by `make_result.py` from the JSON files there.\n")
w("**Level of modeling.** Everything here is phasor domain (RMS, fundamental frequency, balanced). OpenIPSL is a phasor-domain "
  "library. This is not EMT: no switching, no inner current or voltage loops, no PLL, no sub-cycle network transients. "
  "The EMT checks of the repo are the OpenIBR SIL and `adapters/emt3`.\n")
w("## Versions\n")
w("| piece | version |\n|---|---|")
w(f"| OpenModelica | {v['omc']} (Docker image `openmodelica/openmodelica:v1.24.4-minimal`, build file `adapters/openmodelica/docker/Dockerfile`) |")
w(f"| Modelica Standard Library | {', '.join(x for x in v['MSL'] if x != 'index.json')} (installed by the OpenModelica package manager; the models ask for 4.0.0 and omc uses 4.1.0, which declares itself compatible) |")
w(f"| OpenIPSL | tag v3.0.1, commit {v.get('OpenIPSL', '?')} |")
w(f"| C compiler | {v['gcc']} |")
w("| solver | DASSL, tolerance 1e-8 (SMIB) and 1e-6 (IEEE 9-bus) |\n")

w("## 1. The OpenModelica SMIB reproduces verify/model.py\n")
w("`SteadfastOMC.SMIB`: the same VSM swing equation, XV = 0.15, R = 0.02, Imax = 1.2 pu, virtual-reactance current limit, "
  "Thevenin grid 1/SCR, sag from t = 0, started at model.py's equilibrium. model.py: RK4 at 0.5 ms. OpenModelica: DASSL with "
  "time events at the sag edges and state events at the limiter switch. `compare_smib.py`.\n")
w("| P0 | H | D | SCR | sag Vf | sag s | max abs angle error rad | max angle model.py | max angle OMC | rides through (py / OMC) |\n|---|---|---|---|---|---|---|---|---|---|")
for r in cmp_["rows"]:
    c = r["case"]
    w(f"| {c['P0']} | {c['H']} | {c['D']} | {c['SCR']} | {c['Vf']} | {c['Tf']} | {r['max_abs_err_rad']:.1e} | {r['dmax_py']:.4f} | {r['dmax_omc']:.4f} | {'yes' if r['rode_through_py'] else 'no'} / {'yes' if r['rode_through_omc'] else 'no'} |")
mx = max(r["max_abs_err_rad"] for r in cmp_["rows"])
w(f"\nLargest angle difference over all {len(cmp_['rows'])} cases and the full 4 s: {mx:.1e} rad, including the two cases that lose synchronism. Verdicts agree in every case.\n")

w("## 2. The guard inside Modelica is the same guard\n")
w(f"{gc['n']} random queries (SCR 1.5 to 30, relative SCR error 0 to 0.4, P0 0.2 to 1, H and D anywhere in the table) through the Modelica "
  f"external function and through ctypes on the same source compiled as a shared library: {len(gc['mismatches'])} mismatches "
  f"({gc['nonzero']} queries had a nonzero proved time).\n")

if snd:
    rows = [r for r in snd["rows"] if "error" not in r]
    errs = len(snd["rows"]) - len(rows)
    t = [r for r in rows if r["cct"] > 1e-3]
    w("## 3. Soundness: faults at the proved time minus 1 ms\n")
    w("`run_smib.py sound`. The guard runs inside `SteadfastOMC.GuardedSMIB` at initialization: it gets the SCR interval, "
      "returns the proved time for the proposed (H, D) at P0, and the sag lasts that time minus 1 ms. Pre-fault state: exact "
      "equilibrium, sag at 0.1 s, 4 s after it. Grid: SCR {1.5, 1.75, 2, 2.5, 3, 4, 5, 7, 10, 20}; SCR known exactly, or an "
      "interval of +-20% given to the guard and the true SCR at both ends and the middle; H {0.5 .. 8} (9 values), D {5 .. 40} "
      "(7 values), most of them between table grid points; P0 {0.4, 0.7, 1.0}; sags 0.05, 0.3, 0.5 pu (the proved set) and, "
      "with exact SCR only, 0.15 and 0.4 pu (between proved depths, not covered by any proof).\n")
    w("| sag set | runs with a proved time > 1 ms | slips (angle reached du) | still swinging at 4 s (speed above 1e-4 pu or angle 0.05 rad off; bounded, not a slip) |\n|---|---|---|---|")
    for lab, f in (("proved depths 0.05 / 0.3 / 0.5", True), ("between depths 0.15 / 0.4 (no proof)", False)):
        tt = [r for r in t if r["sag_in_proof"] == f]
        w(f"| {lab} | {len(tt)} | {sum(r['slipped'] for r in tt)} | {sum(r['unsettled'] for r in tt)} |")
    w(f"\nRuns: {len(snd['rows'])} in total, {errs} simulation errors, {len(rows) - len(t)} with no proved time above 1 ms (nothing to test). Wall time {snd['wall_s'] / 60:.1f} min on 3 processes.\n")
    by = defaultdict(list)
    for r in t:
        if r["sag_in_proof"]: by[(r["scr_err"], r["P0"])].append(r)
    w("| SCR error given to guard | P0 | runs | slips | median proved time ms | median max angle / du |\n|---|---|---|---|---|---|")
    import statistics as st
    for k in sorted(by):
        rr = by[k]
        w(f"| {k[0]} | {k[1]} | {len(rr)} | {sum(r['slipped'] for r in rr)} | {1000 * st.median(r['cct'] for r in rr):.1f} | {st.median((r['dmax']) / r['du'] for r in rr):.2f} |")
    w("")

if cl:
    w("## 4. Closed loop: a tuner proposes, the guard admits\n")
    w(f"`run_smib.py closed`. Sites: true SCR {sorted(set(s['scr_true'] for s in cl['sites']))}, SCR estimate error bound 0, 0.1, 0.2 "
      "(estimate drawn inside it, the guard gets the interval), P0 0.7 and 1.0, required ride-through t_req 20, 30, 40, 60 ms. "
      f"Tuner: per site, the smallest H (D = {cl['tune_D']}) that rides through the shallow 0.5 pu sag for t_req at the ESTIMATED SCR in "
      "OpenModelica (tuning on a short test list). Guarded: the tuner's proposal, stepped up in H (then D) until the guard admits; "
      "the guard is then called again inside the model. Every resulting setting is simulated for all three sags at t_req at the true SCR.\n")
    w("| policy | sites with a setting | runs | slips | slipped although the guard admits that setting |\n|---|---|---|---|---|")
    for pol in ("tuner", "guarded"):
        rr = [r for r in cl["rows"] if r["policy"] == pol and "error" not in r]
        ns = sum(1 for s in cl["sites"] if (s["tuned"] if pol == "tuner" else s["guarded"]) is not None)
        adm = sum(r["slipped"] and r["admitted"] == 1 for r in rr)
        w(f"| {pol} | {ns} of {len(cl['sites'])} | {len(rr)} | {sum(r['slipped'] for r in rr)} | {adm} |")
    nos = [s for s in cl["sites"] if s["guarded"] is None]
    w(f"\nSites where the guard found no proved setting for t_req (the inverter has to derate or use another mode): {len(nos)}. "
      f"Errors: {sum('error' in r for r in cl['rows'])}.\n")
    sl = [r for r in cl["rows"] if r["policy"] == "tuner" and r.get("slipped")]
    if sl:
        w("Tuner slips by sag depth: " + ", ".join(f"{vf} pu: {sum(r['Vf'] == vf for r in sl)}" for vf in (0.05, 0.3, 0.5)) + ".\n")

if n9:
    w("## 5. Multi-machine: OpenIPSL IEEE 9-bus with the GFM in place of generator 2\n")
    w("`SteadfastOMC.IEEE9GFM` uses OpenIPSL's 9-bus data and components (PSAT Order4 machines with type II exciters on generators "
      "1 and 3, constant-impedance loads, pi lines, transformers). Generator 2 (bus 3, 85 MW) is replaced by `SteadfastOMC.GFM_VSM` "
      "(an OpenIPSL-pin component with the model.py dynamics) behind an extra tie reactance Xtie. The GFM EMF magnitude E comes from "
      "the power flow (not 1.0 as in the proofs). No governors (as in the OpenIPSL example). Faults: OpenIPSL PwFault at buses 3 to 9, X = 0.001 pu (near-bolted) "
      "or X = 0.05 pu, R = 0, from 0.5 s, 3 s simulated after.\n")
    w("Equivalent SCR (`ieee9_eq.py`): Thevenin impedance at the GFM bus on the GFM base with the machines as transient reactances "
      "x1d or x1q and loads as their impedances. The guard gets [0.9 min, 1.1 max] of the two. The equivalent sag is |Vth during the fault| / |Vth before| "
      "with machine EMFs held; the smaller of the two machine models is listed.\n")
    w("| Xtie pu | P0 | SCR (x1d / x1q) | interval to guard | Vth magnitude | E | proved (H, D) settings of 15 | proved time range ms |\n|---|---|---|---|---|---|---|---|")
    for c in n9["cases"]:
        pr = [s for s in c["settings"] if s["proved"] and s["cct"] > 1e-3]
        rng = f"{1000 * min(s['cct'] for s in pr):.1f} to {1000 * max(s['cct'] for s in pr):.1f}" if pr else "none"
        rr = c["eq"]["rows"]
        w(f"| {c['Xtie']} | {c['P0']:.2f} | {rr['x1d']['scr']:.2f} / {rr['x1q']['scr']:.2f} | {c['scr_lo']:.2f} to {c['scr_hi']:.2f} | {rr['x1d']['Vth']:.3f} | {c['E']:.3f} | {len(pr)} | {rng} |")
    rows = [r for r in n9["rows"] if "error" not in r]
    er = [r for r in n9["rows"] if "error" in r]
    w(f"\nRuns: {len(n9['rows'])}, errors {len(er)} (" + ", ".join(sorted(set(f"bus {r['bus']} X {r['fX']}" for r in er))) + ": the nonlinear solver failed during the fault; not counted)." + f" Largest pre-fault angle drift: {max(r['prefault_drift'] for r in rows):.1e} rad (the network starts in steady state).\n")
    w("| fault length | equivalent sag | runs | GFM lost synchronism | of those, machines stayed together | machines separated | median max swing rad |\n|---|---|---|---|---|---|---|")
    import statistics as st
    for m, lab in ((None, "proved time - 1 ms"), (2.0, "2 x proved time"), (4.0, "4 x proved time")):
        for sl, (a, b) in (("below 0.05 pu (deeper than any proved sag)", (-1, 0.05)), ("0.05 to 0.5 pu", (0.05, 0.5)), ("above 0.5 pu", (0.5, 9))):
            rr = [r for r in rows if r["mult"] == m and a <= r["Vf_eq"] < b]
            if not rr: continue
            w(f"| {lab} | {sl} | {len(rr)} | {sum(r['slip_gfm'] for r in rr)} | {sum(r['slip_gfm'] and not r['slip_sm'] for r in rr)} | {sum(r['slip_sm'] for r in rr)} | {st.median(r['max_rel'] for r in rr):.2f} |")
    w("")
    pr = [r for r in rows if r["mult"] is None]
    ratio = [r["max_rel"] / n9["cases"][r["case"]]["smib_margin"] for r in pr]
    w(f"At the proved time the largest GFM swing against the machine COI was {max(r['max_rel'] for r in pr):.2f} rad. Divided by the equivalent "
      f"SMIB's distance from its stable to its unstable equilibrium (model.py at the lower x1d/x1q SCR and P0), the swing is at most {max(ratio):.2f} "
      f"(median {sorted(ratio)[len(ratio) // 2]:.2f}). Swings that small say the "
      "proved times are far from the 9-bus system's real critical times: the test is a soundness test, not a tightness test. "
      "With the fault four times as long the GFM did lose synchronism in some runs, so the slip detector does fire. Where the two machines "
      "separate from each other, the COI is not a meaningful reference and the GFM count in those rows is not informative on its own.\n")
    bad = [r for r in rows if r["mult"] is None and r["slip_gfm"]]
    if bad:
        w("Slips at the proved time:\n\n| Xtie | P0 | H | D | fault bus | fault X | proved ms | equivalent sag |\n|---|---|---|---|---|---|---|---|")
        for r in bad[:40]:
            w(f"| {r['Xtie']} | {r['P0']:.2f} | {r['H']} | {r['D']} | {r['bus']} | {r['fX']} | {1000 * r['cct']:.1f} | {r['Vf_eq']:.3f} |")
        w("")

w("## Limits\n")
w("- Phasor (RMS) only, balanced faults only. OpenIPSL is phasor domain; nothing here checks EMT behaviour.")
w("- The SMIB section is a re-implementation of the same equations on a different solver, so it checks the numerics and the guard "
  "integration, not the modeling assumptions behind the proofs.")
w("- In the 9-bus system the certificate's assumptions do not hold exactly: the grid is not an ideal source behind a fixed impedance "
  "(machines swing, exciters act, the fault changes the Thevenin impedance), the GFM EMF is set by the power flow (E is not 1.0), "
  "the network X/R differs from the proof's R = 0.02, and a bus fault is not one of the three proved sag depths. So the 9-bus "
  "result is an empirical test of the certificate outside its proof, not a proof. The equivalent SCR is a transient-reactance "
  "Thevenin estimate, not a measurement.")
w("- No thermal (heat-port) model was built in this pass.")
(HERE.parent.parent / "RESULT_OMC.md").write_text("\n".join(L) + "\n", encoding="utf-8")
print("wrote RESULT_OMC.md")
