"""Writes RESULT_VLOOP2.md from vloop2.json, vloop2_p0_*.json, vloop2_sound.json, vloop2_contract.json."""
import collections, glob, json, pathlib
import numpy as np

HERE = pathlib.Path(__file__).parent


def load_all():
    files = [HERE / "vloop2.json"] + sorted(pathlib.Path(p) for p in glob.glob(str(HERE / "vloop2_p0_*.json")))
    cells = collections.OrderedDict(); meta = None
    for f in files:
        V = json.load(open(f)); meta = meta or V
        for job in V["jobs"]:
            for o in job["outs"]:
                key = (o["pl"], o["ph"])
                for j, a in enumerate(o["cells"]):
                    for k, b in enumerate(a):
                        for v, c in enumerate(b):
                            cells.setdefault(key, []).append(dict(xl=o["xl"], xh=o["xh"], j=j, k=k, v=v, c=c,
                                                                  red=o["reduced"]))
    order = sorted(cells, key=lambda p: (p != (1.0, 1.0), p))
    return meta, collections.OrderedDict((p, cells[p]) for p in order)


def pname(p):
    return "P0 = 1.0" if p == (1.0, 1.0) else f"P0 {p[0]:.1f} to {p[1]:.1f}"


def main():
    meta, cells = load_all()
    TAUS = meta["taus"]; FR = meta["fracs"]; VF = meta["VF"]; D_ = meta["D"]
    i06, i10 = TAUS.index(0.06), TAUS.index(0.1)
    L = []
    w = L.append
    w("# Fast voltage loops: two-timescale certificate for the 3-state EMF-lag model\n")
    w("Scripts: `verify/vloop2.py` (certificate), `verify/iv.py` (interval arithmetic), `verify/vloop2_sound.py` "
      "(simulation check), `verify/vloop2_contract.py` (black-box port contract), `verify/make_result_vloop2.py` (this "
      "file). Data: `verify/vloop2.json` (P0 = 1.0, laptop, 3 processes), `verify/vloop2_p0_0_1.json`, "
      "`vloop2_p0_2_3.json`, `vloop2_p0_4_5.json` (P0 cells, Kaggle CPU kernels, 4 processes each), "
      "`verify/vloop2_sound.json`, `verify/vloop2_contract.json`. Every number below is read from those files.\n")
    w("## Model and construction\n")
    w("3-state model: delta' = W0 w, 2H w' = P0 - P(delta, E, Vg) - D w, tau_v E' = h(delta, Vg) - E, with the "
      "circular current limiter of `verify/model.py`. h is the quasi-steady-state EMF of a terminal-voltage regulator "
      "(Vref = 1 pu): the E at which Vt = |Vg + (R + j Xg) I| would be 1 pu with the limiter inactive, in closed form, "
      "clipped to [0.5, 1.25] (the EMF range of the generalization study). It is evaluated at Vg = Vf during the fault "
      "(for every sag here it sits at or near the 1.25 cap) and at Vg = 1 after clearing; E starts at h(ds) of the "
      "reduced model's equilibrium. The reduced (slow) model is E = h, power P_h(delta) = P(delta, h(delta), Vg).\n")
    w("Composite function V_eps = W_h + c e^2, e = E - h(delta, 1), with W_h = H w^2 + V_h(delta) the reduced energy "
      "(equivalently (1 - d) W_h + d e^2 with d / (1 - d) = c). The three bounds, all checked in interval arithmetic:\n")
    w("- slow flow + interaction: dW_h/dt = -D w^2 + w (P_h(delta) - P(delta, E)) <= -D w^2 + L |w| |e|, "
      "L = sup |dP/dE| over the region;")
    w("- boundary layer + cross term: d(e^2)/dt = -2 e^2 / tau_v - 2 e (dh/d delta) W0 w <= -2 e^2 / tau_v + 2 a |e| |w|, "
      "a = W0 sup |dh/d delta|;")
    w("- together: dV_eps/dt <= 0 iff (L + 2 c a)^2 <= 8 D c / tau_v, which has a solution c only if tau_v <= D / (a L) "
      "(interconnection bound). The smallest such c is used.\n")
    w("Region: if V_eps <= v < 0 at clearing, the angle stays in the component of {Vlow <= v} around ds and E between "
      "its clearing value and h on that set, so a and L are taken over that set (they shrink when the clearing state is "
      "deep in the well). Fault-on: validated first-order integration (as cells3d.py) with E as a bounded input, "
      "either `track` (E within h_f +- r(t), r from the boundary-layer inequality with tau*) or `band` (E anywhere in "
      "[pre-fault EMF, 1.25], any signal; the black-box variant). At each step: sup W_h + c e_c^2 < 0 with e_c the "
      "largest EMF mismatch at clearing. Every bound is monotone in tau_v, so a pass at tau* holds for every tau_v in "
      "(0, tau*]. tau* ladder: " + ", ".join(f"{t:g}" for t in TAUS) + " s (0 = the reduced model itself).\n")
    w("T2 = the 2-state (E = 1) proved time of the same coarse cell with the same code. A cell-sag covers a tau_v range "
      "at fraction f if the proved time for tau_v in (0, tau*] is at least f T2. Coverage of the study's 0.060 to 0.100 s "
      "loops means tau* = 0.1 passes (that class contains [0.06, 0.1]). Cells: 20 Xg cells (4 per SCR interval) x 4 H x "
      "3 D x 3 sags = 720 cell-sags per P0 cell.\n")

    w("## 1. Coverage of 0.060 to 0.100 s\n")
    w("Cell-sags whose proof for every tau_v in (0, 0.1] reaches f T2 (track variant; band variant in brackets), and "
      "the reduced-model (tau_v -> 0) time as a fraction of T2:\n")
    w("| P0 cell | cell-sags | reduced model proved | T_red / T2 median | f = 0.9 | f = 0.75 | f = 0.5 | any proof at tau* = 0.1 |")
    w("|---|---|---|---|---|---|---|---|")
    tot = collections.Counter()
    for p, cs in cells.items():
        row = [pname(p), str(len(cs))]
        red = sum(c["c"]["track"]["T_red"] > 0 for c in cs)
        rr = [c["c"]["track"]["T_red"] / c["c"]["T2"] for c in cs if c["c"]["T2"] > 0 and c["c"]["track"]["T_red"] > 0]
        row += [str(red), f"{np.median(rr):.2f}" if rr else "-"]
        for f in FR:
            a = sum(c["c"]["T2"] > 0 and c["c"]["track"]["T"][i10] >= f * c["c"]["T2"] - 1e-12 for c in cs)
            b = sum(c["c"]["T2"] > 0 and c["c"]["band"]["T"][i10] >= f * c["c"]["T2"] - 1e-12 for c in cs)
            row.append(f"{a} [{b}]"); tot[("t", f)] += a; tot[("b", f)] += b
        anyp = sum(c["c"]["track"]["T"][i10] > 0 for c in cs)
        row.append(str(anyp)); tot["n"] += len(cs); tot["any"] += anyp
        w("| " + " | ".join(row) + " |")
    w("| all | " + str(tot["n"]) + " | | | " + " | ".join(f"{tot[('t', f)]} [{tot[('b', f)]}]" for f in FR) +
      f" | {tot['any']} |\n")

    w("tau_star per cell-sag (largest ladder tau* such that every ladder value up to it reaches f T2), track variant, "
      "count per value:\n")
    w("| P0 cell | f | " + " | ".join(f"{t:g}" for t in TAUS[1:]) + " | none |")
    w("|---|---|" + "---|" * len(TAUS))
    for p, cs in cells.items():
        for f in FR:
            cnt = collections.Counter(c["c"]["track"]["tau_star"][str(f)] for c in cs)
            w(f"| {pname(p)} | {f} | " + " | ".join(str(cnt.get(t, 0)) for t in TAUS[1:]) + f" | {cnt.get(0.0, 0)} |")
    w("")
    nonmono = sum(not c["c"][m]["monotone"] for cs in cells.values() for c in cs for m in ("track", "band"))
    w(f"Proved time non-increasing in tau* in every cell-sag and variant: {'yes' if nonmono == 0 else 'NO, ' + str(nonmono) + ' exceptions'}.\n")

    w("P0 = 1.0 by damping cell and sag, f = 0.5, track (cell-sags covering 0.06 to 0.1 s of 80 each):\n")
    cs = cells[(1.0, 1.0)]
    w("| D cell | " + " | ".join(f"Vf {v}" for v in VF) + " |")
    w("|---|" + "---|" * len(VF))
    for k in range(len(D_) - 1):
        row = []
        for v in range(len(VF)):
            sel = [c for c in cs if c["k"] == k and c["v"] == v]
            row.append(str(sum(c["c"]["T2"] > 0 and c["c"]["track"]["T"][i10] >= 0.5 * c["c"]["T2"] - 1e-12 for c in sel)))
        w(f"| D {D_[k]:g} to {D_[k + 1]:g} | " + " | ".join(row) + " |")
    w("")

    w("## 2. Which bound fails\n")
    w("Reason at the first failing step, tau* = 0.1 s (track variant): `iss` = sup W_h + c e_c^2 >= 0 (the EMF "
      "mismatch at clearing, about 0.23 pu when E sits at the 1.25 cap and h after clearing is near 1.02, costs more "
      "energy than the margin), `interconnection` = no c with (L + 2 c a)^2 <= 8 D c / tau (tau > D / (a L) on the "
      "region), `energy` = sup W_h >= 0 (the reduced model's own proof ends), `barrier` / `enclosure` = fault-on "
      "enclosure fails, `no_potential` = the reduced model has no certified equilibrium bracket (stiff-grid cells: with "
      "Vref = 1 pu and R = 0.02 the regulator lowers E until the synchronizing power is lost), `noconv` = the c iteration "
      "did not settle in 60 steps (counted as a failure).\n")
    reasons = ["iss", "interconnection", "energy", "barrier", "enclosure", "no_potential", "noconv", "tmax"]
    w("| P0 cell | tau* | " + " | ".join(reasons) + " |")
    w("|---|---|" + "---|" * len(reasons))
    for p, cs in cells.items():
        for i in (i06, i10):
            cnt = collections.Counter(c["c"]["track"]["why"][i][0] for c in cs)
            w(f"| {pname(p)} | {TAUS[i]:g} | " + " | ".join(str(cnt.get(r, 0)) for r in reasons) + " |")
    w("")
    lims = [c["c"]["track"]["why"][i10][1]["tau_limit"] for cs in cells.values() for c in cs
            if c["c"]["track"]["why"][i10][0] == "interconnection" and c["c"]["track"]["why"][i10][1]
            and c["c"]["track"]["why"][i10][1].get("tau_limit")]
    if lims:
        w(f"Where the interconnection bound fails at tau* = 0.1 s, D_lo / (a L) on the region at the failing step is "
          f"median {np.median(lims):.4f} s (range {min(lims):.4f} to {max(lims):.4f} s, {len(lims)} cell-sags).\n")
    nop = sorted({(c["xl"], c["xh"]) for cs in cells.values() for c in cs if c["red"] is None})
    w("Xg cells with no reduced-model bracket in some P0 cell: " + ", ".join(f"[{a:.4f}, {b:.4f}]" for a, b in nop) + ".\n")

    S = json.load(open(HERE / "vloop2_sound.json"))["cases"]
    w("## 3. Simulation check (P0 = 1.0)\n")
    w("`verify/vloop2_sound.py`: one random member per cell-sag (seed 11), RK4 at dt = min(0.1 ms, tau_v / 5), 6 s, "
      "fault length = proved time - 1 ms. Slip = the angle reaches the reduced post-fault unstable equilibrium or does "
      "not settle within 0.05 rad of ds.\n")
    w("| case | covered by a proof | faults | slips |")
    w("|---|---|---|---|")
    for name, r in S.items():
        w(f"| {name} | {'yes' if r['covered_by_proof'] else 'no'} | {r['simulated']} | {r['slips']} |")
    w("")
    bad = [(n, r) for n, r in S.items() if r["covered_by_proof"] and r["slips"] > 0]
    w("Slips inside a proved class: " + ("none." if not bad else "; ".join(f"{n}: {r['slips']}, first cases "
                                                                            f"{r['slip_cases'][:3]}" for n, r in bad)) + "\n")
    for n, r in S.items():
        if not r["covered_by_proof"] and r["slips"] > 0:
            w(f"- {n} (not covered): {r['slips']} slips; by sag " +
              ", ".join(f"Vf {k}: {v['slips']}/{v['simulated']}" for k, v in r["by_sag"].items()) + ".")
    w("")
    sk = HERE / "vloop2_slipcheck.json"
    if sk.exists():
        K = json.load(open(sk))
        w("Every slip above re-simulated and classified (`verify/vloop2_slipcheck.py`): `no_equilibrium` = the member's "
          "reduced model has no stable equilibrium (stiff grid; the fault never mattered), `lost_sync` = the angle "
          "reached du, `not_settled` = it stayed below du but was not within 0.05 rad of ds after 6 s.\n")
        w("| case | slips | no_equilibrium | lost_sync | not_settled | reproduced | slowest small-signal decay (max Re eig, 1/s) |")
        w("|---|---|---|---|---|---|---|")
        for n, r in K.items():
            eg = [c["max_re_eig"] for c in r["cases"] if c["max_re_eig"] is not None]
            w(f"| {n} | {r['slips']} | {r['counts']['no_equilibrium']} | {r['counts']['lost_sync']} | "
              f"{r['counts']['not_settled']} | {r['reproduced']} | {(f'{max(eg):.3f}') if eg else '-'} |")
        w("")

    C = json.load(open(HERE / "vloop2_contract.json"))["loops"]
    w("## 4. Black-box port contract\n")
    w("The proof uses only these properties of the voltage loop, all measurable at the inverter port (E, delta, "
      "Vt, I) once the plant model fixes h:\n")
    w("- C0 rest: before the fault the loop rests at E = h(ds, 1) (it regulates Vt to 1 pu with the limiter inactive).")
    w("- C1 range: E in [0.5, 1.25] always; during the fault E stays in [pre-fault EMF, 1.25] (band variant; any signal "
      "inside the band is allowed, so the loop may saturate, boost, or hold).")
    w("- C2 tracking (bandwidth with no overshoot): after clearing, d|e|/dt <= -|e| / tau_c + |dh/dt| with "
      "e = E - h(delta, 1), i.e. a first-order contraction toward the manifold with time constant at most tau_c. "
      "Saturation of the voltage loop or of the current limiter after clearing is allowed only if C2 still holds.")
    w("- C3: tau_c <= tau* of the cell; then the cell's proved time for (0, tau*] (band variant) applies.\n")
    w("Measured on simulated trajectories (`verify/vloop2_contract.py`, seed 13, one member per cell-sag with a "
      "reduced-model proof, P0 = 1.0): tau_c = max over post-fault samples with |e| > 2e-3 of |e| / (|dh/dt| - d|e|/dt), "
      "infinite if some sample has d|e|/dt >= |dh/dt| (moving away from or standing off the manifold). This is evidence "
      "on those trajectories, not a proof that a structure meets the contract everywhere.\n")
    w("| structure | rest error max | members | C1 band holds | tau_c finite | tau_c median (finite) | covered by contract + proof | slips when covered | slips at T_red (all) |")
    w("|---|---|---|---|---|---|---|---|---|")
    for name, r in C.items():
        bs = r["by_sag"].values()
        mem = sum(b["members"] for b in bs); band = sum(b["band_ok"] for b in bs)
        fin = mem - sum(b["tau_c_inf"] for b in bs)
        meds = [b["tau_c_median"] for b in bs if b["tau_c_median"] is not None]
        w(f"| {name} | {r['rest_E_err_max']:.1e} | {mem} | {band} | {fin} | "
          f"{(', '.join(f'{m:.3f}' for m in meds) + ' s by sag') if meds else '-'} | {r['covered']} | "
          f"{r['covered_slips']} | {r['slips']} |")
    w("")
    for name, r in C.items():
        w(f"- {name}: " + "; ".join(f"Vf {k}: E during fault {b['Emin_on_min']:.3f} to {b['Emax_on_max']:.3f}, "
                                     f"C2 violated on up to {100 * b['frac_viol_max']:.0f}% of post-fault samples"
                                     for k, b in r["by_sag"].items()) + ".")
    w("")
    (HERE.parent / "RESULT_VLOOP2.md").write_text("\n".join(L) + "\n" + LIMITS, encoding="utf-8")
    print("wrote RESULT_VLOOP2.md")


LIMITS = ""          # filled in by hand-written text below (appended by the caller)

if __name__ == "__main__":
    import sys
    p = HERE / "vloop2_limits.md"
    LIMITS = p.read_text(encoding="utf-8") if p.exists() else ""
    main()
