"""Write the tables of RESULT_EMT4.md (between the TABLES markers) and emt4_summary.json from the EMT4 JSON files.
Counting only; the text above the markers quotes these tables."""
import json, pathlib, sys, statistics as st
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "adapters" / "emt3"))
import make_result as m3          # noqa: E402  (sound_summary, closed_summary, POLS, helpers)

ARCHS = ["droop", "dvoc"]
NAME = {"droop": "(b) droop + cascaded PI", "dvoc": "(c) dVOC", "openibr": "(a) OpenIBR VSM"}
ARCH_DIR = REPO / "verify" / "arch"


def load(p):
    f = HERE / p
    return json.load(open(f)) if f.exists() else None


def sound4(arch, d):
    out = {}
    for setname in ("emt3_points", "random"):
        pts = [p for p in d["points"] if p.get("set") == setname]
        sub = dict(points=pts)
        s = m3.sound_summary(arch, dict(points=pts))
        s["proved_positive"] = sum(1 for p in pts if p["proved"] and p["proved"] > 0.0015 and p["vf"] in m3.CLASS[arch])
        s["prefault_slip"] = sum(p["prefault_slip"] for p in pts)
        out[setname] = s
    return out


def ramp4(d, arch):
    import ctypes
    class Dec(ctypes.Structure):
        _fields_ = [("admitted", ctypes.c_int), ("cct_lb", ctypes.c_float), ("proved", ctypes.c_int)]
    lib = ctypes.CDLL(str(HERE / "build" / "hfg.dll")); g = lib.hf_guard_admit_arch
    g.restype = Dec; g.argtypes = [ctypes.c_int] + [ctypes.c_float] * 6
    aid = 1 if arch == "droop" else 2
    rs = d["runs"]
    for r in rs:
        c = r["cfg"]
        r["fault_cert"] = float(g(aid, r["scr_exact"], r["scr_exact"], c["p"], c["h"], c["d"], 0.0).cct_lb)
    out = {}
    for lab, sel in (("rule admits", lambda r: r["rule_admits"]), ("rule rejects", lambda r: not r["rule_admits"]),
                     ("rule admits and fault table > 0", lambda r: r["rule_admits"] and r["fault_cert"] > 0)):
        x = [r for r in rs if sel(r)]
        out[lab] = dict(runs=len(x), prefault_slip=sum(r["emt"]["prefault_slip"] or r["emt"]["slipped"] for r in x))
    lowd = [r for r in rs if r["cfg"]["d"] <= 7.0]
    out["D <= 7 (any rule)"] = dict(runs=len(lowd), prefault_slip=sum(r["emt"]["prefault_slip"] or r["emt"]["slipped"] for r in lowd))
    out["admitted_slips"] = [dict(SCR=r["cfg"]["scr"], P=r["cfg"]["p"], H=r["cfg"]["h"], D=r["cfg"]["d"], dmin=r["ramp_dmin"],
                                  fault_cert=r["fault_cert"])
                             for r in rs if r["rule_admits"] and (r["emt"]["prefault_slip"] or r["emt"]["slipped"])]
    return out


def coverage(arch_i):
    """highest P0 cell top with some (H, D) cell proved >= t, per table SCR band, from the exported header values"""
    import re
    h = (REPO / "guard" / "steadfast_arch_autogen.h").read_text()
    def grab(name):
        m = re.search(name + r"\[[^=]*= (\{.*?\});", h, re.S)
        return np.array(json.loads(m.group(1).replace("{", "[").replace("}", "]").replace("f", "")))
    T = grab("HFA_CCT")[arch_i]; xe = grab("HFA_X_EDGE"); pe = grab("HFA_P_EDGE")
    bands = [(1.5, 2.0), (2.0, 3.0), (3.0, 5.0), (5.0, 10.0), (10.0, None)]
    rows = []
    for lo, hi in bands:
        xs = [x for x in range(len(xe) - 1) if xe[x] >= (0 if hi is None else 1 / hi) - 1e-7 and xe[x + 1] <= 1 / lo + 1e-7]
        row = dict(band=f"{lo:g} to {'inf' if hi is None else f'{hi:g}'}")
        for t in (0.04, 0.15):
            best = None
            for p in range(len(pe) - 1):
                if all((T[p, x] >= t).any() for x in xs):
                    best = float(pe[p + 1])
            row[f"p0_max_{int(t*1000)}ms"] = best
        row["best_proved_at_p0_top_cell"] = float(min(T[-1, x].max() for x in xs))
        rows.append(row)
    return rows


def main():
    S = dict(sound={}, closed={}, ramp={}, coverage={}, emt3={})
    e3 = json.load(open(REPO / "adapters" / "emt3" / "emt3_summary.json"))
    for i, a in enumerate(ARCHS):
        s = load(f"emt4_sound_{a}.json"); c = load(f"emt4_closed_{a}.json"); r = load(f"emt4_ramp_{a}.json")
        if s: S["sound"][a] = sound4(a, s)
        if c: S["closed"][a] = m3.closed_summary(a, c)
        if r: S["ramp"][a] = ramp4(r, a)
        S["coverage"][a] = coverage(i)
        S["emt3"][a] = dict(sound=e3["sound"][a], closed=e3["closed"][a]["policies"])
    S["emt3"]["openibr"] = dict(sound=e3["sound"]["openibr"], closed=e3["closed"]["openibr"]["policies"])
    S["fit"] = json.load(open(ARCH_DIR / "fit_reduced.json"))
    S["tables"] = json.load(open(ARCH_DIR / "arch_tables.json"))
    json.dump(S, open(HERE / "emt4_summary.json", "w"), indent=1)
    write(S)


def f(x, n=3):
    return m3.f(x, n)


def write(S):
    L = []
    L.append("### T1. Soundness: fixed settings, balanced sags, proof at the exact SCR and the run's P0 (`emt4_sound_<arch>.json`)\n")
    L.append("Proof class: sags 0.05, 0.3, 0.5 pu. Slipped at proved - 1 ms = the EMT plant slipped on a fault 1 ms shorter than the "
             "per-architecture proved time (target 0). EMT3 = the same points with the generic tables (RESULT_EMT3.md T1). "
             "Ratio = proved time / EMT critical clearing time (6-step bisection; random points have no bisection).\n")
    L.append("| architecture | point set | points in class | with a proof > 1.5 ms | slipped at proved - 1 ms | proved / EMT CCT median (min to max) | EMT3 generic tables: with proof, slipped |")
    L.append("|---|---|---|---|---|---|---|")
    for a in ARCHS:
        if a not in S["sound"]: continue
        for k, lab in (("emt3_points", "EMT3 points"), ("random", "random (seed 4)")):
            s = S["sound"][a][k]["in"]; e = S["emt3"][a]["sound"]["in"]
            L.append(f"| {NAME[a]} | {lab} | {s['points']} | {s['with_proof']} | {s['slipped_at_proved_minus_1ms']} | "
                     f"{f(s['ratio_proved_over_emt_cct_median'], 2)} ({f(s['ratio_min'], 2)} to {f(s['ratio_max'], 2)}) | "
                     + (f"{e['with_proof']}, {e['slipped_at_proved_minus_1ms']} |" if k == "emt3_points" else "- |"))
    L.append("\nSlips at proved - 1 ms, by P0 (EMT3 points, in class):\n")
    L.append("| architecture | P0 1.0 | P0 0.7 | P0 0.4 |"); L.append("|---|---|---|---|")
    for a in ARCHS:
        if a not in S["sound"]: continue
        rows = {r["P"]: r for r in S["sound"][a]["emt3_points"]["rows"]}
        L.append(f"| {NAME[a]} | " + " | ".join(f"{rows[P]['slipped']} of {rows[P]['with_proof']} proved" for P in (1.0, 0.7, 0.4)) + " |")
    for a in ARCHS:
        if a not in S["sound"]: continue
        bad = S["sound"][a]["emt3_points"]["in"]["optimistic_points"] + S["sound"][a]["random"]["in"]["optimistic_points"]
        if bad:
            L.append(f"\n{NAME[a]}: optimistic points: " + "; ".join(
                f"SCR {p['scr']}, H {p['h']}, D {p['d']}, P0 {p['p']}, Vf {p['vf']}, proved {p['proved']:.4f} s, EMT CCT {p.get('emt_cct')}" for p in bad))

    L.append("\n### T2. Closed loop with the per-architecture tables and the ramp rule (`emt4_closed_<arch>.json`)\n")
    L.append("8 SCRs x 17 events = 136 EMT runs per policy, as EMT3 T2 (commissioning at 0.5 pu, then a 0.5 pu/s ramp). "
             "EMT3 columns: the same policy with the generic tables.\n")
    L.append("| architecture | policy | ride-through | slips | of which pre-fault | admitted runs | admitted then slipped | of which in duty (in-duty runs) | EMT3: ride-through | EMT3: admitted then slipped (in duty) | EMT3: pre-fault slips |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|")
    for a in ARCHS:
        if a not in S["closed"]: continue
        for k, v in S["closed"][a]["policies"].items():
            e = S["emt3"][a]["closed"].get(k, {})
            L.append(f"| {NAME[a]} | {k} | {v['ride_through']}/{v['runs']} | {v['slipped']} | {v['prefault_slip']} | {v['guard_admitted_runs']} | "
                     f"{v['admitted_then_slipped']} | {v['admitted_then_slipped_in_duty']} ({v['admitted_in_duty_runs']}) | "
                     f"{e.get('ride_through', '-')}/{e.get('runs', '-')} | {e.get('admitted_then_slipped', '-')} ({e.get('admitted_then_slipped_in_duty', '-')}) | {e.get('prefault_slip', '-')} |")
    L.append("\nCertificate of the setting actually used vs EMT, every balanced single-sag run (all policies):\n")
    L.append("| architecture | cert says ride, EMT rides (no slip) | cert says ride, EMT SLIPS | not covered, EMT rides | not covered, EMT fails |")
    L.append("|---|---|---|---|---|")
    for a in ARCHS:
        if a not in S["closed"]: continue
        c = S["closed"][a]["cert_vs_emt"]
        L.append(f"| {NAME[a]} | {c['ride_ride']} | {c['ride_fail']} | {c['notcov_ride']} | {c['notcov_fail']} |")

    L.append("\n### T3. Ride-through, power and settings vs the static OEM proxy (main sweep)\n")
    L.append("Steady curtailment: sum over the 8 sites of (1 - P) x 8760 h. Mean P: mean committed power over the 8 sites. "
             "Mean H, D: over the 8 sites (static uses (8, 40) everywhere).\n")
    L.append("| architecture | policy | FRT survival | mean P | sites below rated | steady curtailment [pu-h/yr] | mean H | mean D | event deficit [pu-h] | f_min median [Hz] |")
    L.append("|---|---|---|---|---|---|---|---|---|---|")
    for a in ARCHS:
        if a not in S["closed"]: continue
        for k, v in S["closed"][a]["policies"].items():
            Hs = [x["H"] for x in v["sites"].values()]; Ds = [x["D"] for x in v["sites"].values()]
            L.append(f"| {NAME[a]} | {k} | {v['ride_through']}/{v['runs']} | {v['mean_P']:.3f} | {v['sites_below_rated']} | "
                     f"{v['curtail_pu_h_per_year_all_sites']:.0f} | {st.mean(Hs):.2f} | {st.mean(Ds):.1f} | {v['event_deficit_pu_h']:.4f} | {f(v['f_min_median'])} |")
    L.append("\nSettings per site, (H, D) P path, rides out of 17:\n")
    for a in ARCHS:
        if a not in S["closed"]: continue
        P = S["closed"][a]["policies"]; names = list(P)
        L.append(f"{NAME[a]}:\n"); L.append("| SCR | " + " | ".join(names) + " |"); L.append("|---|" + "---|" * len(names))
        for s in next(iter(P.values()))["sites"]:
            L.append(f"| {s} | " + " | ".join(f"({P[n]['sites'][s]['H']:g}, {P[n]['sites'][s]['D']:g}) P {P[n]['sites'][s]['P']:.2f} {P[n]['sites'][s]['path']}, {P[n]['per_scr'][str(float(s))]}/17" for n in names) + " |")
        L.append("")

    L.append("### T4. Dispatch-ramp rule in EMT (`emt4_ramp_<arch>.json`)\n")
    L.append("P held at 0.5 pu with (8, 40), then (H, D) switched in and a 0.5 pu/s ramp to P = 0.6, 0.8 or 1.0; no fault. "
             "5 SCRs x 3 P x 5 H x 7 D = 525 runs per architecture. Rule = hf_guard_ramp_dmin at the exact SCR.\n")
    L.append("| architecture | rule admits: runs, slips | rule rejects: runs, slips | rule admits and the fault table proves > 0 there: runs, slips | D <= 7: runs, slips |"); L.append("|---|---|---|---|---|")
    for a in ARCHS:
        if a not in S["ramp"]: continue
        r = S["ramp"][a]
        L.append(f"| {NAME[a]} | {r['rule admits']['runs']}, {r['rule admits']['prefault_slip']} | {r['rule rejects']['runs']}, {r['rule rejects']['prefault_slip']} | "
                 f"{r['rule admits and fault table > 0']['runs']}, {r['rule admits and fault table > 0']['prefault_slip']} | "
                 f"{r['D <= 7 (any rule)']['runs']}, {r['D <= 7 (any rule)']['prefault_slip']} |")
    for a in ARCHS:
        if a in S["ramp"] and S["ramp"][a]["admitted_slips"]:
            L.append(f"\n{NAME[a]}: admitted by the rule and slipped: " + "; ".join(
                f"SCR {x['SCR']}, P {x['P']}, H {x['H']}, D {x['D']} (D_min {x['dmin']:g}, fault table {x['fault_cert']:g} s)" for x in S["ramp"][a]["admitted_slips"]))

    L.append("\n### T5. What the per-architecture tables prove (`guard/steadfast_arch_autogen.h`)\n")
    L.append("Highest P0 cell top for which some (H, D) cell is proved for 40 ms / 150 ms over the whole SCR band, and the best proved time in the top P0 cell (0.95 to 1.0).\n")
    L.append("| architecture | SCR band | P0 max, 40 ms | P0 max, 150 ms | best proved at P0 0.95 to 1.0 [s] |"); L.append("|---|---|---|---|---|")
    for a in ARCHS:
        for r in S["coverage"][a]:
            L.append(f"| {NAME[a]} | {r['band']} | {f(r['p0_max_40ms'], 2)} | {f(r['p0_max_150ms'], 2)} | {r['best_proved_at_p0_top_cell']:.4f} |")
    L.append("")
    L.append("| architecture | cells | proved > 0 | set to 0 by the EMT ring-down screen | exported > 0 | ramp cells with no passing D |"); L.append("|---|---|---|---|---|---|")
    for a in ARCHS:
        t = S["tables"][a]
        L.append(f"| {NAME[a]} | {t.get('cells', '-')} | {t.get('proved_positive', '-')} | {t.get('masked_by_ringdown', '-')} | {t.get('exported_positive', '-')} | {t.get('ramp_no_rule_cells', '-')} of 1040 |")

    L.append("\n### T6. Reduced models against the EMT forced-slip probes (`verify/arch/fit_reduced.json`)\n")
    fd = S["fit"]["droop"]
    L.append("Droop (no fitted constants). Largest amount an EMT bin mean (forward sweeps, 0 to 3 rad) lies BELOW the lowest consistent model curve, "
             "and the margin used (fit set + 0.02 pu):\n")
    L.append("| Vg | margin used [pu] | held-out set: largest shortfall [pu] | held-out bins inside |"); L.append("|---|---|---|---|")
    for k in ("1.0", "0.5", "0.3", "0.05"):
        L.append(f"| {k} | {fd['margin'][k]:.3f} | {fd['val_below_max'][k]:.3f} | {100 * fd['val_inside'][k]:.1f}% |")
    L.append(f"\nDroop mode errors, worst probe: V mode rms {max(x['V_rms'] or 0 for x in fd['fit_set'] + fd['val_set']):.3f} pu, "
             f"C mode rms {max(x['C_rms'] or 0 for x in fd['fit_set'] + fd['val_set']):.3f} pu.\n")
    fv = S["fit"]["dvoc"]
    L.append("dVOC chatter mode (2 fitted constants per Vg):\n")
    L.append("| Vg | Zc fitted (R, X) [pu] | rms fit / held-out [pu] | margin below / above [pu] | held-out: largest below / above [pu] | held-out bins inside |")
    L.append("|---|---|---|---|---|---|")
    for k in ("1.0", "0.5", "0.3", "0.05"):
        L.append(f"| {k} | ({fv['zc'][k][0]:.3f}, {fv['zc'][k][1]:.3f}) | {fv['rms_fit'][k]:.3f} / {fv['rms_val'][k]:.3f} | {fv['margin_lo'][k]:.3f} / {fv['margin_hi'][k]:.3f} | "
                 f"{fv['val_below_max'][k]:.3f} / {fv['val_above_max'][k]:.3f} | {100 * fv['val_inside'][k]:.1f}% |")
    txt = "\n".join(L) + "\n"
    res = REPO / "RESULT_EMT4.md"
    body = res.read_text() if res.exists() else "# EMT4\n\n<!-- TABLES -->\n<!-- /TABLES -->\n"
    a, b = body.index("<!-- TABLES -->"), body.index("<!-- /TABLES -->")
    res.write_text(body[:a] + "<!-- TABLES -->\n" + txt + body[b:])
    print(txt[:6000])


if __name__ == "__main__":
    main()
