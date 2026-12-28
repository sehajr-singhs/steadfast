"""Write RESULT_EMT3.md (repo root) and emt3_summary.json from the JSON files of run_emt3.py. Counting only."""
import json, pathlib, statistics as st

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[1]
ARCHS = ["openibr", "droop", "dvoc"]
NAME = {"openibr": "(a) OpenIBR VSM", "droop": "(b) droop + cascaded PI", "dvoc": "(c) dVOC"}
CLASS = {"openibr": (0.0, 0.3, 0.5), "droop": (0.05, 0.3, 0.5), "dvoc": (0.05, 0.3, 0.5)}
POLS = [("static", None), ("tuner", 0.15), ("steadfast", 0.15), ("oracle", 0.15), ("tuner", 0.04), ("steadfast", 0.04), ("oracle", 0.04)]


def load(p):
    f = HERE / p
    return json.load(open(f)) if f.exists() else None


def med(x):
    return st.median(x) if x else None


def f(x, n=3):
    return "-" if x is None else (f"{x:.{n}f}" if isinstance(x, float) else str(x))


def pname(p, t):
    return p if t is None else f"{p} (t_req {int(t * 1000)} ms)"


def sound_summary(arch, d):
    pts = d["points"]
    out = dict(points=len(pts), prefault_slip=sum(p["prefault_slip"] for p in pts), rows=[])
    for cls in ("in", "out"):
        sel = [p for p in pts if (p["vf"] in CLASS[arch]) == (cls == "in") and not p["prefault_slip"]]
        withp = [p for p in sel if p["proved"] is not None and p["proved"] > 0.0015]
        opt = [p for p in withp if p.get("at_proved_minus_1ms_slipped")]
        ratios = [p["proved"] / p["emt_cct_lb"] for p in withp if isinstance(p.get("emt_cct_lb"), float) and p["emt_cct_lb"] > 0
                  and not p.get("at_proved_minus_1ms_slipped")]
        capped = sum(1 for p in withp if isinstance(p.get("emt_cct"), str))
        out[cls] = dict(points=len(sel), with_proof=len(withp), slipped_at_proved_minus_1ms=len(opt),
                        ratio_proved_over_emt_cct_median=med(ratios), ratio_min=min(ratios) if ratios else None,
                        ratio_max=max(ratios) if ratios else None, emt_cct_above_scan=capped,
                        optimistic_points=[{k: p[k] for k in ("scr", "h", "d", "p", "vf", "proved", "emt_cct")} for p in opt])
    if arch != "openibr":
        for P in (1.0, 0.7, 0.4):
            sel = [p for p in pts if p["p"] == P and p["vf"] in CLASS[arch] and not p["prefault_slip"] and p["proved"] and p["proved"] > 0.0015]
            out["rows"].append(dict(P=P, with_proof=len(sel), slipped=sum(1 for p in sel if p.get("at_proved_minus_1ms_slipped"))))
    return out


def in_duty(r, arch):
    """balanced single sag inside the proved class and no longer than the proved time of the setting used (true SCR)"""
    c = r["cfg"]; T = r["decision"]["cct_used_true_scr"]
    return c["ev"] == "sag" and c.get("vf") in CLASS[arch] and T is not None and T > 0 and c["tf"] <= T


def closed_summary(arch, d):
    runs = d["runs"]
    S = {}
    for p, t in POLS:
        rs = [r for r in runs if r["policy"] == p and (t is None or abs(r["t_req"] - t) < 1e-6)]
        if not rs: continue
        e = [r["emt"] for r in rs]
        sites = {}
        for r in rs: sites.setdefault(r["SCR"], r["decision"])
        adm = [r for r in rs if r["decision"]["path"] in ("admitted", "stepped", "derate")]
        settled = [x["t_settle"] for x in e if x["ride_through"]]
        S[pname(p, t)] = dict(
            runs=len(rs), ride_through=sum(x["ride_through"] for x in e), slipped=sum(x["slipped"] for x in e),
            prefault_slip=sum(x["prefault_slip"] for x in e), tripped=sum(x["tripped"] for x in e),
            not_settled_no_slip=sum(1 for x in e if not x["slipped"] and not x["settled"] and not x["tripped"]),
            guard_admitted_runs=len(adm), admitted_then_slipped=sum(r["emt"]["slipped"] for r in adm),
            admitted_then_slipped_in_duty=sum(r["emt"]["slipped"] for r in adm if in_duty(r, arch)),
            admitted_in_duty_runs=sum(1 for r in adm if in_duty(r, arch)),
            admitted_then_prefault_slip=sum(r["emt"]["prefault_slip"] for r in adm),
            no_cert_sites=sum(1 for v in sites.values() if v["no_cert"]),
            sites_below_rated=sum(1 for v in sites.values() if v["P"] < 0.9999), n_sites=len(sites),
            mean_P=st.mean(v["P"] for v in sites.values()),
            curtail_pu_h_per_year_all_sites=sum((1 - v["P"]) * 8760 for v in sites.values()),
            event_deficit_pu_h=sum(x["e_deficit_pu_s"] for x in e) / 3600.0,
            f_min_median=med([x["f_min"] for x in e if not x["slipped"]]), f_min_worst=min([x["f_min"] for x in e if not x["slipped"]], default=None),
            df_max_median=med([x["df_max"] for x in e if not x["slipped"]]),
            t_settle_median=med(settled), t_settle_max=max(settled) if settled else None,
            i_peak_median=med([x["i_peak_pu"] for x in e]),
            sites={str(k): dict(H=v["H"], D=v["D"], P=v["P"], path=v["path"]) for k, v in sorted(sites.items())},
            per_scr={str(s): sum(r["emt"]["ride_through"] for r in rs if r["SCR"] == s) for s in d["scrs"]},
            per_event={ev["name"]: sum(r["emt"]["ride_through"] for r in rs if r["event_name"] == ev["name"]) for ev in d["events"]})
    # certificate vs EMT on every balanced single-sag run
    cv = dict(ride_ride=0, ride_fail=0, notcov_ride=0, notcov_fail=0, ride_fail_runs=[])
    for r in runs:
        c = r["cfg"]
        if c["ev"] != "sag": continue
        ok = r["emt"]["ride_through"] and not r["emt"]["prefault_slip"]
        if in_duty(r, arch):
            cv["ride_ride" if not r["emt"]["slipped"] else "ride_fail"] += 1
            if r["emt"]["slipped"]:
                cv["ride_fail_runs"].append(dict(policy=r["policy"], t_req=r["t_req"], SCR=r["SCR"], vf=c["vf"], tf=c["tf"],
                                                 H=r["decision"]["H"], D=r["decision"]["D"], P=r["decision"]["P"],
                                                 proved=r["decision"]["cct_used_true_scr"], prefault_slip=r["emt"]["prefault_slip"]))
        else:
            cv["notcov_ride" if ok else "notcov_fail"] += 1
    return dict(policies=S, cert_vs_emt=cv, est={str(s): next(dict(scr_hat=r["est"]["scr_hat"], lo=r["est"]["scr_lo"], hi=r["est"]["scr_hi"],
                exact=r["scr_exact"], cov=r["est"]["cov_in"] / max(1, r["est"]["cov_n"])) for r in runs
                if r["SCR"] == s and r["policy"] == "steadfast") for s in d["scrs"]})


def main():
    summ = dict(sound={}, closed={}, closed_pcomm1={})
    for a in ARCHS:
        s = load(f"emt3_sound_{a}.json"); c = load(f"emt3_closed_{a}.json"); c1 = load(f"emt3_closed_{a}_pcomm1.json")
        if s: summ["sound"][a] = sound_summary(a, s)
        if c: summ["closed"][a] = closed_summary(a, c)
        if c1: summ["closed_pcomm1"][a] = closed_summary(a, c1)
    json.dump(summ, open(HERE / "emt3_summary.json", "w"), indent=1)
    write_tables(summ)
    print(json.dumps({a: {k: v for k, v in summ["sound"].get(a, {}).items() if k in ("in", "out")} for a in ARCHS}, indent=1)[:4000])
    for a in ARCHS:
        if a in summ["closed"]:
            for k, v in summ["closed"][a]["policies"].items():
                print(a, k, {x: v[x] for x in ("runs", "ride_through", "slipped", "prefault_slip", "guard_admitted_runs",
                                                "admitted_then_slipped", "admitted_then_slipped_in_duty", "sites_below_rated", "mean_P")})
            print(a, "cert vs emt", {k: v for k, v in summ["closed"][a]["cert_vs_emt"].items() if k != "ride_fail_runs"})


def write_tables(summ):
    L = []
    L.append("### T1. Phasor proof vs EMT, fixed settings (balanced grid-EMF sags, `emt3_sound_<arch>.json`)\n")
    L.append("Proof class: sag depths the tables are proved for (generic: 0.05, 0.3, 0.5 pu; OpenIBR: 0, 0.3, 0.5 pu). "
             "Optimistic = the EMT plant slipped a pole on a fault 1 ms shorter than the proved time. "
             "Ratio = proved time / EMT critical clearing time (bisection, 6 steps), over points that rode through at the proved time.\n")
    L.append("| architecture | sags | points | slipped at proved - 1 ms (optimistic) | proved / EMT CCT median (min to max) | EMT CCT above scan top |")
    L.append("|---|---|---|---|---|---|")
    for a in ARCHS:
        v = summ["sound"].get(a)
        if not v: continue
        for k, lab in (("in", "in proof class"), ("out", "outside (generic 0 pu, OpenIBR 0.05 pu)")):
            x = v[k]
            L.append(f"| {NAME[a]} | {lab} | {x['with_proof']} | {x['slipped_at_proved_minus_1ms']} | {f(x['ratio_proved_over_emt_cct_median'], 2)} "
                     f"({f(x['ratio_min'], 2)} to {f(x['ratio_max'], 2)}) | {x['emt_cct_above_scan']} |")
    L.append("")
    L.append("Optimistic points by pre-fault power (in proof class):\n")
    L.append("| architecture | P0 1.0 | P0 0.7 | P0 0.4 |"); L.append("|---|---|---|---|")
    for a in ("droop", "dvoc"):
        v = summ["sound"].get(a)
        if v: L.append(f"| {NAME[a]} | " + " | ".join(f"{r['slipped']} of {r['with_proof']}" for r in v["rows"]) + " |")
    L.append("")
    for key, title in (("closed", "T2. Closed loop, main sweep (commissioning at 0.5 pu, `emt3_closed_<arch>.json`)"),
                       ("closed_pcomm1", "T3. Sensitivity: commissioning at 1.0 pu (`emt3_closed_<arch>_pcomm1.json`)")):
        if not summ[key]: continue
        L.append(f"### {title}\n")
        L.append("8 SCRs x 17 events = 136 EMT runs per policy. Ride-through = no slip, settled in the last 0.5 s, no PWM trip. "
                 "Pre-fault slip = lost synchronism between t = 1 s and the fault (after the commit). Admitted = the guard "
                 "admitted a setting or hf_guard_derate proved a power. In duty = balanced single sag in the proof class, no longer "
                 "than the proved time of the setting used at the true SCR.\n")
        L.append("| architecture | policy | ride-through | slips | of which pre-fault | not settled, no slip | PWM trip | admitted runs | admitted then slipped | of which in duty (in-duty runs) |")
        L.append("|---|---|---|---|---|---|---|---|---|---|")
        for a in ARCHS:
            v = summ[key].get(a)
            if not v: continue
            for p, x in v["policies"].items():
                L.append(f"| {NAME[a]} | {p} | {x['ride_through']}/{x['runs']} | {x['slipped']} | {x['prefault_slip']} | {x['not_settled_no_slip']} | "
                         f"{x['tripped']} | {x['guard_admitted_runs']} | {x['admitted_then_slipped']} | {x['admitted_then_slipped_in_duty']} ({x['admitted_in_duty_runs']}) |")
        L.append("")
        L.append("Certificate of the setting actually used vs EMT, every balanced single-sag run of the sweep (all policies):\n")
        L.append("| architecture | cert says ride, EMT rides (no slip) | cert says ride, EMT SLIPS | not covered, EMT rides | not covered, EMT fails |")
        L.append("|---|---|---|---|---|")
        for a in ARCHS:
            v = summ[key].get(a)
            if v:
                c = v["cert_vs_emt"]
                L.append(f"| {NAME[a]} | {c['ride_ride']} | {c['ride_fail']} | {c['notcov_ride']} | {c['notcov_fail']} |")
        L.append("")
    v = summ["closed"]
    if v:
        L.append("### T4. OEM-proxy benchmark metrics (main sweep)\n")
        L.append("f_min / max |f - f_grid|: inverter internal frequency, over runs without a slip. Settling: time after the last "
                 "clearing until |f - f_grid| stays below 0.05 Hz, over runs that rode through. Event deficit: sum over the 136 runs of "
                 "the integral of (1 pu - PCC power) from the fault to the end of the run (pu-h). Steady curtailment: sum over the 8 sites "
                 "of (1 - P) x 8760 h (pu-h per year, if every site could otherwise run at 1 pu all year).\n")
        L.append("| architecture | policy | FRT survival | f_min median / worst [Hz] | max abs(f - f_grid) median [Hz] | settling median / max [s] | event deficit [pu-h] | sites below rated (of 8) | steady curtailment [pu-h/yr] | sites with no certified setting |")
        L.append("|---|---|---|---|---|---|---|---|---|---|")
        for a in ARCHS:
            if a not in v: continue
            for p, x in v[a]["policies"].items():
                L.append(f"| {NAME[a]} | {p} | {x['ride_through']}/{x['runs']} | {f(x['f_min_median'], 3)} / {f(x['f_min_worst'], 3)} | "
                         f"{f(x['df_max_median'], 3)} | {f(x['t_settle_median'], 2)} / {f(x['t_settle_max'], 2)} | {f(x['event_deficit_pu_h'], 4)} | "
                         f"{x['sites_below_rated']} | {f(x['curtail_pu_h_per_year_all_sites'], 0)} | {x['no_cert_sites']} |")
        L.append("")
        L.append("### T5. Settings chosen per site (main sweep): H, D, P, decision path\n")
        for a in ARCHS:
            if a not in v: continue
            pols = list(v[a]["policies"].keys())
            L.append(f"{NAME[a]}:\n")
            L.append("| SCR | " + " | ".join(pols) + " |"); L.append("|---" * (len(pols) + 1) + "|")
            for sc in v[a]["policies"][pols[0]]["sites"]:
                cells = []
                for p in pols:
                    z = v[a]["policies"][p]["sites"][sc]
                    cells.append(f"({z['H']:g}, {z['D']:g}) P {z['P']:.2f} {z['path']}, {v[a]['policies'][p]['per_scr'][str(float(sc))]}/17")
                L.append(f"| {sc} | " + " | ".join(cells) + " |")
            L.append("")
        L.append("### T6. Ride-through per event (main sweep, out of 8 SCRs)\n")
        for a in ARCHS:
            if a not in v: continue
            pols = list(v[a]["policies"].keys())
            L.append(f"{NAME[a]}:\n")
            L.append("| event | " + " | ".join(pols) + " |"); L.append("|---" * (len(pols) + 1) + "|")
            for ev in v[a]["policies"][pols[0]]["per_event"]:
                L.append(f"| {ev} | " + " | ".join(str(v[a]["policies"][p]["per_event"][ev]) for p in pols) + " |")
            L.append("")
        L.append("### T7. Online estimator at the commit (steadfast runs, seed 1)\n")
        L.append("| architecture | SCR nominal | SCR exact at the measurement point | SCR_hat | interval | coverage before the fault |")
        L.append("|---|---|---|---|---|---|")
        for a in ARCHS:
            if a not in v: continue
            for sc, e in v[a]["est"].items():
                L.append(f"| {NAME[a]} | {sc} | {e['exact']:.3f} | {e['scr_hat']:.2f} | {e['lo']:.2f} to {'unbounded' if e['hi'] < 0 else format(e['hi'], '.2f')} | {100 * e['cov']:.1f}% |")
        L.append("")
    txt = "\n".join(L)
    res = REPO / "RESULT_EMT3.md"
    body = res.read_text() if res.exists() else "<!-- TABLES -->\n<!-- /TABLES -->\n"
    a, b = body.index("<!-- TABLES -->"), body.index("<!-- /TABLES -->")
    res.write_text(body[:a] + "<!-- TABLES -->\n" + txt + "\n" + body[b:])


if __name__ == "__main__":
    main()
