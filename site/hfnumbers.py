"""Every number on the Steadfast site and in the whitepaper comes from here.

numbers.load() reads the repo's result JSON files (and two source-code constants) and returns:
  N: dict of scalar strings, keyed by letters-only names (they double as LaTeX macro names)
  T: dict of tables, each {"head": [...], "rows": [[...], ...], "src": "file"}
  SRC: dict key -> source file, for the audit list written by build.py
Nothing here is typed by hand except labels and the formatting rules.
Pending parts (fleet certificate, joint IEEE 2800 certificate) are looked up by pending(); missing files give None.
"""
import json, pathlib, re
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]


def _j(rel):
    return json.load(open(ROOT / rel, encoding="utf-8"))


def f1(x): return f"{x:.1f}"
def f2(x): return f"{x:.2f}"
def f0(x): return f"{x:.0f}"
def ms(x): return f"{1000 * x:.1f}"
def ms0(x): return f"{1000 * x:.0f}"
def pct(x): return f"{100 * x:.0f}"
def comma(n): return f"{int(n):,}"
def num(x):
    """Grid values as the repo writes them: 1.5, 2, 10, 0.5."""
    return f"{x:g}"


class Book:
    def __init__(self):
        self.N, self.T, self.SRC = {}, {}, {}

    def put(self, key, val, src):
        assert re.fullmatch(r"[A-Za-z]+", key), key
        assert key not in self.N, f"duplicate {key}"
        self.N[key] = str(val); self.SRC[key] = src

    def table(self, key, head, rows, src):
        self.T[key] = {"head": head, "rows": [[str(c) for c in r] for r in rows], "src": src}


def load():
    b = Book(); p = b.put

    # ---------- envelope at grid points (verify/envelope.json)
    s = "verify/envelope.json"; e = _j(s)
    cct = np.array(e["cct"], float); tru = np.array(e["true_cct"], float)
    p("envPoints", cct.size, s); p("envViolations", e["soundness_violations"], s)
    p("envScrLo", num(min(e["SCR"])), s); p("envScrHi", num(max(e["SCR"])), s)
    p("envHLo", num(min(e["H"])), s); p("envHHi", num(max(e["H"])), s)
    p("envDLo", num(min(e["D"])), s); p("envDHi", num(max(e["D"])), s)
    p("envSags", ", ".join(num(v) for v in e["VF"]), s)
    p("envSagsSlash", " / ".join(num(v) for v in e["VF"]), s)
    p("envNSags", len(e["VF"]), s)
    with np.errstate(divide="ignore", invalid="ignore"):
        r = cct / tru
    p("envTightMedian", f2(np.median(r)), s)
    m = tru >= 0.05
    p("envTightMedianFifty", f2(np.median(r[m])), s); p("envTightMin", f2(r[m].min()), s); p("envTightMax", f2(r[m].max()), s)

    # ---------- model constants (verify/model.py source)
    ms_ = (ROOT / "verify/model.py").read_text(encoding="utf-8")
    for key, name in [("modelXv", "XV"), ("modelR", "R"), ("modelImax", "IMAX"), ("modelE", "E")]:
        p(key, re.search(rf"^{name}\s*=\s*([0-9.]+)", ms_, re.M).group(1), "verify/model.py")
    p("modelHz", f0(float(re.search(r"^W0\s*=\s*2 \* np\.pi \* ([0-9.]+)", ms_, re.M).group(1))), "verify/model.py")

    # ---------- 2-D cells (verify/cells.json, bench/cell_soundness.json)
    s = "verify/cells.json"; c = _j(s)
    ec = np.array(c["env_cell"], float); co = np.array(c["corner"], float)
    rr = ec / co
    p("cellsN", rr.size, s); p("cellsMedianPct", pct(np.median(rr)), s)
    p("cellsMinPct", pct(rr.min()), s); p("cellsMaxPct", pct(rr.max()), s); p("cellsDepth", c["max_depth"], s)
    s = "bench/cell_soundness.json"; cs = _j(s)
    p("cellSndSamples", cs["samples"], s); p("cellSndFaults", comma(cs["total_tested"]), s); p("cellSndSlips", cs["total_slipped"], s)

    # ---------- 3-D cells (verify/cells3d.json, verify/cells3d_p0.json)
    s = "verify/cells3d.json"; A = _j(s); P = _j("verify/cells3d_p0.json")
    ca = np.array(A["env_cell"], float); cb = np.array(P["env_cell"], float); nsub = A["nsub"]
    NAMES = ["10 to inf", "5 to 10", "3 to 5", "2 to 3", "1.5 to 2"]
    H_, D_ = A["H"], A["D"]
    p("scrCells", ca.shape[0], s); p("scrSub", nsub, s); p("hdCells", (len(H_) - 1) * (len(D_) - 1), s)
    p("cellsBoxes", comma(A["boxes"]), s); p("cellsCapMs", ms0(A["tmax"]), s); p("cellsDtMs", ms(A["dt"]), s)
    p("cellsInflation", f"{A['inflation']:.0e}".replace("e-0", "e-"), s)
    band = lambda g: ca[g * nsub:(g + 1) * nsub].min(axis=0)
    weak, strong = band(4), band(0)
    p("weakBandLo", ms(weak.min()), s); p("weakBandHi", ms(weak.max()), s)
    p("strongBandLo", ms(strong.min()), s); p("strongBandHi", ms(strong.max()), s)
    rows = []
    for j in range(len(H_) - 1):
        for k in range(len(D_) - 1):
            vals = [ca[g * nsub:(g + 1) * nsub, j, k].min() for g in range(5)][::-1]
            rows.append([f"{num(H_[j])} to {num(H_[j + 1])}", f"{num(D_[k])} to {num(D_[k + 1])}"] + [ms(v) for v in vals])
    b.table("rated", ["H cell [s]", "D cell"] + [f"SCR {n}" for n in NAMES[::-1]], rows, s)
    p("powerBoxes", comma(P["boxes"]), "verify/cells3d_p0.json")
    pe = P["p_edges"]; p("pLo", f"{pe[0]:.1f}", "verify/cells3d_p0.json"); p("pHi", f"{pe[-1]:.1f}", "verify/cells3d_p0.json")
    TQ = [0.04, 0.08, 0.12, 0.15]
    rows = []
    for g in range(5)[::-1]:
        row = [NAMES[g]]
        for t in TQ:
            best = None
            for q in range(cb.shape[0])[::-1]:
                v = cb[q, g * nsub:(g + 1) * nsub].min(axis=0)
                if (v >= t).any():
                    best = pe[q + 1]; break
            row.append("none" if best is None else f2(best))
        rows.append(row)
    b.table("ceiling", ["SCR interval"] + [f"t_req {ms0(t)} ms" for t in TQ], rows, "verify/cells3d_p0.json")
    # weakest band at 40 ms, read back from the table just built
    p("ceilWeakForty", rows[0][1], "verify/cells3d_p0.json")
    s = "verify/cellkern_check.json"; k = _j(s)
    p("kernBoxes", k["boxes"], s); p("kernIdentical", k["identical"], s)
    p("kernValues", comma(k["table_A_recomputed_with_c"]["values"]), s)
    p("kernPySec", f0(k["table_A_recomputed_with_c"]["python_seconds"]), s); p("kernCSec", f0(k["table_A_recomputed_with_c"]["c_seconds"]), s)

    # ---------- soundness of the 3-D cells through the C guard
    s = "bench/cell3d_soundness.json"; sn = _j(s)
    p("sndFaults", comma(sn["total_faults_simulated"]), s); p("sndSlips", sn["total_slipped"], s)
    pt, iv, dr, pz = sn["point_scr"], sn["scr_interval"], sn["derate"], sn["p0_table"]
    rows = [
        ["off-grid SCR point, rated power", pt["samples"], comma(pt["faults_simulated"]), pt["slipped"], pt["bracket_violations"]],
        ["SCR interval, 5 SCR values per interval", f"{iv['samples']} ({iv['proved']} proved)", comma(iv["faults_simulated"]), iv["slipped"], iv["bracket_violations"]],
        ["derate, any (H, D)", f"{dr['any_HD']['requests']} ({dr['any_HD']['proved']} proved)", comma(dr["any_HD"]["faults_simulated"]), dr["any_HD"]["slipped"], dr["any_HD"]["bracket_violations"]],
        ["derate, fixed (H, D)", f"{dr['fixed_HD']['requests']} ({dr['fixed_HD']['proved']} proved)", comma(dr["fixed_HD"]["faults_simulated"]), dr["fixed_HD"]["slipped"], dr["fixed_HD"]["bracket_violations"]],
        ["power table directly", pz["samples"], comma(pz["faults_simulated"]), pz["slipped"], pz["bracket_violations"]],
        ["total", "", comma(sn["total_faults_simulated"]), sn["total_slipped"], ""],
    ]
    b.table("soundness", ["check", "samples", "faults simulated", "slips", "bracket violations"], rows, s)
    s = "bench/cell3d_soundness_recheck.json"; rc = _j(s)
    p("recheckFaults", comma(rc["total_faults_simulated"]), s); p("recheckSlips", rc["total_slipped"], s)
    s = "bench/cell3d_tightness.json"; tt = _j(s)
    p("tightSamples", tt["samples"], s); p("tightMedian", f2(tt["proved_over_true_median"]), s)
    p("tightMin", f2(tt["proved_over_true_min"]), s); p("tightMax", f2(tt["proved_over_true_max"]), s)
    p("tightAbove", tt["proved_above_true"], s)
    s = "bench/derate_table.json"; dt = _j(s); pv = dt["proved_vs_snap"]
    p("snapSamples", comma(pv["samples"]), s); p("snapMedian", f2(pv["proved_over_snap_median"]), s)
    p("snapMin", f2(pv["proved_over_snap_min"]), s); p("snapMax", f2(pv["proved_over_snap_max"]), s); p("snapBelow", pv["proved_below_snap"], s)

    # ---------- guard
    s = "guard/test_guard.json"; g = _j(s)
    p("guardChecks", g["checks"], s); p("guardFailed", g["checks_failed"], s)
    p("nsRangePoint", f0(g["ns_range_point"]), s); p("nsRangePm", f0(g["ns_range_pm20pct"]), s)
    p("nsAdmit", f0(g["ns_admit_rel_err_0.2"]), s)
    p("nsDerateFixed", f0(g["ns_derate_fixed_HD"]), s); p("nsDerateAny", f0(g["ns_derate_any_HD"]), s)
    b.table("guardtime", ["call", "ns per decision"], [
        ["hf_guard_admit, SCR error 20% (interval path)", f0(g["ns_admit_rel_err_0.2"])],
        ["hf_guard_admit_range, one SCR value", f0(g["ns_range_point"])],
        ["hf_guard_admit_range, SCR +-20%", f0(g["ns_range_pm20pct"])],
        ["hf_guard_derate, fixed (H, D)", f0(g["ns_derate_fixed_HD"])],
        ["hf_guard_derate, any (H, D)", f0(g["ns_derate_any_HD"])]], s)
    s = "bench/repro_check.json"; rp = _j(s)
    p("reproN", len(rp), s); p("reproSame", sum(1 for v in rp.values() if v["identical_to_committed"] and v["exit_code"] == 0), s)

    # ---------- rule benchmark
    s = "bench/benchmark.json"; bm = _j(s)
    p("benchTreqMs", ms0(bm["T_REQ"]), s); nsites = len(bm["rows"]); p("benchSites", nsites, s)
    pol = [("fixed", "fixed (one setting for every site)"), ("adaptive", "adaptive, tuned on a test list"), ("guarded", "adaptive + Steadfast guard")]
    rows = []
    for key, lab in pol:
        fails = [r["SCR"] for r in bm["rows"] if r[key]["rides_all"] is False]
        none = [r["SCR"] for r in bm["rows"] if r[key]["H"] is None]
        hs = [r[key]["H"] for r in bm["rows"] if r[key]["H"] is not None]
        fs = f"{len(fails)} of {nsites}" + (f" (SCR {', '.join(num(x) for x in fails)})" if fails else "")
        ns = f"{len(none)}" + (f" (SCR {', '.join(num(x) for x in none)})" if none else "")
        rows.append([lab, fs, ns, f2(np.mean(hs)) + " s"])
        p({"fixed": "benchFixed", "adaptive": "benchList", "guarded": "benchGuard"}[key] + "Fails", len(fails), s)
        p({"fixed": "benchFixed", "adaptive": "benchList", "guarded": "benchGuard"}[key] + "MeanH", f2(np.mean(hs)), s)
        if key == "guarded":
            p("benchGuardNone", len(none), s); p("benchGuardNoneScr", ", ".join(num(x) for x in none), s)
    b.table("bench", ["policy", "sites failing a required sag", "sites flagged no certified setting", "mean H where a setting was used"], rows, s)

    s = "bench/benchmark_learned.json"; bl = _j(s); sm = bl["summary"]
    lab = {"fixed": "fixed", "test_list": "test-list rule", "learned": "learned MLP, unchecked", "learned_guarded": "learned MLP + guard"}
    rows = [[lab[k], f"{sm[k]['fails']} of {len(bl['rows'])}", sm[k]["no_certified_setting"], f2(sm[k]["mean_H"]) + " s"] for k in bl["policies"]]
    b.table("learned", ["policy", "sites failing a required sag", "no certified setting", "mean H"], rows, s)
    p("learnedFails", sm["learned"]["fails"], s); p("learnedGuardFails", sm["learned_guarded"]["fails"], s)
    s = "learn/policy.json"; lp = _j(s)
    p("mlpHidden", lp["hidden"], s); p("mlpTrain", lp["n_train"], s); p("mlpActions", len(lp["H_grid"]) * len(lp["D_grid"]), s)

    s = "bench/benchmark_scr_interval.json"; si = _j(s)
    p("sweepErr", pct(si["scr_rel_err"]), s)
    rows = []
    for ek, v in si["by_e"].items():
        lg = v["summary"]["learned_guarded"]
        rows.append([ek, lg["fails"], lg["no_certified_setting"], lg["derated_sites"], lg["derate_failures"], lg["tripped_sites"], lg["sites_true_scr_outside_interval"]])
    b.table("sweep", ["SCR error e", "guarded fails", "no setting at rated power", "derated (proved)", "derated sites that fail in simulation", "still no proved power", "true SCR outside the interval"], rows, s)
    p("sweepMaxFails", max(int(r[1]) for r in rows), s)

    # ---------- OpenIBR certificate and EMT replay
    s = "adapters/openibr/envelope_openibr.json"; oe = _j(s)
    occ = np.array(oe["cct"], float)
    p("oibPoints", oe["n_points"], s); p("oibCctLo", f2(occ.min()), s); p("oibCctHi", f2(occ.max()), s)
    p("oibCapped", int((occ >= max(oe["tf_scan"]) - 1e-9).sum()), s)
    p("oibH", ", ".join(num(x) for x in oe["H"]), s); p("oibD", ", ".join(num(x) for x in oe["D"]), s)
    p("oibScr", ", ".join(num(x) for x in oe["SCR"]), s)
    s = "adapters/openibr/replay.json"; rpl = _j(s)
    p("rpPoints", rpl["n_points_replayed"], s); p("rpRuns", rpl["runs"], s)
    p("rpRide", rpl["soundness"]["riding_through"], s); p("rpN", rpl["soundness"]["n"], s)
    p("rpMarginRide", rpl["margin"]["riding_through"], s); p("rpMarginN", rpl["margin"]["n"], s)
    off = {round(x["TF"] - x["certified_cct"], 6) for x in rpl["rows"] if x["kind"] != "certified"}
    assert len(off) == 1; p("rpMarginS", f"{off.pop():g}", s)

    # ---------- virtual HIL (adapters/openibr/sil)
    s = "adapters/openibr/sil/sil_summary.json"; S = _j(s)
    src = (ROOT / "adapters/openibr/sil/sil_host.c").read_text(encoding="utf-8")
    kplant = float(re.search(r"#define DT_PLANT\s+\(1\.0 / ([0-9.e]+)\)", src).group(1))
    sup = int(re.search(r"#define SUP_SUB\s+(\d+)", src).group(1)); dll = int(re.search(r"#define DLL_SUB\s+(\d+)", src).group(1))
    p("silPlantKhz", f0(kplant / 1000), "adapters/openibr/sil/sil_host.c")
    p("silStepUs", f0(1e6 * sup / kplant), "adapters/openibr/sil/sil_host.c")
    p("silCtrlKhz", f0(kplant / dll / 1000), "adapters/openibr/sil/sil_host.c")
    hdr = (ROOT / "adapters/openibr/sil/sil_est.h").read_text(encoding="utf-8")
    p("estKappa", re.search(r"#define SIL_EST_KAPPA\s+([0-9.]+)", hdr).group(1), "adapters/openibr/sil/sil_est.h")
    p("oibNP", len(oe["P"]), "adapters/openibr/envelope_openibr.json"); p("oibNVF", len(oe["VF"]), "adapters/openibr/envelope_openibr.json")
    run0 = _j("adapters/openibr/sil/sil_closed.json")["runs"][0]
    p("silAdcBits", run0["adc_bits"], "adapters/openibr/sil/sil_closed.json")
    p("silDelay", run0["delay_samples"], "adapters/openibr/sil/sil_closed.json")
    p("silDelayUs", f0(run0["delay_samples"] * 1e6 * sup / kplant), "adapters/openibr/sil/sil_closed.json")
    p("silNoise", f"{run0['noise_v_pu']:g}", "adapters/openibr/sil/sil_closed.json")
    p("silDither", f"{run0['q_dither_pu']:g}", "adapters/openibr/sil/sil_closed.json")
    p("silDitherHz", run0["f_dither_hz"], "adapters/openibr/sil/sil_closed.json")
    p("silTreq", f"{run0['t_req']:g}", "adapters/openibr/sil/sil_closed.json")
    est = S["estimator"]
    p("estRuns", len(_j("adapters/openibr/sil/sil_estimator.json")["runs"]), "adapters/openibr/sil/sil_estimator.json")
    p("estCovered", sum(1 for r in _j("adapters/openibr/sil/sil_estimator.json")["runs"] if r["coverage"]["in_bound"] == r["coverage"]["n"]), "adapters/openibr/sil/sil_estimator.json")
    low = [x for x in est if x["scr"] <= 5]
    p("estBiasLo", f0(min(-x["err_mean"] for x in low)), s); p("estBiasHi", f0(max(-x["err_mean"] for x in low)), s)
    top = max(est, key=lambda x: x["scr"]); p("estTopScr", num(top["scr"]), s); p("estTopErr", f"{top['err_mean']:+.1f}", s)
    s3 = [x for x in est if x["scr"] == 3][0]; p("estThreeLo", f2(s3["lo_min"]), s); p("estThreeHi", f2(s3["hi_max"]), s)
    rows = []
    for x in est:
        rows.append([num(x["scr"]), f"{x['exact']:.3f}", f"{x['hat_min']:.2f} to {x['hat_max']:.2f}", f"{x['err_mean']:+.1f}",
                     f2(x["lo_min"]), "unbounded" if x["hi_max"] is None or x["hi_max"] < 0 else f2(x["hi_max"]), f"{100 * x['coverage']:.1f}%", f"{100 * x['cov_stat']:.1f}%"])
    b.table("estimator", ["SCR nominal", "SCR exact", "SCR_hat (min to max)", "error % (mean)", "SCR_lo (min)", "SCR_hi (max)", "bound coverage", "3-sigma coverage"], rows, s)
    tot = S["closed_totals"]; nruns = sum(v["runs"] for v in tot.values())
    p("silRuns", nruns, s); p("silRide", sum(v["ride"] for v in tot.values()), s)
    lab = {"fixed": "fixed (OpenIBR default)", "tuner": "test-list tuner, unchecked", "guarded": "tuner + guard, estimated SCR interval", "guarded_oracle": "tuner + guard, true SCR"}
    rows = [[lab[k], v["runs"], v["ride"], v["slip"], v["trip"], v["unsettled"], v["no_cert"], ", ".join(f"({num(a)}, {num(c)})" for a, c in v["used"])] for k, v in tot.items()]
    b.table("silTotals", ["policy", "runs", "ride through", "slip", "PWM trip", "not settled", "no certified setting", "settings used"], rows, s)
    p("silRej", S["rejections"]["estimator"], s); p("silRejN", S["rejections"]["n"], s)
    p("silAdmSlip", len(S["admitted_and_slipped"]), s)
    cv = S["cert_vs_emt"]
    p("cvRideRide", cv.get("cert says ride, EMT rides", 0), s); p("cvRideFail", len(S["cert_ride_emt_fail"]), s)
    p("cvNotRide", cv.get("cert says not certified, EMT rides", 0), s); p("cvNone", cv.get("no certificate (SCR below table)", 0), s)
    p("cvNotFail", cv.get("cert says not certified, EMT fails", 0), s)
    p("silSlips", len(S["slips"]), s)
    lg = S["closed_long"]
    p("longRuns", len(lg), s); p("longSlips", sum(r["slipped"] for r in lg), s)
    p("longSlipTf", ", ".join(sorted({num(r["tf"]) for r in lg if r["slipped"]})), s)
    p("longAdmSlip", sum(1 for r in lg if r["slipped"] and r["admitted"] and r["mode"] in ("guarded", "guarded_oracle")), s)
    tm = S["timing"]
    net = [r["cyc"]["p50"] - r["tsc_pair"] for r in tm]
    p("tmRuns", len(tm), s); p("tmNetLo", min(net), s); p("tmNetHi", max(net), s)
    p("tmStepLo", f1(min(r["step"]["p50_ns"] for r in tm) / 1000), s); p("tmStepHi", f1(max(r["step"]["p50_ns"] for r in tm) / 1000), s)
    p("tmGhz", f2(np.mean([r["tsc_hz"] for r in tm]) / 1e9), s)
    fp = S["footprint"]["steadfast_guard_openibr.o"]
    p("fpCode", fp["code"], s); p("fpTables", fp["rdata"], s); p("fpRam", fp["ram"], s)
    p("fpCodeOs", S["footprint"]["steadfast_guard_openibr_Os.o"]["code"], s)
    p("estStateBytes", comma(S["est_state_bytes"]), s)
    rows = [[k.replace(".o", ""), v["code"], v["rdata"], v["ram"]] for k, v in S["footprint"].items()]
    b.table("footprint", ["object", "code (.text) bytes", "tables (.rdata) bytes", "RAM bytes"], rows, s)

    # ---------- phase jumps and frequency events
    s = "verify/phasejump.json"; pj = _j(s)
    p("pjPoints", pj["soundness"]["positive"]["simulated"], s)
    p("pjSlips", pj["soundness"]["positive"]["slips"] + pj["soundness"]["negative"]["slips"], s)
    p("pjMargin", f1(pj["soundness"]["positive"]["margin_deg"]), s)
    s = "verify/phasejump_ieee.json"; pi = _j(s)
    p("ieeeReq", f0(pi["requirement_deg"]), s); p("ieeeN", pi["points_total"], s)
    p("ieeePosBelow", len(pi["positive_below_25"]), s); p("ieeeNegBelow", len(pi["negative_below_25"]), s)
    rows = [[num(x["P0"]), num(x["SCR"]), f1(x["theta_pos_deg"]), f1(x["theta_neg_deg"]),
             "below" if x["theta_pos_deg"] < pi["requirement_deg"] or x["theta_neg_deg"] < pi["requirement_deg"] else "meets"] for x in pi["points"]]
    b.table("ieee", ["P0 [pu]", "SCR", "certified + jump [deg]", "certified - jump [deg]", f"vs {f0(pi['requirement_deg'])} deg"], rows, s)
    p("ieeeBothOk", sum(1 for r in rows if r[4] == "meets"), s)
    s = "verify/freq_event.json"; fe = _j(s)
    b.table("freq", ["event", "rides through / total"], [[ev["name"], f"{ev['passed']} / {ev['total']}"] for ev in fe["events"]], s)
    p("freqT", f0(fe["T"]), s)
    _guard_now(b); _sm(b); _joint(b); _vloop(b); _fleet(b); _site6(b); _omc(b); _emt4(b); _siemens(b)
    return b


def _guard_now(b):
    """The current guard source (3-D cell and joint tables), sizes from the compilers (sil_sm_footprint.json)."""
    p = b.put
    s = "adapters/openibr/sil/sil_sm_footprint.json"; f = _j(s)["objects"]
    arm, x86 = f["arm"], f["x86"]
    p("gNowMSevenCode", comma(arm["cortex-m7 guard -Os"]["code_bytes"]), s)
    p("gNowMSevenTables", comma(arm["cortex-m7 guard -Os"]["rodata_bytes"]), s)
    p("gNowMSevenTablesKb", f"{arm['cortex-m7 guard -Os']['rodata_bytes'] / 1024:.1f}", s)
    p("gNowMFourCode", comma(arm["cortex-m4f guard -Os"]["code_bytes"]), s)
    p("gNowXCode", comma(x86["steadfast_guard_openibr.o"]["code_bytes"]), s)
    p("gNowXCodeOs", comma(x86["steadfast_guard_openibr_Os.o"]["code_bytes"]), s)
    p("gNowXTables", comma(x86["steadfast_guard_openibr.o"]["rdata_bytes"]), s)
    p("gNowRam", x86["steadfast_guard_openibr.o"]["rw_bytes"], s)
    p("smMSevenCode", comma(arm["cortex-m7 est_sm -Os"]["code_bytes"]), s)
    p("smMSevenRo", comma(arm["cortex-m7 est_sm -Os"]["rodata_bytes"]), s)
    p("smXCode", comma(x86["sil_est_sm.o"]["code_bytes"]), s)
    p("smStateArm", comma(arm["sizeof sm_state_probe"]) if not isinstance(arm["sizeof sm_state_probe"], dict) else comma(x86["sizeof_state"]), s)
    s = "guard/test_guard.json"; g = _j(s)
    p("nsJoint", f0(g["ns_joint_pm20pct"]), s)
    b.table("guardsize", ["object", "target, flags", "code bytes", "tables bytes", "RAM bytes"], [
        ["guard, loop build (2-D OpenIBR tables)", "x86-64, -O2", _j("adapters/openibr/sil/sil_summary.json")["footprint"]["steadfast_guard_openibr.o"]["code"],
         _j("adapters/openibr/sil/sil_summary.json")["footprint"]["steadfast_guard_openibr.o"]["rdata"], _j("adapters/openibr/sil/sil_summary.json")["footprint"]["steadfast_guard_openibr.o"]["ram"]],
        ["guard, current source", "x86-64, -O2", x86["steadfast_guard_openibr.o"]["code_bytes"], x86["steadfast_guard_openibr.o"]["rdata_bytes"], x86["steadfast_guard_openibr.o"]["rw_bytes"]],
        ["guard, current source", "x86-64, -Os", x86["steadfast_guard_openibr_Os.o"]["code_bytes"], x86["steadfast_guard_openibr_Os.o"]["rdata_bytes"], x86["steadfast_guard_openibr_Os.o"]["rw_bytes"]],
        ["guard, current source", "Cortex-M7, -Os", arm["cortex-m7 guard -Os"]["code_bytes"], arm["cortex-m7 guard -Os"]["rodata_bytes"], arm["cortex-m7 guard -Os"]["rw_bytes"]],
        ["guard, current source", "Cortex-M4F, -Os", arm["cortex-m4f guard -Os"]["code_bytes"], arm["cortex-m4f guard -Os"]["rodata_bytes"], arm["cortex-m4f guard -Os"]["rw_bytes"]],
        ["set-membership estimator", "x86-64, -O2", x86["sil_est_sm.o"]["code_bytes"], x86["sil_est_sm.o"]["rdata_bytes"], x86["sil_est_sm.o"]["rw_bytes"]],
        ["set-membership estimator", "Cortex-M7, -Os", arm["cortex-m7 est_sm -Os"]["code_bytes"], arm["cortex-m7 est_sm -Os"]["rodata_bytes"], arm["cortex-m7 est_sm -Os"]["rw_bytes"]],
    ], "adapters/openibr/sil/sil_sm_footprint.json")


def _sm(b):
    """Set-membership SCR estimator (RESULT_EST.md): sil_sm_summary.json, sil_sm_accuracy.json, sil_sm_bench.json."""
    p = b.put
    s = "adapters/openibr/sil/sil_sm_summary.json"; S = _j(s)
    a = _j("adapters/openibr/sil/sil_sm_accuracy.json"); sm = a["runs"][0]["sm"]; sa = "adapters/openibr/sil/sil_sm_accuracy.json"
    p("smStateBytes", comma(sm["state_bytes"]), sa)
    p("smDither", f"{a['q_dither_pu']:g}", sa); p("smToneA", f"{sm['f1']:g}", sa); p("smToneB", f"{sm['f2']:g}", sa)
    p("smWindow", f"{sm['T']:g}", sa); p("smDz", f"{sm['delta_z']:g}", sa); p("smEmax", f"{sm['e_max']:g}", sa)
    p("smPeq", f"{sm['p_eq']:.0e}".replace("e-0", "e-"), sa); p("smFsv", f"{sm['fs_v']:g}", sa)
    p("smKg", f"{sm['kg']:.3f}", sa)
    src = (ROOT / "adapters/openibr/sil/sil_host.c").read_text(encoding="utf-8")
    fs0 = float(re.search(r'env_d\("SIL_FSV", ([0-9.]+)\)', src).group(1)); p("silFsvDefault", f"{fs0:g}", "adapters/openibr/sil/sil_host.c")
    p("smDitherMin", f"{S['dither_smallest_tight']:g}", s)
    p("smModelCheck", f"{S['modelcheck_worst']:.4f}", s)
    p("smModelMargin", f1(sm["delta_z"] / S["modelcheck_worst"]), s)
    acc = S["accuracy"]
    p("smAccRuns", len(a["runs"]), sa)
    p("smAccCovIn", comma(sum(x["cov_in"] for x in acc)), s); p("smAccCovN", comma(sum(x["cov_n"] for x in acc)), s)
    a3 = [x for x in acc if x["scr"] == 3][0]
    p("smThreeLo", f2(a3["lo"]), s); p("smThreeHi", f2(a3["hi"]), s)
    p("smWidthLo", f2(min(x["width_mean"] for x in acc)), s); p("smWidthHi", f2(max(x["width_mean"] for x in acc)), s)
    bi = S["bias"]
    p("rlsBiasWorst", f1(100 * max(-x["rls15"] for x in bi)), s)
    p("rlsFsBiasMax", f1(100 * max(abs(x["rls35"]) for x in bi)), s)
    p("smBiasMax", f1(100 * max(abs(x["sm"]) for x in bi)), s)
    m = S["sm_main"]
    p("smClosedRuns", sum(m[k]["runs"] for k in ("fixed", "tuner", "guarded", "guarded_oracle")), s)
    p("smClosedRide", sum(m[k]["ride"] for k in ("fixed", "tuner", "guarded", "guarded_oracle")), s)
    p("smN", m["guarded"]["runs"], s)
    p("smFound", m["guarded"]["runs"] - m["guarded"]["no_cert"], s)
    p("smOracleFound", m["guarded_oracle"]["runs"] - m["guarded_oracle"]["no_cert"], s)
    p("smAdmSlip", m["guarded"]["admitted_slipped"] + m["guarded_oracle"]["admitted_slipped"], s)
    p("smCovIn", comma(m["sm_coverage_steps"]["scr_in"]), s); p("smCovN", comma(m["sm_coverage_steps"]["n"]), s)
    p("smNeq", comma(m["n_eq_total"]), s); p("smUnion", f"{m['n_eq_total'] * sm['p_eq']:.1e}".replace("e-0", "e-"), s)
    p("smMaxRatio", f2(m["max_ratio"]), s); p("smOut", m["n_out"], s); p("smReset", m["n_reset"], s)
    q = S["sm_q01"]; p("smQFound", q["guarded"]["runs"] - q["guarded"]["no_cert"], s)
    fs = S["sm_fs15"]; p("smFsFound", fs["guarded"]["runs"] - fs["guarded"]["no_cert"], s)
    p("smFsWithInterval", fs["sm_commit"]["runs_with_interval"], s); p("smFsRuns", fs["sm_commit"]["runs"], s)
    r = S["rls_fs15"]; p("rlsFound", r["guarded"]["runs"] - r["guarded"]["no_cert"], s)
    r = S["rls_fs35"]; p("rlsFsFound", r["guarded"]["runs"] - r["guarded"]["no_cert"], s)
    v0 = S["v0_nostep"]; p("smNoStepRuns", v0["runs_with_out"], s)
    rows = []
    for x, y in zip(acc, bi):
        assert x["scr"] == y["scr"]
        rows.append([num(x["scr"]), f"{f2(x['lo'])} to {f2(x['hi'])}", f2(x["width_mean"]), f"{x['cov_in']} of {x['cov_n']}",
                     f"{100 * y['rls15']:+.1f}%", f"{100 * y['rls35']:+.1f}%", f"{100 * y['sm']:+.1f}%"])
    b.table("smAcc", ["SCR", "SM [lo, hi] at commit (worst over seeds)", "SM hi/lo (mean)", "SM coverage, steps",
                      f"RLS error, V FS {fs0:g} pu", f"RLS error, V FS {sm['fs_v']:g} pu", "SM centre error"], rows, s)
    lab = [("sm_main", f"SM, {a['q_dither_pu']:g} pu x 2 tones, V FS {sm['fs_v']:g} pu (main)"),
           ("sm_q01", f"SM, {S['dither_smallest_tight']:g} pu x 2 tones, V FS {sm['fs_v']:g} pu"),
           ("sm_fs15", f"SM, {a['q_dither_pu']:g} pu x 2 tones, V FS {fs0:g} pu (default ADC)"),
           ("rls_fs35", f"RLS (earlier), V FS {sm['fs_v']:g} pu"), ("rls_fs15", f"RLS (earlier), V FS {fs0:g} pu, as published")]
    rows = []
    for k, l in lab:
        x = S[k]; g, o = x["guarded"], x["guarded_oracle"]
        tot = sum(x[m_]["runs"] for m_ in ("fixed", "tuner", "guarded", "guarded_oracle"))
        rid = sum(x[m_]["ride"] for m_ in ("fixed", "tuner", "guarded", "guarded_oracle"))
        rows.append([l, f"{g['runs'] - g['no_cert']} of {g['runs']}", f"{o['runs'] - o['no_cert']} of {o['runs']}", f"{rid} of {tot}",
                     g["admitted_slipped"] + o["admitted_slipped"]])
    b.table("smClosed", ["configuration", "guarded: certified setting found", "oracle: found", "rides through", "admitted then slipped"], rows, s)
    s = "adapters/openibr/sil/sil_sm_bench.json"; bn = _j(s)["runs"]
    o2 = [r for r in bn if r["opt"] == "-O2"]
    p("smTickPfifty", max(r["normal"]["p50"] for r in o2), s)
    p("smTickClose", comma(max(max(r["close_sorted"]) for r in o2)), s)
    p("smTscGhz", f2(np.mean([r["tsc_hz"] for r in o2]) / 1e9), s)


def _joint(b):
    """Joint sag + phase jump + frequency ramp certificate (RESULT_P2.md section 1)."""
    p = b.put
    s = "verify/joint.json"; J = _j(s)
    cell = np.array(J["env_cell"], float); pe = J["p_edges"]; lv = {x["name"]: i for i, x in enumerate(J["levels"])}
    p("jBoxes", comma(J["boxes"]), s); p("jSec", f0(J["seconds"]), s); p("jSlice", f2(J["jump_slice_deg"]), s)
    p("jPLo", num(pe[0]), s); p("jPLoHi", num(pe[1]), s); p("jPHi", num(pe[-1]), s); p("jNsub", J["nsub"], s)
    p("jDtMs", ms(J["dt"]), s); p("jCapMs", ms0(J["tmax"]), s)
    top = max(J["levels"], key=lambda x: (x["theta_deg"] > 0) + (x["rocof_hz_s"] > 0) + x["rocof_hz_s"] / 100)
    p("jTheta", f0(top["theta_deg"]), s); p("jRocof", f"{top['rocof_hz_s']:g}", s); p("jDf", f"{top['df_max_hz']:g}", s)
    p("jRocofLow", f"{min(x['rocof_hz_s'] for x in J['levels'] if x['rocof_hz_s'] > 0):g}", s)
    lt = lv[top["name"]]; e = cell[lt]
    p("jTopLowN", int((e[0] > 0).sum()), s); p("jCellN", e[0].size, s)
    p("jTopRatedN", int((e[-1] > 0).sum()), s)
    p("jTopLowMed", ms(np.median(e[0][e[0] > 0])), s)
    jj = [x for x in J["levels"] if x["theta_deg"] == top["theta_deg"] and x["rocof_hz_s"] == 0][0]; lj = lv[jj["name"]]
    p("jJumpRatedN", int((cell[lj][-1] > 0).sum()), s)
    so = [x for x in J["levels"] if x["theta_deg"] == 0 and x["rocof_hz_s"] == 0][0]; ls = lv[so["name"]]
    p("jSagRatedN", int((cell[ls][-1] > 0).sum()), s)
    p("jSagRatedMed", ms(np.median(cell[ls][-1][cell[ls][-1] > 0])), s)
    p("jJumpRatedMed", ms(np.median(cell[lj][-1][cell[lj][-1] > 0])), s)
    rows = []
    for l, x in enumerate(J["levels"]):
        cols = []
        for q in range(len(pe) - 1):
            v = cell[l, q].ravel(); nz = v[v > 0]
            cols.append(f"{len(nz)}/{v.size}" + (f", {ms(np.median(nz))}" if len(nz) else ""))
        rows.append([x["name"]] + cols)
    b.table("joint", ["disturbance class"] + [f"P0 {num(pe[q])} to {num(pe[q + 1])}" for q in range(len(pe) - 1)], rows, s)
    s = "verify/joint_sound.json"; JS = _j(s)
    p("jSoundFaults", comma(JS["total_simulated"]), s); p("jSoundSlips", JS["total_slips"], s)
    b.table("jointSound", ["disturbance class", "cells simulated", "corners", "faults simulated", "slips"],
            [[o["level"], o["cells_with_proof"], o["corners"], o["simulated"], o["slips"]] for o in JS["runs"]]
            + [["total", "", "", JS["total_simulated"], JS["total_slips"]]], s)
    s = "verify/jointkern_check.json"; k = _j(s); p("jKernSame", k["identical"], s); p("jKernN", k["boxes"], s)
    s = "verify/joint_v1_independent_jumps.json"; J1 = _j(s)
    c1 = np.array(J1["env_cell"], float); l1 = {x["name"]: i for i, x in enumerate(J1["levels"])}
    k25 = [n for n, x in zip(l1, J1["levels"]) if x["theta_deg"] == top["theta_deg"]][0]
    p("jIndepJumpCells", int((c1[l1[k25]] > 0).sum()), s)
    big = [i for i, x in enumerate(J1["levels"]) if x["df_max_hz"] > top["df_max_hz"]]
    p("jBigDf", f"{min(J1['levels'][i]['df_max_hz'] for i in big):g}", s); p("jBigDfCells", int(sum((c1[i] > 0).sum() for i in big)), s)


def _vloop(b):
    """Voltage-loop (3-state) family against the 2-state certificate (RESULT_P2.md section 2)."""
    p = b.put
    s = "verify/vloop.json"; VL = _j(s)
    flat = [r for a in VL["cells"] for bb in a for c in bb for r in c]
    n = len(flat); p("vlN", n, s)
    p("vlFast", sum(r["tau_star"] > 0 for r in flat), s)
    p("vlSlow", sum(r["tau_min"] is not None for r in flat), s)
    p("vlAw", sum(bool(r["aw_proved"]) for r in flat), s)
    tm = [r["tau_min"] for r in flat if r["tau_min"] is not None]
    p("vlTauLo", f"{min(tm):g}", s); p("vlTauHi", f"{max(tm):g}", s)
    rr = [r["T3_fast"] / r["T2"] for r in flat]
    p("vlFastMed", f2(np.median(rr)), s); p("vlFastLo", f2(min(rr)), s); p("vlFastHi", f2(max(rr)), s)
    p("vlQ", f"{VL['Q']:g}", s); p("vlEmax", f"{VL['E_MAX']:g}", s)
    s = "verify/vloop_sound.json"; VS = _j(s)
    p("vlStudyLo", f"{VS['study_tau_min']:.3f}", s); p("vlStudyHi", f"{VS['study_tau_max']:.3f}", s)
    p("vlSoundFaults", comma(sum(c["simulated"] for c in VS["cases"].values())), s)
    p("vlSoundSlips", sum(c["slips"] for c in VS["cases"].values()), s)
    lab = {"slow_at_tau_min": "slow loop at tau_min", "slow_below": "slow loop at 0.99 tau_min", "aw_tau_1ms": "anti-windup, tau_v 1 ms",
           "aw_tau_50ms": "anti-windup, tau_v 50 ms", "vt_loop_50ms_not_covered": "terminal-voltage loop, 50 ms"}
    cov = {"slow_at_tau_min": "yes", "slow_below": "no", "aw_tau_1ms": "yes", "aw_tau_50ms": "yes", "vt_loop_50ms_not_covered": "no"}
    b.table("vloopSound", ["case", "covered by a proof", "faults", "slips"],
            [[lab.get(k, k), cov.get(k, "?"), c["simulated"], c["slips"]] for k, c in VS["cases"].items()], s)


def _fleet(b):
    """Fleet study (RESULT_FLEET.md): verify/fleet/*.json."""
    p = b.put
    s = "verify/fleet/certify_fleet.json"; ce = _j(s)
    pr = [r for r in ce["box_sweep"] if r["ok"]]
    p("flBoxes", len(ce["box_sweep"]), s); p("flProved", len(pr), s)
    p("flProvedSat", sum(1 for r in pr if any(r["saturated_subboxes"])), s)
    p("flLimBoxes", sum(1 for r in ce["box_sweep"] if any(r["saturated_subboxes"])), s)
    p("flCertLo", f2(1000 * min(f["certified_cct_s"] for f in ce["faults"])), s)
    p("flCertHi", f2(1000 * max(f["certified_cct_s"] for f in ce["faults"])), s)
    p("flSimLo", f0(1000 * min(f["simulated_cct_s"] for f in ce["faults"])), s)
    p("flSimHi", f0(1000 * max(f["simulated_cct_s"] for f in ce["faults"])), s)
    p("flStates", 4 * len(ce["base"]["H"]), s)
    for key, fn in (("Base", "screen.json"), ("Weak", "screen_weak.json")):
        s = "verify/fleet/" + fn; S = _j(s); sm = S["summary"]
        p(f"fl{key}N", comma(sm["n_combos"]), s); p(f"fl{key}Fail", comma(sm["combos_fleet_fail_any_sag"]), s)
        p(f"fl{key}Inter", comma(sm["combos_interaction_any"]), s)
        p(f"fl{key}Scr", ", ".join(f2(x) for x in S["local_SCR"]), s)
        p(f"fl{key}Tie", f"{S['grid_tie_X']:g}", s); p(f"fl{key}Treq", ms0(S["t_req"]), s)
        p(f"fl{key}Unstable", sm["small_signal_unstable"], s)
        smp = [c for c in S["combos"] if c["fleet_sim_cct"]]
        solo = {(o["inverter"] - 1, o["H"], o["D"]): o["solo_sim_cct"] for o in S["solo"]}
        rs = [c["fleet_sim_cct"][f] / max(min(solo[(i, c["H"][i], c["D"][i])][f] for i in range(len(c["H"]))), 1e-9) for c in smp for f in S["faults"]]
        p(f"fl{key}SoloMed", f2(np.median(rs)), s); p(f"fl{key}SoloMin", f2(min(rs)), s)
        p(f"fl{key}Sampled", len(smp), s)
        rows = [[f, S["summary"]["fleet_fail_t_req"][f], S["summary"]["fleet_fail_promise"].get(f, "-"),
                 S["summary"]["solo_fail_t_req_any_inverter"][f], S["summary"]["interaction_fail"][f]] for f in S["faults"]]
        b.table(f"fleet{key}", ["fault", "fleet fails at t_req", "fleet fails at the joint promise", "some member fails alone", "interaction failures"], rows, s)
        uni = [c for c in smp if len(set(zip(c["H"], c["D"]))) == 1]
        rows = []
        for c in uni:
            al = {f: min(solo[(i, c["H"][i], c["D"][i])][f] for i in range(len(c["H"]))) for f in S["faults"][:3]}
            rows.append([f"{c['H'][0]:g}", f"{c['D'][0]:g}", ms0(c["t_promise"])] + [f"{ms0(al[f])} / {ms0(c['fleet_sim_cct'][f])}" for f in S["faults"][:3]]
                        + ["yes" if c["fleet_ok"] else "no"])
        p(f"fl{key}UniN", len(uni), s)
        p(f"fl{key}UniBelow", sum(1 for c in uni if min(c["fleet_sim_cct"][f] for f in S["faults"][:3]) < c["t_promise"]), s)
        b.table(f"fleetUni{key}", ["H", "D", "guards' joint promise [ms]"] + [f"{f}: alone / fleet [ms]" for f in S["faults"][:3]] + ["fleet rides t_req"], rows, s)
        if key == "Weak":
            hs_ = sorted({sum(c["H"]) for c in S["combos"]})
            b.table("fleetH", ["sum of H_i [s]", "combos", "fleet fails at t_req"],
                    [[f"{h:g}", sum(1 for c in S["combos"] if sum(c["H"]) == h), sum(1 for c in S["combos"] if sum(c["H"]) == h and not c["fleet_ok"])] for h in hs_], s)
    s = "verify/fleet/certify_fleet.json"
    b.table("fleetLure", ["dd [rad]", "dv [pu]", "sub-boxes with limiter active", "worst vertex real part [1/s]", "solver", "proved"],
            [[f"{r['dd']:g}", f"{r['dv']:g}", ", ".join(str(x) for x in r["saturated_subboxes"]), f2(r["vertex_max_real"]), r["solver"], "yes" if r["ok"] else "no"]
             for r in ce["box_sweep"]], s)
    b.table("fleetCct", ["fault", "certified CCT [ms]", "simulated CCT [ms]"],
            [[f["fault"], f"{1000 * f['certified_cct_s']:.3f}", f0(1000 * f["simulated_cct_s"])] for f in ce["faults"]], s)
    s = "verify/fleet/local_condition.json"; LC = _j(s)
    p("flLocalHolds", LC["n_local_condition_holds"], s); p("flLocalN", comma(LC["n_combos"]), s)
    s = "verify/fleet/remedy_scr.json"; R = _j(s)
    p("flRemBaseScr", ", ".join(f2(x) for x in R["base"]["scr_eff"]), s); p("flRemWeakScr", ", ".join(f2(x) for x in R["weak"]["scr_eff"]), s)
    p("flRemBaseAdm", R["base"]["admitted_combos"], s); p("flRemWeakAdm", R["weak"]["admitted_combos"], s)
    p("flRemBaseOk", comma(R["base"]["screen_combos_fleet_ok"]), s); p("flRemWeakOk", comma(R["weak"]["screen_combos_fleet_ok"]), s)
    s = "verify/fleet/single_check.json"; sc = _j(s)
    p("flModelMed", f2(sc["fleet_over_repo_median"]), s); p("flModelDiff", f0(1000 * sc["max_abs_diff_s"]), s)


def _site6(b):
    """Numbers of the newer parts quoted in the site's own prose (EMT3, traces, fleet rule, physics, fast voltage
    loops, processor-in-the-loop). Each is read from the JSON the part's result file was written from."""
    p = b.put
    # EMT3: three architectures, closed loop and the fixed-setting proof checks
    s = "adapters/emt3/emt3_summary.json"; E = _j(s)
    C, S = E["closed"], E["sound"]
    p("eRuns", C["openibr"]["policies"]["static"]["runs"], s)
    for a, k in (("openibr", "Oib"), ("droop", "Drp"), ("dvoc", "Dvc")):
        q = C[a]["policies"]
        p(f"e{k}Static", q["static"]["ride_through"], s)
        p(f"e{k}HfLong", q["steadfast (t_req 150 ms)"]["ride_through"], s)
        p(f"e{k}HfShort", q["steadfast (t_req 40 ms)"]["ride_through"], s)
        p(f"e{k}TunLong", q["tuner (t_req 150 ms)"]["ride_through"], s)
        p(f"e{k}TunShort", q["tuner (t_req 40 ms)"]["ride_through"], s)
        p(f"e{k}SndN", S[a]["in"]["with_proof"], s)
        p(f"e{k}SndSlip", S[a]["in"]["slipped_at_proved_minus_1ms"], s)
        p(f"e{k}SndRatio", f2(S[a]["in"]["ratio_proved_over_emt_cct_median"]), s)
    tq = sorted({r["t_req"] for r in _j("adapters/emt3/emt3_closed_droop.json")["runs"]})
    p("eTreqShort", ms0(tq[0]), "adapters/emt3/emt3_closed_droop.json"); p("eTreqLong", ms0(tq[-1]), "adapters/emt3/emt3_closed_droop.json")
    assert f"t_req {ms0(tq[-1])} ms" in " ".join(C["droop"]["policies"]) and f"t_req {ms0(tq[0])} ms" in " ".join(C["droop"]["policies"])
    adm = [q for k_, q in C["openibr"]["policies"].items() if k_.startswith(("steadfast", "oracle"))]
    p("eOibAdm", sum(q["guard_admitted_runs"] for q in adm), s)
    p("eOibAdmSlip", sum(q["admitted_then_slipped"] for q in adm), s)
    # traces (adapters/traces): reruns of recorded runs
    for name, k in (("sil_scr5_guarded", "trG"), ("sil_scr5_tuner", "trT"), ("emt3_droop_scr3_steadfast", "trDh"),
                    ("emt3_droop_scr3_tuner", "trDt"), ("emt3_droop_scr1p5_oracle", "trDo")):
        s = f"adapters/traces/{name}.json"; T = _j(s)
        assert T["rerun_matches_recorded"], name
        p(f"{k}Swing", f1(T["recorded"]["max_swing_deg"]), s)
        p(f"{k}H", num(T["decision"]["H"]), s); p(f"{k}D", num(T["decision"]["D"]), s)
        if T["kind"] == "sil":
            p(f"{k}Scr", num(T["cfg"]["HARNESS_SCR"]), s); p(f"{k}Vf", num(T["cfg"]["HARNESS_VF"]), s)
            p(f"{k}TfMs", ms0(T["cfg"]["HARNESS_TF"]), s); p(f"{k}Proved", num(T["decision"]["guard_cct_lb"]), s)
        else:
            p(f"{k}Scr", num(T["cfg"]["scr"]), s); p(f"{k}Vf", num(T["cfg"]["vf"]), s)
            p(f"{k}TfMs", ms0(T["cfg"]["tf"]), s); p(f"{k}TreqMs", ms0(T["selector"]["t_req"]), s)
            p(f"{k}P", num(T["decision"]["P"]), s)
    # fleet rule (verify/fleet2)
    s = "verify/fleet2/rules_weak_ip0.5.json"; W = _j(s)
    p("fTwoKp", num(W["opts"][-1]), s); p("fTwoWeakAfter", W["combos_fail_any_fault"], s); p("fTwoWeakN", comma(W["n_combos"]), s)
    s = "verify/fleet2/rules_base_ip0.5.json"; Bt = _j(s)
    p("fTwoBaseAfter", Bt["combos_fail_any_fault"], s); p("fTwoBaseN", comma(Bt["n_combos"]), s)
    s = "verify/fleet/screen_weak.json"; p("fTwoWeakBefore", _j(s)["summary"]["combos_fleet_fail_any_fault"], s)
    # physics (verify/phys, bench/phys_soundness.json)
    s = "verify/phys/headroom_summary.json"; G = _j(s)["gain_rated"]
    p("phGainMed", f2(G["median_ratio"]), s); p("phGainPct", pct(G["median_ratio"] - 1), s)
    p("phGainMs", f1(G["median_gain_ms"]), s); p("phCells", comma(G["cells"]), s)
    s = "bench/phys_soundness.json"; PS = _j(s)
    p("phLimFaults", comma(PS["part1_current_limit"]["faults"]), s); p("phLimSlips", PS["part1_current_limit"]["slips"], s)
    u = PS["part2_unbalanced"]
    p("phUnbFaults", comma(u["faults_cos"] + u["faults_adv"]), s); p("phUnbSlips", u["slips_cos"] + u["slips_adv"], s)
    # fast voltage loops (verify/vloop2*.json through verify/make_result_vloop2.load_all)
    import sys as _sys
    _sys.path.insert(0, str(ROOT / "verify"))
    import make_result_vloop2 as mv
    meta, cells = mv.load_all()
    i10 = meta["taus"].index(0.1)
    s = "verify/vloop2.json, verify/vloop2_p0_*.json"
    cov = lambda cs, f: sum(c["c"]["T2"] > 0 and c["c"]["track"]["T"][i10] >= f * c["c"]["T2"] - 1e-12 for c in cs)
    one = cells[(1.0, 1.0)]
    allc = [c for cs in cells.values() for c in cs]
    p("vtTau", f"{meta['taus'][i10]:g}", s)
    p("vtN", len(one), s); p("vtAllN", comma(len(allc)), s); p("vtPcells", len(cells), s)
    for f, k in ((0.5, "Half"), (0.75, "Tq"), (0.9, "Nine")):
        p(f"vtOne{k}", cov(one, f), s); p(f"vtAll{k}", cov(allc, f), s)
    s = "verify/vloop2_slipcheck.json"; SK = _j(s)
    kk = sorted((k_ for k_ in SK if k_.startswith("two_state_T2table_tau_")),
                key=lambda k_: float(re.search(r"tau_([0-9.]+)ms", k_).group(1)))[:1]   # the fastest regulator checked
    p("vtStiffTauMs", re.search(r"tau_([0-9.]+)ms", kk[0]).group(1), s)
    K = SK[kk[0]]["counts"]
    p("vtStiffSync", K["lost_sync"], s); p("vtStiffNoEq", K["no_equilibrium"], s)
    # processor-in-the-loop (adapters/pil/pil_result.json), once it exists
    s = "adapters/pil/pil_result.json"
    if (ROOT / s).exists():
        R = _j(s); I = R["identity"]; Z = R["size"]; K = R["counts"]
        cmp_ = {k: v for k, v in I.items() if "records" in v}
        p("pilRuns", len(cmp_), s)
        p("pilIdent", sum(v["identical"] for v in cmp_.values()), s)
        sil = {k: v for k, v in cmp_.items() if k.startswith("sil ")}; rep = {k: v for k, v in cmp_.items() if k.startswith("repo ")}
        gid = lambda v: v["identical"] or bool(v["detail"] and v["detail"]["guard_identical"])
        p("pilGuardPairs", len(cmp_), s); p("pilGuardIdent", sum(gid(v) for v in cmp_.values()), s)
        p("pilSilPairs", len(sil), s); p("pilEstIdent", sum(v["identical"] for v in sil.values()), s)
        p("pilRepoIdent", sum(v["identical"] for v in rep.values()), s); p("pilRepoPairs", len(rep), s)
        det = [v["detail"] for v in sil.values() if v["detail"]]
        if det:
            p("pilEstIntSame", sum(d["est_int_outputs_identical"] for d in det), s); p("pilEstDiffPairs", len(det), s)
            p("pilEstMaxRel", f"{max(max(d['est_max_rel_diff']) for d in det):.0e}".replace("e-0", "e-"), s)
            p("pilEstFirstS", f"{min(d['est_first_diff']['seconds_into_run'] for d in det):.1f}", s)
            p("pilEstDiffPct", f"{100 * max(d['est_samples_differing'] / d['est_samples'] for d in det):.0f}", s)
        L = R["libm_check"]
        p("pilLibmN", comma(L["n"]), s); p("pilLibmSin", L["sin"], s); p("pilLibmCos", L["cos"], s)
        p("pilLibmExp", L["exp"], s); p("pilLibmLog", L["log"], s)
        p("pilSilRec", comma(I["sil m4 -Os"]["records"]), s); p("pilRepoRec", comma(I["repo m4 -Os"]["records"]), s)
        p("pilEstSamples", comma(R["inputs"]["sil_records"]["estimator_samples"]), s)
        p("pilSilGuard", R["inputs"]["sil_records"]["guard_calls"], s)
        p("pilSilRuns", R["inputs"]["sil_records"]["init"], s)
        p("pilRepoRecorded", comma(R["inputs"]["repo"]["recorded_calls"]), s); p("pilRepoSweep", comma(R["inputs"]["repo"]["sweep_calls"]), s)
        for t, T_ in (("m4", "Mfour"), ("m7", "Mseven")):
            g = Z[f"guard_repo {t} -Os"]; e = Z[f"est_sm {t} -Os"]; o = Z[f"guard_openibr {t} -Os"]
            p(f"pilGuardFlash{T_}", comma(g["flash"]), s); p(f"pilGuardCode{T_}", comma(g["text"]), s)
            p(f"pilGuardTab{T_}", comma(g["rodata"]), s); p(f"pilGuardRam{T_}", comma(g["ram"]), s)
            p(f"pilOibFlash{T_}", comma(o["flash"]), s)
            p(f"pilEstFlash{T_}", comma(e["flash"]), s); p(f"pilEstRam{T_}", comma(e["ram"]), s)
            pc = K[f"guard {t} -Os"]["per_call"]
            for fn, k in (("hf_guard_admit_range", "Range"), ("hf_guard_derate", "Derate"), ("hf_guard_admit_joint", "Joint"),
                          ("hf_guard_admit", "Admit")):
                p(f"pil{k}Med{T_}", comma(pc[fn]["p50"]), s); p(f"pil{k}Max{T_}", comma(pc[fn]["max"]), s)
            sm = K[f"sil {t} -Os"]["sm_update"]
            p(f"pilSmMed{T_}", comma(sm["p50"]), s); p(f"pilSmMax{T_}", comma(sm["max"]), s)
            p(f"pilSnapMed{T_}", comma(K[f"sil {t} -Os"]["hf_guard_admit_snap"]["p50"]), s)
        p("pilCountCalls", K["subset"]["guard_calls"], s); p("pilCountSamples", comma(K["subset"]["est_slice"]), s)
        p("pilQemu", R["qemu"].split("version")[-1].strip().split()[0], s)


def _omc(b):
    """OpenModelica / OpenIPSL testbench (adapters/openmodelica/*.json, RESULT_OMC.md)."""
    p = b.put
    s = "adapters/openmodelica/omc_compare.json"; C = _j(s)
    p("omcErr", f"{max(r['max_abs_err_rad'] for r in C['rows']):.1e}".replace("e-0", "e-"), s); p("omcCmpN", len(C["rows"]), s)
    p("omcVer", C["versions"]["omc"].split()[1] if len(C["versions"]["omc"].split()) > 1 else C["versions"]["omc"], s)
    s = "adapters/openmodelica/omc_guardcheck.json"; G = _j(s)
    p("omcGcN", G["n"], s); p("omcGcMis", len(G["mismatches"]), s)
    s = "adapters/openmodelica/omc_sound.json"; S = _j(s)
    t = [r for r in S["rows"] if "error" not in r and r["cct"] > 1e-3]
    p("omcSndN", comma(len(t)), s); p("omcSndSlips", sum(r["slipped"] for r in t), s)
    p("omcSndProofN", comma(sum(r["sag_in_proof"] for r in t)), s)
    s = "adapters/openmodelica/omc_closed.json"; CL = _j(s)
    for pol, k in (("tuner", "Tun"), ("guarded", "Grd")):
        rr = [r for r in CL["rows"] if r["policy"] == pol and "error" not in r]
        p(f"omcCl{k}N", len(rr), s); p(f"omcCl{k}Slip", sum(r["slipped"] for r in rr), s)
        p(f"omcCl{k}AdmSlip", sum(bool(r["slipped"]) and r["admitted"] == 1 for r in rr), s)
    s = "adapters/openmodelica/omc_ieee9.json"; N9 = _j(s)
    pr = [r for r in N9["rows"] if "error" not in r and r["mult"] is None]
    p("omcNineN", comma(len(pr)), s); p("omcNineSlip", sum(r["slip_gfm"] for r in pr), s)
    p("omcNineSmSlip", sum(r["slip_sm"] for r in pr), s)


def _emt4(b):
    """Per-architecture tables for droop + PI and dVOC, and the dispatch-ramp rule (adapters/emt4/emt4_summary.json)."""
    p = b.put
    s = "adapters/emt4/emt4_summary.json"; S = _j(s)
    C, D = S["closed"], S["sound"]
    for a, k in (("droop", "Drop"), ("dvoc", "Dvc")):
        q = C[a]["policies"]
        p(f"eFour{k}Runs", q["static"]["runs"], s)
        p(f"eFour{k}Static", q["static"]["ride_through"], s)
        for tag, key in (("HfLong", "steadfast (t_req 150 ms)"), ("HfShort", "steadfast (t_req 40 ms)"),
                         ("TunLong", "tuner (t_req 150 ms)"), ("TunShort", "tuner (t_req 40 ms)")):
            p(f"eFour{k}{tag}", q[key]["ride_through"], s)
        hf = q["steadfast (t_req 40 ms)"]
        p(f"eFour{k}Adm", hf["guard_admitted_runs"], s); p(f"eFour{k}AdmSlip", hf["admitted_then_slipped"], s)
        p(f"eFour{k}InDuty", hf["admitted_in_duty_runs"], s); p(f"eFour{k}InDutySlip", hf["admitted_then_slipped_in_duty"], s)
        p(f"eFour{k}SndN", D[a]["emt3_points"]["proved_positive"] + D[a]["random"]["proved_positive"], s)
        p(f"eFour{k}SndSlip", D[a]["emt3_points"]["in"]["slipped_at_proved_minus_1ms"] + D[a]["random"]["in"]["slipped_at_proved_minus_1ms"], s)
        p(f"eFour{k}Ratio", f2(D[a]["emt3_points"]["in"]["ratio_proved_over_emt_cct_median"]), s)
        T = S["tables"][a]
        p(f"eFour{k}Cells", comma(T["cells"]), s); p(f"eFour{k}Proved", comma(T["proved_positive"]), s)
        p(f"eFour{k}Masked", T["masked_by_ringdown"], s); p(f"eFour{k}RampNoD", T["ramp_no_rule_cells"], s)
        R = S["ramp"][a]
        p(f"eFour{k}RampAdm", R["rule admits"]["runs"], s); p(f"eFour{k}RampSlip", R["rule admits"]["prefault_slip"], s)
        low = next(kk for kk in R if kk.startswith("D <= "))
        p(f"eFour{k}RampLowSlip", R[low]["prefault_slip"], s); p(f"eFour{k}RampLowN", R[low]["runs"], s)
        if a == "droop": p("eFourLowD", low.split()[-1], s)
        # steady curtailment and mean power (T3 table of RESULT_EMT4.md)
        for tag, key in (("Static", "static"), ("HfShort", "steadfast (t_req 40 ms)"), ("TunShort", "tuner (t_req 40 ms)")):
            p(f"eFour{k}Curt{tag}", comma(q[key]["curtail_pu_h_per_year_all_sites"]), s)
            p(f"eFour{k}MeanP{tag}", f"{q[key]['mean_P']:.3g}", s)
            p(f"eFour{k}Slip{tag}", q[key]["slipped"], s)
        p(f"eFour{k}WeakStatic", q["static"]["sites_below_rated"], s)


def _siemens(b):
    """Siemens collaboration ride-through generalization study (site2/data/siemens_generalize.json, snapshot of the study repo)."""
    p = b.put
    s = "site2/data/siemens_generalize.json"; G = _j(s)
    p("siemSets", G["sets"], s); p("siemFaults", comma(G["faults_per_model"] * len(G["models"])), s)
    p("siemFaultsPer", comma(G["faults_per_model"]), s)
    for k, tag in (("2s", "Two"), ("3s", "Three"), ("3s_aw", "Aw")):
        M = G["models"][k]
        p(f"siem{tag}Ride", comma(M["ride_through"]), s); p(f"siem{tag}Cert", comma(M["certified"]), s)
        p(f"siem{tag}False", M["certified_but_slipped"], s); p(f"siem{tag}Share", pct(M["share"]), s)
    p("siemFalse", sum(M["certified_but_slipped"] for M in G["models"].values()), s)
    p("siemShareLo", pct(min(M["share"] for M in G["models"].values())), s)
    p("siemShareHi", pct(max(M["share"] for M in G["models"].values())), s)


# ---------- pending parts: render only if their result files exist
PENDING = {
    "fleet": {
        "title": "Fleet: four inverters on one feeder",
        "files": ["RESULT_FLEET.md", "verify/fleet/RESULT_FLEET.md", "verify/fleet/RESULT.md"],
    },
    "joint": {
        "title": "Joint IEEE 2800 certificate, ISS proof for voltage-loop models, estimator fix",
        "files": ["RESULT_P2.md"],
    },
    "est": {
        "title": "Estimator result",
        "files": ["RESULT_EST.md", "adapters/openibr/sil/RESULT_EST.md"],
    },
    "fleet2": {
        "title": "Fleet, second pass",
        "files": ["RESULT_FLEET2.md", "verify/fleet/RESULT_FLEET2.md"],
    },
    "phys": {
        "title": "Thermal limits and unbalanced faults",
        "files": ["RESULT_PHYS.md"],
    },
}


def pending(name):
    """Return (path, markdown text) of the first result file that exists for a pending part, else None."""
    for rel in PENDING[name]["files"]:
        f = ROOT / rel
        if f.exists():
            return rel, f.read_text(encoding="utf-8")
    return None


def readme_limits():
    """The README's Limits section and the P1 'Not proved' bullet, verbatim (markdown bullets)."""
    t = (ROOT / "README.md").read_text(encoding="utf-8")
    sec = re.search(r"^## Limits\n(.*?)(?=^## )", t, re.S | re.M).group(1)
    items = _bullets(sec)
    p1 = re.search(r"<!-- P1 -->(.*?)<!-- /P1 -->", t, re.S)
    if p1:
        items += [x for x in _bullets(p1.group(1)) if x.startswith("Not proved")]
    return items


def readme_run():
    """The shell commands of the README's Run section, verbatim, one string per line."""
    t = (ROOT / "README.md").read_text(encoding="utf-8")
    sec = re.search(r"^## Run\n(.*?)(?=^## )", t, re.S | re.M).group(1)
    block = re.search(r"^```[^\n]*\n(.*?)^```", sec, re.S | re.M).group(1)
    return [ln.rstrip() for ln in block.splitlines() if ln.strip()]


def headline(md):
    """The headline part of a result file: its '## Headline' (or Summary) section, else the text before the first '## '."""
    m = re.search(r"^## (?:Headline|Summary|Results?|Key results?)\b[^\n]*\n(.*?)(?=^## |\Z)", md, re.S | re.M | re.I)
    if m: return m.group(1).strip()
    body = re.sub(r"^# .*\n", "", md, count=1)
    return re.split(r"^## ", body, maxsplit=1, flags=re.M)[0].strip()


def _bullets(sec):
    out, cur = [], None
    for line in sec.splitlines():
        if line.startswith("- "):
            if cur: out.append(cur)
            cur = line[2:].strip()
        elif cur is not None and line.startswith("  ") and line.strip():
            cur += " " + line.strip()
        elif cur is not None and not line.strip():
            out.append(cur); cur = None
    if cur: out.append(cur)
    return out


if __name__ == "__main__":
    bk = load()
    for k, v in bk.N.items():
        print(f"{k:22s} {v:28s} {bk.SRC[k]}")
    for k, v in bk.T.items():
        print("table", k, len(v["rows"]), "rows from", v["src"])
    for n in PENDING:
        print("pending", n, "present" if pending(n) else "missing")
