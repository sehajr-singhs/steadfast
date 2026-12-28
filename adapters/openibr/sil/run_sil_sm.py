"""Runs for the set-membership estimator (SIL_EST=sm). Every number in RESULT_EST.md comes from the JSON files this
script writes from runs of build/sil_host.exe (or from compilers/objdump for the footprint).

  python run_sil_sm.py regress     default build (SIL_EST unset) reproduces committed sil_estimator.json / sil_closed.json runs
  python run_sil_sm.py dither      dither amplitude sweep, no fault, SCR 1.5 / 3 / 10, seeds 1 and 2
  python run_sil_sm.py modelcheck  noise off and a 24-bit ADC: residual of every equation at the true Z (empirical delta_Z)
  python run_sil_sm.py accuracy    SCR 1.5 to 10, 5 seeds, no fault (V ADC full scale 3.5 pu, see below)
  python run_sil_sm.py closed      300-run closed-loop sweep (same grid as run_sil.py closed) with SIL_EST=sm
  python run_sil_sm.py accuracy15 / closed15   the same at the default V full scale 1.5 pu (the V channel clips)
  python run_sil_sm.py rls35acc / rls35closed  the old RLS estimator (default SIL_EST) at V full scale 3.5 pu, for comparison
The default V ADC full scale (1.5 pu peak) clips: with the 2-sample delay the PCC voltage carries a fast oscillation
with peaks of 2.4 to 3.0 pu at SCR 1.5 to 3 before any fault. A clipped sample has no error bound, so the set-membership
estimator drops every window that contains one. The main runs therefore use SIL_FSV=3.5 (no clipping).
  python run_sil_sm.py timing      serial, high priority, per-update TSC ticks of sm_update
  python run_sil_sm.py footprint   sizeof, x86 .o sizes, ARM Cortex-M4F / M7 cross-compiled sizes
  python run_sil_sm.py bench       bench_sm.c: per-update rdtsc ticks of sm_update outside the SIL, -O2 and -Os
"""
import json
import pathlib
import subprocess
import sys

import run_sil as R

HERE = pathlib.Path(__file__).resolve().parent
FSV = dict(SIL_FSV=3.5)
SM = dict(SIL_EST="sm", **FSV)
QD = 0.02          # main runs: smallest amplitude in `dither` with SCR_hi/SCR_lo <= 2 at every SCR (0.01 met the looser guard-row rule; closed01 runs it)
NO_FAULT = dict(HARNESS_VF="1.0", HARNESS_TF="0.1", SIL_MODE="fixed")
GRID = (2.0, 3.0, 5.0)   # guard table SCR rows
# pre-set rule for "tight": at every SCR and seed of the sweep, 100% coverage, and SCR_lo at the commit time at or above
# the guard row the TRUE SCR snaps to (so the interval never pushes the guard to a weaker row than the exact SCR would)

STRIP = ("timing", "wall_s")


def strip(r):
    r = dict(r)
    for k in STRIP:
        r.pop(k, None)
    return r


def regress():
    """Default mode must reproduce the committed results (timing fields excluded)."""
    old_e = json.load(open(HERE / "sil_estimator.json"))["runs"]
    old_c = json.load(open(HERE / "sil_closed.json"))["runs"]
    pick_e = [r for r in old_e if r["seed"] in (1, 3)][:8]
    pick_c = old_c[::25]
    cfgs = [dict(NO_FAULT, HARNESS_SCR=r["SCR"], SIL_SEED=int(r["seed"])) for r in pick_e]
    cfgs += [dict(HARNESS_SCR=r["SCR"], HARNESS_VF=r["VF"], HARNESS_TF=r["TF"], SIL_MODE=r["mode"], SIL_SEED=1) for r in pick_c]
    res, sec = R.run_many(cfgs)
    rows = []
    for old, new in zip(pick_e + pick_c, res):
        a, b = strip(old), strip(new)
        diff = sorted(k for k in set(a) | set(b) if a.get(k) != b.get(k))
        rows.append(dict(SCR=old["SCR"], mode=old["mode"], VF=old["VF"], TF=old["TF"], seed=old["seed"], identical=not diff, differing_keys=diff))
    out = dict(what="default build (SIL_EST unset) vs committed JSON, all fields except timing", n=len(rows),
               identical=sum(r["identical"] for r in rows), seconds=sec, rows=rows)
    json.dump(out, open(HERE / "sil_sm_regress.json", "w"), indent=1)
    print(f"regress: {out['identical']} of {out['n']} identical")


def summarize(r):
    s = r["sm"]
    return dict(SCR=r["SCR"], seed=r["seed"], q_dither_pu=r["q_dither_pu"], scr_exact=r["scr_true_exact"],
                lo=s["at_commit"]["scr_lo"], hi=s["at_commit"]["scr_hi"], hat=s["at_commit"]["scr_hat"],
                n_eq=s["at_commit"]["n_eq"], cov_n=s["coverage"]["n"], cov_scr=s["coverage"]["scr_in"],
                cov_rx=s["coverage"]["rx_in"], max_ratio=s["diag"]["max_ratio"], n_out=s["diag"]["n_out"],
                n_reset=s["end"]["n_reset"], n_skip=s["end"]["n_skip"])


def row_of(scr):
    r = [g for g in GRID if g <= scr]
    return max(r) if r else None


def dither():
    cfgs = [dict(NO_FAULT, **SM, HARNESS_SCR=s, SIL_QDITHER=q, SIL_SEED=k)
            for q in (0.005, 0.01, 0.015, 0.02, 0.03) for s in (1.5, 3.0, 5.0, 10.0) for k in (1, 2)]
    res, sec = R.run_many(cfgs)
    rows = [summarize(r) for r in res]
    by_q = {}
    for x in rows:
        b = by_q.setdefault(x["q_dither_pu"], dict(q=x["q_dither_pu"], worst_ratio=0.0, all_covered=True, same_row=True))
        ratio = (x["hi"] / x["lo"]) if x["hi"] > 0 else float("inf")
        x["ratio"] = ratio
        b["worst_ratio"] = max(b["worst_ratio"], ratio)
        b["all_covered"] &= (x["cov_scr"] == x["cov_n"] and x["cov_rx"] == x["cov_n"] and x["cov_n"] > 0)
        need = row_of(x["scr_exact"])
        x["same_row"] = (need is None) or (x["lo"] >= need)
        b["same_row"] &= x["same_row"]
    for b in by_q.values():
        b["tight"] = b["all_covered"] and b["same_row"]
    tight = [b["q"] for b in by_q.values() if b["tight"]]
    json.dump(dict(what="dither amplitude per tone (4 and 7 Hz), no fault, value at commit (5.5 s)", rule="full coverage and SCR_lo at commit >= the guard row of the true SCR, at every SCR and seed",
                   smallest_tight=min(tight) if tight else None, per_q=list(by_q.values()), seconds=sec, rows=rows, runs=res),
              open(HERE / "sil_sm_dither.json", "w"), indent=1)
    for b in by_q.values():
        print(b)


def modelcheck():
    cfgs = [dict(NO_FAULT, **SM, HARNESS_SCR=s, SIL_QDITHER=QD, SIL_SEED=1, SIL_NOISE_V=0, SIL_NOISE_I=0, SIL_ADC_BITS=24, SIL_DELAY=d)
            for s in (1.5, 2.0, 3.0, 5.0, 10.0) for d in (0, 2)]
    res, sec = R.run_many(cfgs)
    rows = [dict(SCR=r["SCR"], delay=r["delay_samples"], max_model=r["sm"]["diag"]["max_model"], max_ratio=r["sm"]["diag"]["max_ratio"],
                 n_eq=r["sm"]["end"]["n_eq"]) for r in res]
    json.dump(dict(what="noise off, 24-bit ADC: max over equations of |Y - R* A - X* B| / (|Z*| |A|), an empirical bound on the "
                        "unmodelled-dynamics term (assumed delta_Z = 0.02); includes the EMF leakage and the 24-bit quantization",
                   worst=max(x["max_model"] for x in rows), seconds=sec, rows=rows, runs=res),
              open(HERE / "sil_sm_modelcheck.json", "w"), indent=1)
    for x in rows:
        print(x)


def accuracy(seeds=(1, 2, 3, 4, 5)):
    cfgs = [dict(NO_FAULT, **SM, HARNESS_SCR=s, SIL_QDITHER=QD, SIL_SEED=k) for s in (1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0) for k in seeds]
    res, sec = R.run_many(cfgs)
    rows = [summarize(r) for r in res]
    json.dump(dict(what="set-membership estimator vs the true harness SCR, no fault, value at commit (5.5 s), coverage from the "
                        "first completed window to 6.0 s", q_dither_pu=QD, seconds=sec, rows=rows, runs=res),
              open(HERE / "sil_sm_accuracy.json", "w"), indent=1)
    for x in rows:
        print(x)


def closed(qd=QD, name="sil_sm_closed.json"):
    cfgs = [dict(**SM, HARNESS_SCR=s, HARNESS_VF=v, HARNESS_TF=tf, SIL_MODE=m, SIL_SEED=1, SIL_QDITHER=qd)
            for s in R.SCRS for v in R.VFS for tf in R.TFS for m in R.MODES]
    res, sec = R.run_many(cfgs)
    json.dump(dict(what="closed loop fault sweep, SIL_EST=sm", SCR=R.SCRS, VF=R.VFS, TF=R.TFS, modes=R.MODES, q_dither_pu=qd,
                   seconds=sec, retries=R.RETRIES, runs=res), open(HERE / name, "w"), indent=1)
    print(f"closed {qd}: {len(res)} runs in {sec} s")


def closed01():
    """the smallest dither that met the pre-set rule in `dither` (0.01 pu per tone)"""
    closed(0.01, "sil_sm_closed_q01.json")


def accuracy15():
    cfgs = [dict(NO_FAULT, SIL_EST="sm", HARNESS_SCR=s, SIL_QDITHER=QD, SIL_SEED=k) for s in (1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0) for k in (1, 2, 3, 4, 5)]
    res, sec = R.run_many(cfgs)
    rows = [dict(summarize(r), n_clip=r["sm"]["end"]["n_clip"], vmax_pre=r["sm"]["vmax_pre_pu"]) for r in res]
    json.dump(dict(what="set-membership estimator at the DEFAULT V full scale 1.5 pu: clipped windows are dropped", q_dither_pu=QD,
                   seconds=sec, rows=rows, runs=res), open(HERE / "sil_sm_accuracy_fs15.json", "w"), indent=1)
    for x in rows:
        print(x)


def closed15():
    cfgs = [dict(SIL_EST="sm", HARNESS_SCR=s, HARNESS_VF=v, HARNESS_TF=tf, SIL_MODE=m, SIL_SEED=1, SIL_QDITHER=QD)
            for s in R.SCRS for v in R.VFS for tf in R.TFS for m in R.MODES]
    res, sec = R.run_many(cfgs)
    json.dump(dict(what="closed loop fault sweep, SIL_EST=sm, default V full scale 1.5 pu", SCR=R.SCRS, VF=R.VFS, TF=R.TFS, modes=R.MODES,
                   q_dither_pu=QD, seconds=sec, retries=R.RETRIES, runs=res), open(HERE / "sil_sm_closed_fs15.json", "w"), indent=1)
    print(f"closed15: {len(res)} runs in {sec} s")


def rls35acc():
    cfgs = [dict(NO_FAULT, **FSV, HARNESS_SCR=s, SIL_SEED=k) for s in (1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0) for k in (1, 2, 3, 4, 5)]
    res, sec = R.run_many(cfgs)
    json.dump(dict(what="old RLS estimator (SIL_EST unset, 0.1 pu at 3 Hz) at V full scale 3.5 pu, no fault", seconds=sec, runs=res),
              open(HERE / "sil_rls_accuracy_fs35.json", "w"), indent=1)
    print(f"rls35acc: {len(res)} runs in {sec} s")


def rls35closed():
    cfgs = [dict(**FSV, HARNESS_SCR=s, HARNESS_VF=v, HARNESS_TF=tf, SIL_MODE=m, SIL_SEED=1)
            for s in R.SCRS for v in R.VFS for tf in R.TFS for m in R.MODES]
    res, sec = R.run_many(cfgs)
    json.dump(dict(what="closed loop fault sweep, old RLS estimator at V full scale 3.5 pu", SCR=R.SCRS, VF=R.VFS, TF=R.TFS, modes=R.MODES,
                   seconds=sec, retries=R.RETRIES, runs=res), open(HERE / "sil_rls_closed_fs35.json", "w"), indent=1)
    print(f"rls35closed: {len(res)} runs in {sec} s")


def timing():
    res = []
    for rep in range(3):
        for scr in (1.5, 3.0, 10.0):
            r = R.run_one(dict(**SM, HARNESS_SCR=scr, HARNESS_VF=0.0, HARNESS_TF=0.3, SIL_MODE="guarded", SIL_SEED=1, SIL_RT=1,
                               SIL_TIME_CALLS=1, SIL_QDITHER=QD))
            r["rep"] = rep
            res.append(r)
    rows = [dict(rep=r["rep"], SCR=r["SCR"], tsc_hz=r["timing"]["tsc_hz"], tsc_pair_p50=r["timing"]["tsc_pair_cycles_p50"], **r["sm"]["update_tsc"])
            for r in res]
    json.dump(dict(what="sm_update per call, rdtsc between lfences (includes the timer pair), serial, HIGH_PRIORITY_CLASS + "
                        "TIME_CRITICAL, pinned; x86 laptop under Windows, not a DSP", retries=R.RETRIES, rows=rows, runs=res),
              open(HERE / "sil_sm_timing.json", "w"), indent=1)
    for x in rows:
        print(x)


def bench():
    """bench_sm.c: per-update cycles outside the SIL, -O2 and -Os, 3 runs each, serial"""
    B = HERE / "build"
    gcc = r"C:\msys64\ucrt64\bin\gcc.exe"
    res = []
    for opt in ("-O2", "-Os"):
        exe = B / f"bench_sm{opt}.exe"
        subprocess.run([gcc, "-std=c99", opt, "-Wall", f"-I{HERE}", "-o", str(exe), str(HERE / "bench_sm.c"), str(HERE / "sil_est_sm.c"), "-lm"], check=True)
        for rep in range(3):
            lines = subprocess.run([str(exe)], capture_output=True, text=True, check=True).stdout.strip().splitlines()
            r = json.loads(lines[0]); r["close_sorted"] = json.loads(lines[1])["close_sorted"]
            r["opt"] = opt; r["rep"] = rep
            res.append(r)
            print(opt, rep, r["normal"], r["window_close"], r["est"])
    json.dump(dict(what="sm_update per call, x86 laptop under Windows (not a DSP), synthetic signals", runs=res),
              open(HERE / "sil_sm_bench.json", "w"), indent=1)


def _sections(objdump, path):
    txt = subprocess.run([objdump, "-h", str(path)], capture_output=True, text=True, check=True).stdout
    secs = {}
    for line in txt.splitlines():
        p = line.split()
        if len(p) >= 3 and p[0].isdigit():
            secs[p[1]] = int(p[2], 16)
    return secs


def footprint():
    B = HERE / "build"
    bin_ = pathlib.Path(r"C:\msys64\ucrt64\bin")
    out = dict(x86={}, arm={})
    # sizeof of the state, from the compiler itself (x86-64 and ARM via a static assert probe)
    probe = B / "sm_sizeof.c"
    probe.write_text('#include "sil_est_sm.h"\n#include <stdio.h>\nint main(void){printf("%u %u\\n",(unsigned)sizeof(sil_est_sm),(unsigned)sizeof(sm_diag));return 0;}\n')
    subprocess.run([str(bin_ / "gcc.exe"), "-std=c99", f"-I{HERE}", "-o", str(B / "sm_sizeof.exe"), str(probe)], check=True)
    so = subprocess.run([str(B / "sm_sizeof.exe")], capture_output=True, text=True, check=True).stdout.split()
    out["x86"]["sizeof_state"] = int(so[0]); out["x86"]["sizeof_diag"] = int(so[1])
    for name in ("sil_est_sm.o", "sil_est_sm_Os.o", "steadfast_guard_openibr.o", "steadfast_guard_openibr_Os.o"):
        secs = _sections(str(bin_ / "objdump.exe"), B / name)
        out["x86"][name] = dict(code_bytes=secs.get(".text", 0), rdata_bytes=secs.get(".rdata", 0),
                                rw_bytes=secs.get(".data", 0) + secs.get(".bss", 0), sections=secs)
    arm = bin_ / "arm-none-eabi-gcc.exe"
    if not arm.exists():
        out["arm"] = "arm-none-eabi-gcc not available"
    else:
        out["arm"]["compiler"] = subprocess.run([str(arm), "--version"], capture_output=True, text=True).stdout.splitlines()[0]
        G = B / "guard_openibr"
        targets = {"cortex-m7": ["-mcpu=cortex-m7", "-mfpu=fpv5-d16", "-mfloat-abi=hard", "-mthumb"],
                   "cortex-m4f": ["-mcpu=cortex-m4", "-mfpu=fpv4-sp-d16", "-mfloat-abi=hard", "-mthumb"]}
        for tname, flags in targets.items():
            for src, tag in ((HERE / "sil_est_sm.c", "est_sm"), (G / "steadfast_guard.c", "guard")):
                for opt in ("-Os", "-O2"):
                    o = B / f"arm_{tname}_{tag}{opt}.o"
                    cmd = [str(arm), "-std=c99", opt, "-Wall", "-ffunction-sections", "-fdata-sections", *flags,
                           f"-I{HERE}", f"-I{G}", "-c", "-o", str(o), str(src)]
                    subprocess.run(cmd, check=True)
                    sz = subprocess.run([str(bin_ / "arm-none-eabi-size.exe"), "-A", str(o)], capture_output=True, text=True, check=True).stdout
                    secs = {}
                    for line in sz.splitlines():
                        p = line.split()
                        if len(p) >= 2 and p[0].startswith(".") and p[1].isdigit():
                            secs[p[0]] = int(p[1])
                    code = sum(v for k, v in secs.items() if k.startswith(".text"))
                    ro = sum(v for k, v in secs.items() if k.startswith(".rodata"))
                    rw = sum(v for k, v in secs.items() if k.startswith(".data") or k.startswith(".bss"))
                    # library calls the object needs (soft double on M4F, libm)
                    nm = subprocess.run([str(bin_ / "arm-none-eabi-nm.exe"), "-u", str(o)], capture_output=True, text=True, check=True).stdout.split()
                    und = sorted(x for x in nm if x not in ("U",))
                    out["arm"][f"{tname} {tag} {opt}"] = dict(flags=" ".join([opt] + flags), code_bytes=code, rodata_bytes=ro, rw_bytes=rw,
                                                              undefined_symbols=und)
        # stack use per function (gcc -fstack-usage), Cortex-M7 -Os and x86-64 -O2
        su = {}
        for tag, cc, fl in (("cortex-m7 -Os", str(arm), ["-Os", "-mcpu=cortex-m7", "-mfpu=fpv5-d16", "-mfloat-abi=hard", "-mthumb"]),
                            ("x86-64 -O2", str(bin_ / "gcc.exe"), ["-O2"])):
            o = B / ("su_" + tag.replace(" ", "_") + ".o")
            subprocess.run([cc, "-std=c99", *fl, "-fstack-usage", f"-I{HERE}", "-c", "-o", str(o), str(HERE / "sil_est_sm.c")], check=True)
            rows = {}
            for line in open(o.with_suffix(".su")):
                p = line.strip().split("\t")
                rows[p[0].split(":")[-1]] = dict(bytes=int(p[1]), kind=p[2])
            su[tag] = rows
        out["stack_usage"] = su
        # state size on ARM: compile the probe struct into an object and read the symbol size
        pr = B / "sm_sizeof_arm.c"
        pr.write_text('#include "sil_est_sm.h"\nsil_est_sm sm_state_probe;\nsm_diag sm_diag_probe;\n')
        o = B / "sm_sizeof_arm.o"
        subprocess.run([str(arm), "-std=c99", "-mcpu=cortex-m7", "-mfpu=fpv5-d16", "-mfloat-abi=hard", "-mthumb", "-fno-common", f"-I{HERE}", "-c", "-o", str(o), str(pr)], check=True)
        nm = subprocess.run([str(bin_ / "arm-none-eabi-nm.exe"), "-S", str(o)], capture_output=True, text=True, check=True).stdout
        for line in nm.splitlines():
            p = line.split()
            if len(p) == 4:
                out["arm"][f"sizeof {p[3]}"] = int(p[1], 16)
        out["arm"]["cycle_simulator"] = "none available here: no cycle counts are reported"
    json.dump(dict(what="footprint of the set-membership estimator and the guard", objects=out), open(HERE / "sil_sm_footprint.json", "w"), indent=1)
    print(json.dumps(out, indent=1)[:3000])


if __name__ == "__main__":
    {"regress": regress, "dither": dither, "modelcheck": modelcheck, "accuracy": accuracy, "closed": closed,
     "timing": timing, "footprint": footprint, "accuracy15": accuracy15, "closed15": closed15, "rls35acc": rls35acc,
     "rls35closed": rls35closed, "closed01": closed01, "bench": bench}[sys.argv[1]]()
