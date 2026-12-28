"""Writes RESULT_PIL.md (repo root) from adapters/pil/pil_result.json. No number is typed here."""
import json, pathlib

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[1]


def c(n): return f"{int(n):,}"


def main():
    R = json.loads((HERE / "pil_result.json").read_text(encoding="utf-8"))
    I, Z, K, inp = R["identity"], R["size"], R["counts"], R["inputs"]
    cmp_ = {k: v for k, v in I.items() if "records" in v}
    n_id = sum(v["identical"] for v in cmp_.values())
    sr = inp["sil_records"]
    L = []; w = L.append
    w("# Processor in the loop: the guard and the estimator on an emulated Cortex-M\n")
    w("Emulated Cortex-M under QEMU, not hardware; a hardware test is planned. Code: `adapters/pil/` (harness "
      "`pil_harness.c`, `startup.c`, `pil.ld`, `build.sh`, `gen_inputs.py`, `run_pil.py`, this file `make_result.py`). "
      "Every number below is read from `adapters/pil/pil_result.json`, written by `run_pil.py`.\n")
    w("## Short version\n")
    gid = sum(v["identical"] or bool(v["detail"] and v["detail"]["guard_identical"]) for v in cmp_.values())
    sil = {k: v for k, v in cmp_.items() if k.startswith("sil ")}
    det = [v["detail"] for v in sil.values() if v["detail"]]
    Lm = R["libm_check"]
    w(f"- **Guard: byte-identical to the x86-64 build in {gid} of {len(cmp_)} target and optimisation pairs** "
      f"(Cortex-M4F and Cortex-M7, -Os and -O2; the SIL build's guard calls and the repo guard's calls).")
    if det:
        w(f"- **Estimator: byte-identical over whole runs in {sum(v['identical'] for v in sil.values())} of {len(sil)} pairs.** "
          f"It calls sin, cos, exp and log, and newlib (Cortex-M) and the Windows C runtime (x86-64) round some of them "
          f"differently in the last bit: on {c(Lm['n'])} seeded arguments, sin differs in {Lm['sin']}, cos in {Lm['cos']}, "
          f"exp in {Lm['exp']}, log in {Lm['log']}. The first differing sample is "
          f"{min(d['est_first_diff']['seconds_into_run'] for d in det):.2f} s into a run; after that the SCR bounds and "
          f"point estimate differ by at most a relative {max(max(d['est_max_rel_diff']) for d in det):.1e}, and the "
          f"integer outputs (ready, vertex count, equation count) agree in {sum(d['est_int_outputs_identical'] for d in det)} "
          f"of {len(det)} pairs. The guard calls in that input are the x86 run's, so the replay does not show whether "
          f"the guard would decide differently on the emulated estimator's interval.")
    w(f"- SIL inputs: {sr['init']} OpenIBR SIL runs (`sil_host.exe` with `SIL_PILLOG`), {c(sr['estimator_samples'])} "
      f"estimator samples and {sr['guard_calls']} guard calls, replayed through `sil_est_sm.c` and the guard build the "
      f"SIL links (OpenIBR tables, `hf_guard_admit_snap`). Guard inputs: {c(inp['repo']['recorded_calls'])} calls "
      f"rebuilt from the EMT3 closed-loop runs and {c(inp['repo']['sweep_calls'])} seeded random calls to every entry "
      f"point of `guard/steadfast_guard.c`.")
    g4, g7 = Z["guard_repo m4 -Os"], Z["guard_repo m7 -Os"]; e4, e7 = Z["est_sm m4 -Os"], Z["est_sm m7 -Os"]
    w(f"- Size (arm-none-eabi-size, object alone, -Os): repo guard {c(g4['flash'])} bytes of flash on the M4F "
      f"({c(g4['text'])} code, {c(g4['rodata'])} tables), {c(g7['flash'])} on the M7, {c(g4['ram'])} bytes of RAM; "
      f"set-membership estimator {c(e4['flash'])} / {c(e7['flash'])} bytes of flash, {c(e4['ram'])} bytes of static RAM "
      f"(its state is the caller's struct).")
    s4, s7 = K["sil m4 -Os"]["sm_update"], K["sil m7 -Os"]["sm_update"]
    r4 = K["guard m4 -Os"]["per_call"]
    w(f"- Instructions executed (QEMU instruction trace, not cycles), -Os: `sm_update` median {c(s4['p50'])} on the "
      f"M4F (doubles in software) and {c(s7['p50'])} on the M7, at most {c(s4['max'])} / {c(s7['max'])}; "
      f"`hf_guard_admit_range` median {c(r4['hf_guard_admit_range']['p50'])}, `hf_guard_derate` median "
      f"{c(r4['hf_guard_derate']['p50'])} (at most {c(r4['hf_guard_derate']['max'])}) on the M4F.")
    w(f"- QEMU ({R['qemu']}) is not cycle-accurate. No cycle count and no timing claim is made here.\n")
    w("## Setup\n")
    w("| piece | what |\n|---|---|")
    w(f"| compilers | {R['arm_gcc']}; x86-64: {R['x86_gcc']} |")
    w(f"| flags | `{R['flags']['common']}`; M4F `{R['flags']['m4']}`; M7 `{R['flags']['m7']}`; -Os and -O2 |")
    w("| targets | QEMU `mps2-an386` (Cortex-M4F) and `mps2-an500` (Cortex-M7), code at 0x0, data at 0x20000000, "
      "newlib with semihosting file I/O (`--specs=rdimon.specs`, own startup) |")
    w("| SIL build | `adapters/openibr/sil/build/guard_openibr/steadfast_guard.c` (byte copy of the repo guard) with "
      "`-DHF_GUARD_CORE_ONLY` and the OpenIBR tables, plus `adapters/openibr/sil/sil_est_sm.c` |")
    w("| repo build | `guard/steadfast_guard.c` with the repo tables, all entry points |")
    w("| comparison | the harness writes every result struct (and the estimator's interval, readiness, vertex and "
      "equation counts after every sample, and its whole state at the end); files compared byte for byte |\n")
    w("## Bit identity\n")
    w("| build | target | records | output bytes | identical to x86-64 | QEMU seconds |\n|---|---|---|---|---|---|")
    for k, v in cmp_.items():
        kind, t, opt = k.split()
        d = v["detail"]
        verdict = "yes" if v["identical"] else (f"no: guard {'identical' if d['guard_identical'] else 'DIFFERENT'}, "
                                                f"{c(d['est_samples_differing'])} of {c(d['est_samples'])} estimator samples differ, "
                                                f"max relative {max(d['est_max_rel_diff']):.1e}" if d else f"no ({v['differing_words']} words)")
        w(f"| {kind} | {t} {opt} | {c(v['records'])} | {c(v['out_bytes'])} | {verdict} | {v['qemu_seconds']} |")
    for k, v in I.items():
        if "records" not in v:
            w(f"\n{k}: {'identical' if v['identical'] else 'different'}.")
    w("\n## Size\n")
    w("| object | target | flags | code (.text) | tables (.rodata) | .data | .bss | flash | RAM |\n|---|---|---|---|---|---|---|---|---|")
    for k, v in Z.items():
        obj, t, opt = k.split()
        w(f"| {v['what']} | {v['target']} | {opt} | {c(v['text'])} | {c(v['rodata'])} | {v['data']} | {v['bss']} | {c(v['flash'])} | {c(v['ram'])} |")
    w("\nLibrary calls left undefined in the objects (resolved from libgcc / libm at link time): "
      + "; ".join(f"{k}: {', '.join(v['undefined']) or 'none'}" for k, v in Z.items() if k.endswith("-Os")) + ".\n")
    w("## Instructions executed per call\n")
    sub = K["subset"]
    w(f"Counted from QEMU's exec trace with one instruction per translation block, filtered to the harness, guard, "
      f"estimator, libgcc and libm code. Guard: every {sub['guard_every']}th call of the guard inputs "
      f"({sub['guard_calls']} calls). Estimator: {c(sub['est_slice'])} consecutive samples of SIL run {sub['est_run']}, "
      f"starting {c(sub['est_samples_after_first_ok'])} samples after the estimator starts, loaded with the exact state "
      f"the x86 replay had there, so the slice contains window closes; plus that run's {sub['guard_calls_sil']} guard "
      f"calls. Counts include a few instructions of argument set-up; the empty marker pair is subtracted. "
      f"Filter check (M4F -Os, filtered against unfiltered trace): guard "
      f"{'equal' if K['filter_check_m4_Os']['guard']['equal'] else 'DIFFERENT'} on {K['filter_check_m4_Os']['guard']['calls']} calls, "
      f"estimator {'equal' if K['filter_check_m4_Os']['estimator']['equal'] else 'DIFFERENT'} on {K['filter_check_m4_Os']['estimator']['calls']} samples.\n")
    w("| call | target | n | min | median | p99 | max | mean |\n|---|---|---|---|---|---|---|---|")
    for k, v in K.items():
        if not k.startswith(("guard ", "sil ")): continue
        kind, t, opt = k.split()
        rows = v["per_call"].items() if kind == "guard" else [("sm_update", v["sm_update"]), ("hf_guard_admit_snap (SIL build)", v["hf_guard_admit_snap"])]
        for fn, s in rows:
            w(f"| `{fn}` | {v['target']} {opt} | {s['n']} | {c(s['min'])} | {c(s['p50'])} | {c(s['p99'])} | {c(s['max'])} | {s['mean']} |")
    w("\n## Limits\n")
    w("- Emulated, not hardware. QEMU runs the instruction set of the Cortex-M4F and Cortex-M7; it does not model "
      "pipelines, caches, flash wait states or bus timing, so it is not cycle-accurate. Instruction counts are not "
      "cycle counts, and no time per call on a real microcontroller is claimed. A hardware test is planned.")
    w("- Bit identity of the guard is shown for these inputs, these compilers and these flags (floating-point "
      "contraction off). The estimator is not bit-identical because the two math libraries round differently; linking "
      "the same libm on both sides, or a correctly rounded one, was not tried.")
    w("- The guard inputs of the repo build are EMT3 decisions rebuilt from the result files and a seeded random sweep, "
      "not a log of a live loop; the SIL build's inputs are a log of live SIL runs.")
    w("- The estimator's instruction counts come from a slice of one run, started from the logged state; the guard's "
      "from every eighth call. The largest counts are the largest seen in those subsets, not a proved worst case.")
    w("- Only the supervisory code runs on the emulated core. The plant and OpenIBR's controller stay on x86 in the SIL; "
      "this is not a closed loop through the emulated microcontroller.\n")
    w("## Reproduce\n")
    w("```\nsh adapters/openibr/sil/build.sh      # SIL host (with SIL_PILLOG) and the OpenIBR guard copy\n"
      "sh adapters/pil/build.sh              # x86-64, Cortex-M4F and Cortex-M7 builds\n"
      "python adapters/pil/gen_inputs.py     # records the SIL runs and writes the guard inputs\n"
            "python adapters/pil/run_pil.py        # QEMU (xPack QEMU Arm, QEMU_ARM=path) -> adapters/pil/pil_result.json\n"
      "python adapters/pil/make_result.py    # this file\n```")
    out = "\n".join(L) + "\n"
    assert "\u2014" not in out
    (REPO / "RESULT_PIL.md").write_text(out, encoding="utf-8")
    # README section between the PIL markers: the short version and the commands, from the same numbers
    sv = out.split("## Short version\n", 1)[1].split("\n## ", 1)[0].strip()
    rp = out.split("## Reproduce\n", 1)[1].strip()
    block = ("<!-- PIL -->\n## Processor in the loop on an emulated Cortex-M (`adapters/pil/`)\n\n"
             "Emulated, not hardware; a hardware test is planned. Written by `adapters/pil/make_result.py` from "
             "`adapters/pil/pil_result.json`; full tables in `RESULT_PIL.md`.\n\n" + sv + "\n\n" + rp + "\n<!-- /PIL -->")
    rd = (REPO / "README.md").read_text(encoding="utf-8")
    a, b = rd.index("<!-- PIL -->"), rd.index("<!-- /PIL -->") + len("<!-- /PIL -->")
    (REPO / "README.md").write_text(rd[:a] + block + rd[b:], encoding="utf-8")
    print("wrote RESULT_PIL.md and the README PIL section")


if __name__ == "__main__":
    main()
