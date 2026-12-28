"""Processor-in-the-loop check: the guard and the set-membership estimator on an emulated Cortex-M (QEMU), against the
x86-64 build of the same source, on recorded inputs.

  sh adapters/pil/build.sh && python adapters/pil/gen_inputs.py && python adapters/pil/run_pil.py

1. Bit identity. Every input (adapters/pil/gen_inputs.py) is replayed through the x86-64 build and through the
   Cortex-M4 (QEMU mps2-an386) and Cortex-M7 (QEMU mps2-an500) builds, at -O2 and -Os. The output files are compared
   byte for byte.
2. Size. arm-none-eabi-size of the guard and estimator objects alone (flash = text + rodata + data, RAM = data + bss).
3. Instruction counts. QEMU is run with one instruction per translation block and its exec trace (-d exec,nochain),
   filtered (-dfilter) to the code of the harness, guard, estimator, libgcc and libm; the instructions between the
   pil_begin / pil_end markers around each call are counted, minus the empty calibration pair. These are executed
   instruction counts. QEMU is not cycle-accurate, so there are no cycle counts here. A count run takes a subset of the
   inputs (every k-th guard call; for the estimator a slice of consecutive samples around a window close, started from
   the exact state the x86 replay had there); a short unfiltered run checks that the filter drops no counted code.
Writes adapters/pil/pil_result.json. RESULT_PIL.md is written from it by make_result.py.
"""
import json, os, pathlib, re, struct, subprocess, sys, tempfile, time
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[1]
B = HERE / "build"
QEMU = pathlib.Path(os.environ.get("QEMU_ARM", r"C:\Users\sehaj\tools\xpack-qemu\xpack-qemu-arm-9.2.4-1\bin\qemu-system-arm.exe"))
BIN = pathlib.Path(r"C:\msys64\ucrt64\bin")
TARGETS = {"m4": ("mps2-an386", "cortex-m4", "Cortex-M4F (QEMU mps2-an386)"),
           "m7": ("mps2-an500", "cortex-m7", "Cortex-M7 (QEMU mps2-an500)")}
OPTS = ["Os", "O2"]
REC_SIZE = {1: 4 + 4 + 13 * 8, 2: 4 + 6 * 8 + 4, 3: 4 + 16}      # SIL log records, with the tag
OUT_SIZE = {1: 4, 2: 36, 3: 12}
REPO_REC = 4 + 36 + 4
REPO_OUT = 4 + 32
REPO_EVERY = 8          # count run: every 8th guard call of repo_in.bin
EST_SLICE = 600         # count run: consecutive estimator samples (around one window close)
COUNT_OPTS = ["Os"]     # instruction counts at -Os only (the size claims are -Os; -O2 is checked for bit identity)
EST_RUN = 2             # count run: which SIL run (index into inputs_meta.json, SCR 3)
SIL_GUARD_COUNT = 500   # count run: this many of that run's guard calls, evenly spaced


def qemu(target, elf, workdir, trace=None, dfilter=None):
    mach, cpu, _ = TARGETS[target]
    cmd = [str(QEMU), "-machine", mach, "-cpu", cpu, "-nographic", "-monitor", "none", "-serial", "none",
           "-semihosting-config", "enable=on,target=native", "-kernel", str(elf)]
    if trace:
        cmd += ["-accel", "tcg,one-insn-per-tb=on", "-d", "exec,nochain", "-D", str(trace)]
        if dfilter: cmd += ["-dfilter", dfilter]
    t0 = time.time()
    r = subprocess.run(cmd, cwd=workdir, capture_output=True, text=True, timeout=7200)
    assert r.returncode == 0 and "records" in r.stdout, (cmd, r.returncode, r.stdout[-300:], r.stderr[-300:])
    return r.stdout.strip(), time.time() - t0


def replay(exe_or_elf, data, target=None, **kw):
    """Run one build on `data`. Returns dict(out=..., est=..., state=...) (est and state only for the SIL build), msg, sec."""
    with tempfile.TemporaryDirectory(dir=B) as td:
        td = pathlib.Path(td); (td / "pil_in.bin").write_bytes(data)
        if target is None:
            r = subprocess.run([str(exe_or_elf)], cwd=td, capture_output=True, text=True,
                               env=dict(os.environ, PATH=str(BIN) + os.pathsep + os.environ["PATH"]))
            assert r.returncode == 0, r.stderr
            msg, sec = r.stdout.strip(), None
        else:
            msg, sec = qemu(target, exe_or_elf, td, **kw)
        files = {k: (td / f"pil_{k}.bin").read_bytes() for k in ("out", "est", "state") if (td / f"pil_{k}.bin").exists()}
    return files, msg, sec


EST = np.dtype([("lo", "<f8"), ("hi", "<f8"), ("hat", "<f8"), ("ready", "<i4"), ("nv", "<i4"), ("neq", "<i4"), ("run", "<i4")])


def sil_index(data):
    """Tag and byte offset of every record of a SIL log (small arrays, no copies of the records)."""
    tags, offs, i, n = [], [], 0, len(data)
    up = struct.unpack_from
    while i < n:
        t = up("<I", data, i)[0]; tags.append(t); offs.append(i); i += REC_SIZE[t]
    return np.array(tags, np.int8), np.array(offs, np.int64)


def est_arr(b):
    return np.frombuffer(b, EST)


# ---------------------------------------------------------------- 1. bit identity
def sil_detail(ref, out):
    """Where the SIL outputs differ: guard decisions (pil_out.bin), estimator outputs (pil_est.bin), final state."""
    ea, eb = est_arr(ref["est"]), est_arr(out["est"])
    fa = np.stack([ea["lo"], ea["hi"], ea["hat"]], 1); fb = np.stack([eb["lo"], eb["hi"], eb["hat"]], 1)
    ia = np.stack([ea["ready"], ea["nv"], ea["neq"]], 1); ib = np.stack([eb["ready"], eb["nv"], eb["neq"]], 1)
    dif = np.where((fa != fb).any(axis=1) | (ia != ib).any(axis=1))[0]
    run = ea["run"]; start = {int(r): int(np.argmax(run == r)) for r in np.unique(run)}
    fl = np.abs(fa - fb); rel = fl / np.maximum(np.abs(fa), 1e-300)
    first = int(dif[0]) if dif.size else None
    fd = None if first is None else dict(run=int(run[first]), sample=first - start[int(run[first])],
                                         seconds_into_run=round((first - start[int(run[first])]) * 50e-6, 4))
    return dict(guard_identical=ref["out"] == out["out"], est_samples=int(len(ea)), est_samples_differing=int(dif.size),
                est_first_diff=fd, est_int_outputs_identical=bool((ia == ib).all()),
                est_max_abs_diff=[float(x) for x in fl.max(axis=0)], est_max_rel_diff=[float(x) for x in rel.max(axis=0)],
                runs_with_diff=sorted({int(x) for x in run[dif]}), final_state_identical=ref["state"] == out["state"])


def identity(sil_in, repo_in):
    res = {}
    for kind, data in (("sil", sil_in), ("repo", repo_in)):
        refs = {}
        for opt in OPTS:
            ref, msg, _ = replay(B / f"pil_{kind}_x86_{opt}.exe", data); refs[opt] = ref
            for t in TARGETS:
                pc = B / f"pair_{kind}_{t}_{opt}.json"          # each pair is cached, so a killed run resumes
                if pc.exists() and "--force" not in sys.argv:
                    res[f"{kind} {t} -{opt}"] = json.loads(pc.read_text(encoding="utf-8")); print("cached", pc.name, flush=True); continue
                out, msg_t, sec = replay(B / f"pil_{kind}_{t}_{opt}.elf", data, target=t)
                same = out == ref
                r = dict(records=int(re.search(r"(\d+) records", msg_t).group(1)),
                         x86_records=int(re.search(r"(\d+) records", msg).group(1)),
                         out_bytes=sum(len(v) for v in out.values()), identical=same,
                         detail=sil_detail(ref, out) if kind == "sil" else None, qemu_seconds=round(sec, 1))
                res[f"{kind} {t} -{opt}"] = r
                pc.write_text(json.dumps(r), encoding="utf-8")
                print(kind, t, opt, "identical" if same else "DIFFERENT", f"{sec:.1f} s", flush=True)
        res[f"{kind} x86 -O2 vs -Os"] = dict(identical=refs["O2"] == refs["Os"])
    return res


def libm_check():
    """sin, cos, exp, log on the same seeded doubles: x86-64 (Windows UCRT) against newlib on the emulated M7.
    Returns how many results differ, per function (libm_check.c)."""
    xs = np.random.default_rng(1).uniform(-50, 50, 20000).astype("<f8").tobytes()
    a, _, _ = replay(B / "libm_x86.exe", xs)
    b_, _, _ = replay(B / "libm_m7.elf", xs, target="m7")
    A = np.frombuffer(a["out"], "<f8").reshape(-1, 4); Bm = np.frombuffer(b_["out"], "<f8").reshape(-1, 4)
    return {f: int((A[:, i] != Bm[:, i]).sum()) for i, f in enumerate(["sin", "cos", "exp", "log"])} | dict(n=int(len(A)))


# ---------------------------------------------------------------- 2. size
def sizes():
    out = {}
    for t in TARGETS:
        for opt in OPTS:
            for obj, label in (("guard_repo", "guard (repo source, all entry points, repo tables)"),
                               ("guard_openibr", "guard (SIL build: core only, OpenIBR tables)"),
                               ("est_sm", "set-membership estimator")):
                o = B / f"{obj}_{t}_{opt}.o"
                sec = {}
                for line in subprocess.run([str(BIN / "arm-none-eabi-size.exe"), "-A", str(o)], capture_output=True,
                                           text=True, check=True).stdout.splitlines():
                    p = line.split()
                    if len(p) >= 2 and p[1].isdigit(): sec[p[0]] = int(p[1])
                text = sum(v for k, v in sec.items() if k.startswith(".text"))
                rod = sum(v for k, v in sec.items() if k.startswith(".rodata"))
                data = sum(v for k, v in sec.items() if k.startswith(".data"))
                bss = sum(v for k, v in sec.items() if k.startswith(".bss"))
                und = subprocess.run([str(BIN / "arm-none-eabi-nm.exe"), "-u", str(o)], capture_output=True, text=True,
                                     check=True).stdout.split()
                out[f"{obj} {t} -{opt}"] = dict(what=label, target=TARGETS[t][2], text=text, rodata=rod, data=data, bss=bss,
                                                flash=text + rod + data, ram=data + bss,
                                                undefined=sorted(x for x in und if x != "U"))
    return out


# ---------------------------------------------------------------- 3. instruction counts
def text_ranges(mapfile):
    """Address ranges of every .text input section that is not newlib stdio / semihosting / startup."""
    t = mapfile.read_text(encoding="utf-8", errors="replace")
    t = t[t.index("Linker script and memory map"):]
    keep, drop = [], []
    for m in re.finditer(r"^ (\.text\S*)\s+0x([0-9a-f]+)\s+0x([0-9a-f]+)\s+(\S[^\n]*)$", t, re.M):
        a, n, src = int(m.group(2), 16), int(m.group(3), 16), m.group(4)
        if n == 0: continue
        lib_c = re.search(r"lib(c|rdimon|g|nosys)\.a\((lib\w+_a-)?([\w.-]+)\.o\)", src)
        own = "startup" in src
        mem = lib_c and lib_c.group(3).split("-")[-1] in ("memcpy", "memset", "memmove", "memcpy-stub", "memset-stub")
        (drop if (own or (lib_c and not mem)) else keep).append((a, n, src))
    # merge adjacent kept ranges
    keep.sort(); rng = []
    for a, n, _ in keep:
        if rng and a <= rng[-1][1] + 8: rng[-1][1] = max(rng[-1][1], a + n)
        else: rng.append([a, a + n])
    return rng, len(keep), len(drop)


def marker_addrs(elf):
    nm = subprocess.run([str(BIN / "arm-none-eabi-nm.exe"), str(elf)], capture_output=True, text=True, check=True).stdout
    a = {p[2]: int(p[0], 16) & ~1 for p in (l.split() for l in nm.splitlines()) if len(p) == 3}
    return a["pil_begin"], a["pil_end"]


def count_trace(trace, elf):
    beg, end = marker_addrs(elf)
    counts, n, inside = [], 0, False
    pat = re.compile(rb"\[[0-9a-f]+/([0-9a-f]+)/")
    with open(trace, "rb") as f:
        for line in f:
            m = pat.search(line)
            if not m: continue
            pc = int(m.group(1), 16)
            if pc == beg:
                inside, n = True, 0
            elif pc == end:
                if inside: counts.append(n)
                inside = False
            elif inside:
                n += 1
    return counts


def count_run(target, elf, data, filtered=True):
    rng, nk, nd = text_ranges(elf.with_suffix(".map"))
    df = ",".join(f"0x{a:x}..0x{b - 1:x}" for a, b in rng) if filtered else None
    with tempfile.TemporaryDirectory(dir=B) as td:
        (pathlib.Path(td) / "pil_in.bin").write_bytes(data)
        tr = pathlib.Path(td) / "exec.log"
        msg, sec = qemu(target, elf, td, trace=tr, dfilter=df)
        c = count_trace(tr, elf)
    cal = c[0]
    return [x - cal for x in c[1:]], cal, sec


def stats(v):
    v = np.array(v)
    return dict(n=int(v.size), min=int(v.min()), p50=int(np.median(v)), p99=int(np.percentile(v, 99)), max=int(v.max()),
                mean=round(float(v.mean()), 1))


def counts(sil_in, repo_in):
    res = {}
    recs = [repo_in[i:i + REPO_REC] for i in range(0, len(repo_in), REPO_REC)]
    sub = recs[::REPO_EVERY]
    fns = [struct.unpack_from("<I", r)[0] for r in sub]
    names = {1: "hf_guard_admit", 2: "hf_guard_admit_range", 3: "hf_guard_derate", 4: "hf_guard_admit_snap",
             5: "hf_guard_admit_joint", 6: "hf_guard_current_limit", 7: "hf_guard_admit_fault", 8: "hf_guard_admit_fleet"}
    # estimator slice: SIL run EST_RUN, around its first window close 2 s after the estimator starts
    tags, offs = sil_index(sil_in)
    starts = list(np.where(tags == 1)[0]) + [len(tags)]
    a, b = starts[EST_RUN], starts[EST_RUN + 1]
    r0 = int(offs[a]); r1 = int(offs[b]) if b < len(tags) else len(sil_in)
    run = sil_in[r0:r1]; rt, ro = tags[a:b], offs[a:b] - r0
    so = ro[rt == 2]; go = ro[rt == 3]
    u8 = np.frombuffer(run, np.uint8)
    ok = u8[so + 52] == 1
    first_ok = int(np.argmax(ok))
    ref, _, _ = replay(B / "pil_sil_x86_O2.exe", run)
    neq = est_arr(ref["est"])["neq"]
    closes = [k for k in range(first_ok + 40000, len(neq)) if neq[k] != neq[k - 1]]
    k0 = closes[0] - EST_SLICE // 2
    cut = int(so[k0])
    st, _, _ = replay(B / "pil_sil_x86_O2.exe", run[:cut] + struct.pack("<I", 5))
    sz = struct.unpack_from("<I", st["state"], 0)[0]; state = st["state"][4:4 + sz]
    slice_b = b"".join(run[int(o):int(o) + REC_SIZE[2]] for o in so[k0:k0 + EST_SLICE])
    gsel = go[::max(1, len(go) // SIL_GUARD_COUNT)][:SIL_GUARD_COUNT]
    guard_b = b"".join(run[int(o):int(o) + REC_SIZE[3]] for o in gsel)
    # no sm_init record: the loaded state already holds the configuration, and sm_init on a core without a double
    # FPU runs long enough (its window and leakage set-up) to swamp the trace
    head = struct.pack("<I", 4) + struct.pack("<I", sz) + state
    sil_count_in = head + slice_b + guard_b
    n_close = int(sum(1 for k in range(k0, k0 + EST_SLICE) if neq[k] != neq[k - 1]))
    for t in TARGETS:
        for opt in COUNT_OPTS:
            cc = B / f"count_{t}_{opt}.json"
            if cc.exists() and "--force" not in sys.argv:
                res.update(json.loads(cc.read_text(encoding="utf-8"))); print("cached", cc.name, flush=True); continue
            elf = B / f"pil_repo_{t}_{opt}.elf"
            c, cal, sec = count_run(t, elf, b"".join(sub))
            assert len(c) == len(sub)
            by = {}
            for f, x in zip(fns, c): by.setdefault(names[f], []).append(x)
            g = dict(target=TARGETS[t][2], calibration=cal, seconds=round(sec, 1), per_call={k: stats(v) for k, v in sorted(by.items())})
            elf = B / f"pil_sil_{t}_{opt}.elf"
            c, cal, sec = count_run(t, elf, sil_count_in)
            ce, cg = c[:EST_SLICE], c[EST_SLICE:]
            assert len(cg) == len(gsel), (len(cg), len(gsel))
            si = dict(target=TARGETS[t][2], calibration=cal, seconds=round(sec, 1), sm_update=stats(ce),
                      sm_update_window_closes=n_close, hf_guard_admit_snap=stats(cg))
            part = {f"guard {t} -{opt}": g, f"sil {t} -{opt}": si}
            cc.write_text(json.dumps(part), encoding="utf-8"); res.update(part)
            print("counts", t, opt, g["per_call"].get("hf_guard_admit_range"), si["sm_update"], flush=True)
    chk = {}
    small = b"".join(sub[:40])
    x, _, _ = count_run("m4", B / "pil_repo_m4_Os.elf", small, True); y, _, _ = count_run("m4", B / "pil_repo_m4_Os.elf", small, False)
    chk["guard"] = dict(calls=len(x), equal=x == y)
    small = head + slice_b[:300 * REC_SIZE[2]]
    x, _, _ = count_run("m4", B / "pil_sil_m4_Os.elf", small, True); y, _, _ = count_run("m4", B / "pil_sil_m4_Os.elf", small, False)
    chk["estimator"] = dict(calls=len(x), equal=x == y)
    res["filter_check_m4_Os"] = chk
    res["subset"] = dict(guard_calls=len(sub), guard_every=REPO_EVERY, est_run=EST_RUN, est_slice=EST_SLICE,
                         est_first_sample=k0, est_samples_after_first_ok=k0 - first_ok, est_sample_dt_us=50,
                         guard_calls_sil=len(gsel), guard_calls_sil_run=int(len(go)))
    return res


def main():
    sil_in, repo_in = (B / "sil_in.bin").read_bytes(), (B / "repo_in.bin").read_bytes()
    meta = json.loads((B / "inputs_meta.json").read_text(encoding="utf-8"))
    tags, _ = sil_index(sil_in)
    ref, _, _ = replay(B / "pil_sil_x86_O2.exe", sil_in)
    ea = est_arr(ref["est"])
    res = dict(qemu=subprocess.run([str(QEMU), "--version"], capture_output=True, text=True).stdout.splitlines()[0],
               arm_gcc=(B / "arm_gcc_version.txt").read_text().strip(), x86_gcc=(B / "x86_gcc_version.txt").read_text().strip(),
               flags=dict(common="-std=c99 -ffp-contract=off", m4="-mcpu=cortex-m4 -mthumb -mfloat-abi=hard -mfpu=fpv4-sp-d16",
                          m7="-mcpu=cortex-m7 -mthumb -mfloat-abi=hard -mfpu=fpv5-d16"),
               inputs=dict(meta, sil_records=dict(init=int((tags == 1).sum()), estimator_samples=int((tags == 2).sum()),
                                                  guard_calls=int((tags == 3).sum())),
                           sil_estimator_ready_samples=int(ea["ready"].sum()), repo_calls=len(repo_in) // REPO_REC))
    del ref, ea
    for key, fn in (("identity", lambda: identity(sil_in, repo_in)), ("counts", lambda: counts(sil_in, repo_in))):
        res[key] = fn()
        if key == "identity": res["size"] = sizes(); res["libm_check"] = libm_check()
    (HERE / "pil_result.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    print("wrote adapters/pil/pil_result.json", flush=True)


if __name__ == "__main__":
    import traceback
    try:
        main()
    except BaseException:
        traceback.print_exc(); sys.stdout.flush(); raise
