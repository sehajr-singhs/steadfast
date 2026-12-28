"""Inputs for the PIL replay (adapters/pil/pil_harness.c). Writes into adapters/pil/build/ (gitignored).

repo_in.bin: records for the PIL_REPO build (u32 fn, float32 a[9], int32 k), two blocks:
  1. recorded: the guard calls of the EMT3 closed-loop runs of the generic architectures (droop, dVOC), rebuilt from
     the result files adapters/emt3/emt3_closed_{droop,dvoc}.json: for every steadfast and oracle run, admit_range over
     the SCR interval the run had at commit with the setting it used, and derate over the same interval (any (H, D)).
  2. sweep: seeded random calls to every entry point, inside and outside the tables (fixed seed, so it is the same
     input every time).
sil_in.bin: the SIL_PILLOG records of sil_host.exe runs (guard calls and every estimator sample), one run per SCR of
  the published closed-loop grid, guarded mode, set-membership estimator, 0 pu sag for 300 ms.
"""
import json, os, pathlib, struct, subprocess, sys
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[1]
B = HERE / "build"
SIL = REPO / "adapters" / "openibr" / "sil"
sys.path.insert(0, str(SIL))
import run_sil      # noqa: E402
import run_sil_sm   # noqa: E402

INF = float("inf")
FN = {"admit": 1, "admit_range": 2, "derate": 3, "admit_snap": 4, "admit_joint": 5, "current_limit": 6,
      "admit_fault": 7, "admit_fleet": 8}
N_SWEEP = 4000
SEED = 20261227
SIL_SCRS = run_sil.SCRS


def rec(fn, a, k=0):
    a = list(a) + [0.0] * (9 - len(a))
    return struct.pack("<I9fi", fn, *a, k)


def recorded():
    out = []
    for arch in ("droop", "dvoc"):
        src = REPO / "adapters" / "emt3" / f"emt3_closed_{arch}.json"
        for r in json.load(open(src, encoding="utf-8"))["runs"]:
            if r["policy"] not in ("steadfast", "oracle"):
                continue
            lo, hi = r["est"]["scr_lo"], r["est"]["scr_hi"]
            if r["policy"] == "oracle" or lo <= 0:
                lo = hi = r["scr_exact"]
            hi = INF if hi < 0 else hi
            d = r["decision"]
            out.append(rec(FN["admit_range"], [lo, hi, d["H"], d["D"], r["t_req"]]))
            out.append(rec(FN["derate"], [lo, hi, 1.0, -1.0, 0.0, r["t_req"]]))
    return out


def sweep():
    g = np.random.default_rng(SEED)
    out = []
    u = lambda a, b: float(g.uniform(a, b))
    for _ in range(N_SWEEP):
        fn = int(g.integers(1, 9))
        lo = u(1.0, 14.0); hi = INF if g.random() < 0.2 else lo * u(1.0, 2.5)
        H, D, t, p = u(0.3, 9.0), u(3.0, 45.0), u(0.02, 0.3), u(0.1, 1.1)
        if fn in (1, 4, 7, 8):
            a = [u(1.0, 14.0), u(0.0, 0.4), u(0.5, 6.0) if fn == 4 else H, u(0.5, 5.0) if fn == 4 else D, t, u(0.0, 3.0)]
            k = int(g.integers(0, 6)) if fn == 7 else (int(g.integers(0, 2)) if fn == 8 else 0)
        elif fn == 2:
            a, k = [lo, hi, H, D, t], 0
        elif fn == 3:
            a, k = [lo, hi, p, H if g.random() < 0.5 else -1.0, D, t], 0
        elif fn == 5:
            a, k = [lo, hi, p, H, D, t, u(0.0, 40.0), u(0.0, 8.0), u(0.0, 1.5)], 0
        else:
            a, k = [lo, hi, p, H, D, u(40.0, 130.0), t], 0
        out.append(rec(fn, a, k))
    return out


def sil_logs():
    blobs, cfgs = [], []
    for s in SIL_SCRS:
        cfg = dict(run_sil_sm.SM, HARNESS_SCR=s, HARNESS_VF=0.0, HARNESS_TF=0.3, SIL_MODE="guarded", SIL_SEED=1,
                   SIL_QDITHER=run_sil_sm.QD)
        p = B / f"sil_log_{s:g}.bin"
        r = run_sil.run_one(dict(cfg, SIL_PILLOG=str(p)))
        blobs.append(p.read_bytes()); cfgs.append(dict(cfg=cfg, used=r["used"], ride_through=r["emt"]["ride_through"]))
        p.unlink()
    return blobs, cfgs


def main():
    B.mkdir(exist_ok=True)
    a, s = recorded(), sweep()
    (B / "repo_in.bin").write_bytes(b"".join(a + s))
    blobs, cfgs = sil_logs()
    (B / "sil_in.bin").write_bytes(b"".join(blobs))
    meta = dict(repo=dict(recorded_calls=len(a), sweep_calls=len(s), seed=SEED,
                          recorded_from=["adapters/emt3/emt3_closed_droop.json", "adapters/emt3/emt3_closed_dvoc.json"]),
                sil=dict(runs=cfgs))
    (B / "inputs_meta.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
    print(f"repo_in.bin: {len(a)} recorded + {len(s)} sweep calls; sil_in.bin: {len(blobs)} SIL runs")


if __name__ == "__main__":
    main()
