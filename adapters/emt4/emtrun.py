"""Shared helpers for EMT4: run the EMT3 host binaries (adapters/emt3/build or adapters/emt4/build) with env settings."""
import json, os, pathlib, subprocess, tempfile
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[1]
B3 = REPO / "adapters" / "emt3" / "build"
B4 = HERE / "build"


def run(cfg, exe=None, trace=False, timeout=300):
    """cfg keys -> EMT_<KEY>. Returns (result dict, trace array or None)."""
    if exe is None:
        exe = B4 / ("emt4_openibr.exe" if cfg.get("arch") == "openibr" else "emt4_generic.exe")
        if not exe.exists():
            exe = B3 / ("emt3_openibr.exe" if cfg.get("arch") == "openibr" else "emt3_generic.exe")
    env = dict(os.environ)
    env["PATH"] = r"C:\msys64\ucrt64\bin;" + env["PATH"]
    env.update({("EMT_" + k.upper()): str(v) for k, v in cfg.items()})
    tr = None
    if trace:
        fd, tr = tempfile.mkstemp(suffix=".csv"); os.close(fd); env["EMT_TRACE"] = tr
    out = subprocess.run([str(exe)], env=env, capture_output=True, text=True, timeout=timeout)
    if out.returncode != 0:
        raise RuntimeError(f"host failed {cfg}: {out.stderr[-400:]}")
    r = json.loads(out.stdout.strip().splitlines()[-1]); r["cfg"] = cfg
    T = None
    if tr:
        import csv
        with open(tr) as f:
            rd = csv.reader(f); hdr = next(rd)
            rows = [[float(x) for x in row] for row in rd if row]
        os.remove(tr)
        a = np.array(rows); T = {h: a[:, i] for i, h in enumerate(hdr) if i < a.shape[1]}
    return r, T
