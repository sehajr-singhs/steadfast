"""Helpers: build an OpenModelica model once, run its executable with parameter overrides, read the CSV result.
Runs inside the steadfast-omc Docker image (see docker/Dockerfile), with the repository mounted at /work."""
import csv, os, pathlib, subprocess, sys
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parent.parent
BUILD = pathlib.Path(os.environ.get("HF_OMC_BUILD", "/tmp/hfomc"))
OPENIPSL = os.environ.get("OPENIPSL", "/opt/OpenIPSL/OpenIPSL/package.mo")


def build(model, filt=".*", extra_files=(), openipsl=False, stop=None, interval=None, tol=None):
    """Compile `model` (full name) into BUILD/<model>/; returns the executable path."""
    d = BUILD / model.replace(".", "_"); d.mkdir(parents=True, exist_ok=True)
    lines = ['loadModel(Modelica); getErrorString();']
    if openipsl:
        lines.append(f'loadFile("{OPENIPSL}"); getErrorString();')
    lines.append(f'loadFile("{HERE / "SteadfastOMC" / "package.mo"}"); getErrorString();')
    for f in extra_files:
        lines.append(f'loadFile("{f}"); getErrorString();')
    opts = [f'outputFormat="csv"', f'variableFilter="{filt}"']
    if stop is not None: opts.append(f"stopTime={stop}")
    if interval is not None: opts.append(f"stepSize={interval}")
    if tol is not None: opts.append(f"tolerance={tol}")
    lines.append(f'res := buildModel({model}, {", ".join(opts)}); print(String(res[1])); getErrorString();')
    (d / "build.mos").write_text("\n".join(lines) + "\n")
    p = subprocess.run(["omc", "build.mos"], cwd=d, capture_output=True, text=True)
    (d / "build.log").write_text(p.stdout + p.stderr)
    exe = d / model
    if not exe.exists():
        sys.stderr.write(p.stdout[-4000:] + p.stderr[-2000:])
        raise RuntimeError(f"build failed for {model}")
    return exe


def run(exe, params, out, extra=()):
    """Run a built model with -override; returns dict name -> np.array (all output points)."""
    ov = ",".join(f"{k}={v}" for k, v in params.items())
    cmd = [str(exe), f"-r={out}"] + ([f"-override={ov}"] if ov else []) + list(extra)
    p = subprocess.run(cmd, cwd=exe.parent, capture_output=True, text=True)
    if "not possible to override" in p.stdout:
        raise RuntimeError("override refused: " + p.stdout[-600:])
    if p.returncode != 0 or not pathlib.Path(out).exists():
        return None, p.stdout[-2000:] + p.stderr[-1000:]
    with open(out) as fh:
        r = csv.reader(fh); head = next(r); rows = np.array([[float(x) for x in row] for row in r])
    os.remove(out)
    return {h.strip('"'): rows[:, i] for i, h in enumerate(head)}, p.stdout[-500:]


def versions():
    v = {"omc": subprocess.run(["omc", "--version"], capture_output=True, text=True).stdout.strip()}
    try:
        v["OpenIPSL"] = pathlib.Path("/opt/OpenIPSL.version").read_text().strip()
    except OSError:
        pass
    libs = pathlib.Path.home() / ".openmodelica" / "libraries"
    v["MSL"] = sorted(x.name for x in libs.iterdir()) if libs.exists() else []
    v["gcc"] = subprocess.run(["gcc", "--version"], capture_output=True, text=True).stdout.splitlines()[0]
    return v
