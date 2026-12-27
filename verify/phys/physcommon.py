"""Shared pieces for the physics extensions: Lipschitz bounds with a general current limit, the cellphys.c kernel,
branch and bound. The post-fault potential (limit back at the normal 1.2 pu) comes unchanged from cells3d.potential_box.
"""
import ctypes, pathlib, sys
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from model import W0, E, R, XV, IMAX                      # noqa: E402
import cells3d                                              # noqa: E402
from cells3d import potential_box, DS_, NX_FLT, DT, TMAX, x_edges, H_, D_, VF_, INFL   # noqa: E402,F401

NI = 4                                     # limit slices when the fault-on limit is an interval


def lipschitz_imax(Xg, V, imax):
    """cells.lipschitz_bound with the limit as an argument (same derivation; increasing in imax, decreasing in Xg)."""
    Zmag = abs(complex(R, XV + Xg))
    Xmin = XV + Xg
    L_unsat = E * (E + V) / Zmag + E * E / Zmag
    L_sat = E * imax + E * E / Zmag + R * E * E / (Zmag * Xmin)
    return 1.05 * max(L_unsat, L_sat)


def lip_x_imax(xl, imax):
    return 1.05 * E * imax / abs(complex(R, XV + xl))


# |dP/d imax| <= E (1 + R/XV)^2 in saturation (P does not depend on imax unsaturated; continuous at the switch).
# Derivation in RESULT_PHYS.md. 5% extra as elsewhere.
LS = 1.05 * E * (1 + R / XV) ** 2

_K = None


def kernel():
    global _K
    if _K is None:
        lib = HERE / ("cellphys.dll" if sys.platform == "win32" else "cellphys.so")
        k = ctypes.CDLL(str(lib))
        d, i = ctypes.c_double, ctypes.c_int
        k.box_cct_phys.restype = d
        k.box_cct_phys.argtypes = ([d] * 11 + [i, d, ctypes.POINTER(d), i, d, d, d, d, d, d, d, d, i, d, d, d, d, d, d])
        _K = k
    return _K


def box(hl, hh, dml, dmh, xl, xh, pl, ph, V, i1lo, i1hi, Pr, pot):
    """Proved ride-through time for every member of the box; fault-on positive-sequence source V, fault-on limit in
    [i1lo, i1hi], power disturbance |d| <= Pr; post-fault data pot from cells3d.potential_box."""
    if pot is None:
        return 0.0
    if "Gc" not in pot:
        pot["Gc"] = np.ascontiguousarray(pot["G"], dtype=np.float64)
    Gp = pot["Gc"].ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    return kernel().box_cct_phys(hl, hh, dml, dmh, xl, xh, pl, ph, V, i1lo, i1hi, NI, Pr, Gp, pot["iu"], DS_,
                                 pot["u_lo"], pot["ds_lo"] - 2 * np.pi, pot["d0_lo"], pot["d0_hi"],
                                 lipschitz_imax(xl, V, i1hi), lip_x_imax(xl, i1hi), LS, NX_FLT, DT, TMAX, E, R, XV, W0)


def bab(f, hl, hh, dml, dmh, max_depth, depth=0, c=None):
    """cells3d.bab with the box function f(hl, hh, dml, dmh) as a closure."""
    if c is None:
        c = f(hl, hh, dml, dmh)
    if depth >= max_depth or c >= TMAX - 1e-12:
        return c, 1
    hm, dm = (hl + hh) / 2, (dml + dmh) / 2
    kids = [(a, b, e, g) for a, b in ((hl, hm), (hm, hh)) for e, g in ((dml, dm), (dm, dmh))]
    vals = [f(*k) for k in kids]
    if min(vals) <= c + 1e-12:
        return c, 5
    res, n = [], 5
    for k, v in zip(kids, vals):
        r, m = bab(f, *k, max_depth, depth + 1, v); res.append(r); n += m
    return max(c, min(res)), n


def inflate(xl, xh, pl, ph):
    return xl * (1 - INFL), xh * (1 + INFL), (pl - INFL, ph + INFL) if ph > pl else (pl, ph)


def keep_awake():
    """Ask Windows not to sleep while this process runs (per-process request, released at exit)."""
    if sys.platform == "win32":
        ctypes.windll.kernel32.SetThreadExecutionState(0x80000000 | 0x00000001)


def run_jobs(task, jobs, ckpt, nproc):
    """Pool.imap over jobs with a JSON-lines checkpoint: finished jobs are skipped on a restart."""
    import json, time
    from multiprocessing import Pool
    keep_awake()
    done = {}
    if ckpt.exists():
        for line in ckpt.read_text().splitlines():
            if line.strip():
                r = json.loads(line); done[r["i"]] = r["res"]
    todo = [(i, j) for i, j in enumerate(jobs) if i not in done]
    t0 = time.time()
    print(f"{len(done)} done from checkpoint, {len(todo)} to run", flush=True)
    with Pool(nproc) as pool, open(ckpt, "a") as fh:
        for n, (i, res) in enumerate(pool.imap_unordered(_indexed, [(task, i, j) for i, j in todo], chunksize=1), 1):
            done[i] = res
            fh.write(json.dumps({"i": i, "res": res}) + "\n"); fh.flush()
            if n % 5 == 0:
                print(f"{len(done)}/{len(jobs)} ({time.time() - t0:.0f}s)", flush=True)
    return [done[i] for i in range(len(jobs))], time.time() - t0


def _indexed(a):
    task, i, j = a
    return i, list(task(j))
