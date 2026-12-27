"""Shared setup for the fleet2 study: networks, faults, admitted settings and combos exactly as verify/fleet/screen.py."""
import json, os, pathlib, sys, itertools, importlib
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
FLEET = HERE.parent / "fleet"
sys.path.insert(0, str(FLEET))
import fleet_model as fm  # noqa: E402
import fastsim as fs  # noqa: E402

T_REQ = 0.02
XF = 0.05
FAULTS = [("sag", v) for v in (0.05, 0.3, 0.5)] + [("bus", k) for k in range(4)]
FNAME = [f"sag {v}" if t == "sag" else f"bus inv{v + 1}" for t, v in FAULTS]
cells = json.load(open(HERE.parent / "cells.json"))
SCRg, Hg, Dg = cells["SCR"], cells["H"], cells["D"]
env_cell = np.array(cells["env_cell"])


def net(name, lines=None, inv=None):
    """(Z, Vth, fault networks dict, solo function) for network `name` ('base', 'weak')."""
    os.environ["FLEET_NET"] = name
    importlib.reload(fm)
    return fm


def setup(name):
    m = net(name)
    Z, Vth = m.reduce()
    n = m.N
    local_scr = [float(1 / abs(Z[i, i])) for i in range(n)]
    snap = [max(j for j, s in enumerate(SCRg) if s <= ls) for ls in local_scr]
    adm = []
    for i in range(n):
        out = []
        for j in range(len(Hg) - 1):
            for k in range(len(Dg) - 1):
                c = float(env_cell[snap[i], j, k])
                if c >= T_REQ:
                    out.append(dict(H=(Hg[j] + Hg[j + 1]) / 2, D=(Dg[k] + Dg[k + 1]) / 2, cell_cct=c, cell=[j, k]))
        adm.append(out)
    combos = list(itertools.product(*[range(len(a)) for a in adm]))
    Hc = np.array([[adm[i][c[i]]["H"] for i in range(n)] for c in combos])
    Dc = np.array([[adm[i][c[i]]["D"] for i in range(n)] for c in combos])
    cellc = np.array([[adm[i][c[i]]["cell_cct"] for i in range(n)] for c in combos])
    faults = {}
    for f, nm in zip(FAULTS, FNAME):
        faults[nm] = m.fault_network("grid", Vf=f[1]) if f[0] == "sag" else m.fault_network("bus", where=m.INV_BUS[f[1]], xf=XF)
    return dict(name=name, Z=Z, Vth=Vth, n=n, local_scr=local_scr, snapped=[SCRg[s] for s in snap], adm=adm, combos=combos,
                H=Hc, D=Dc, cell=cellc, t_prom=cellc.min(1), faults=faults, fm=m)


def run_fault(S, fname, H, D, Tf, opts=None, x0=None, chunk=4000):
    """Fleet ride-through verdicts for every row of H, D (B, n) under fault fname lasting Tf (scalar or (B,))."""
    Z, Vth = S["Z"], S["Vth"]
    if x0 is None:
        x0, _ = fs.equilibrium(1.0, Z, Vth, opts)
    Zf, Vf = S["faults"][fname]
    B = len(H); Tf = np.broadcast_to(np.asarray(Tf, float), (B,))
    ok = np.zeros(B, bool)
    for s in range(0, B, chunk):
        sl = slice(s, s + chunk); b = len(H[sl])
        ok[sl] = fs.simulate(np.tile(x0, (b, 1)), np.ones((b, S["n"])), H[sl], D[sl], Zf, Vf, Z, Vth, Tf[sl],
                             opts=None if opts is None else np.tile(opts, (b, 1)))[0]
    return ok


def fleet_cct(S, fname, H, D, opts=None, tmax=0.4, coarse=0.01, res=0.001):
    """Simulated fleet CCT (bisection-free scan: coarse grid then 1 ms), returns lo (rode through) per row."""
    Z, Vth = S["Z"], S["Vth"]
    x0, _ = fs.equilibrium(1.0, Z, Vth, opts)
    B = len(H)
    durs = np.arange(coarse, tmax + 1e-9, coarse)
    Hb = np.repeat(H, len(durs), 0); Db = np.repeat(D, len(durs), 0); Tb = np.tile(durs, B)
    ok = run_fault(S, fname, Hb, Db, Tb, opts, x0).reshape(B, len(durs))
    lo = np.zeros(B); hi = np.full(B, np.inf)
    for i in range(B):
        bad = np.where(~ok[i])[0]
        if len(bad) == 0:
            lo[i] = durs[-1]
        else:
            lo[i] = durs[bad[0] - 1] if bad[0] > 0 else 0.0; hi[i] = durs[bad[0]]
    todo = [i for i in range(B) if np.isfinite(hi[i])]
    if todo:
        K = int(round(coarse / res)) - 1; cand = np.arange(1, K + 1) * res
        Hb = np.repeat(H[todo], K, 0); Db = np.repeat(D[todo], K, 0); Tb = np.concatenate([lo[i] + cand for i in todo])
        okm = run_fault(S, fname, Hb, Db, Tb, opts, x0).reshape(len(todo), K)
        for j, i in enumerate(todo):
            bad = np.where(~okm[j])[0]
            if len(bad) == 0:
                lo[i] = lo[i] + cand[-1]
            else:
                hi[i] = lo[i] + cand[bad[0]]; lo[i] = lo[i] + (cand[bad[0] - 1] if bad[0] > 0 else 0.0)
    return lo
