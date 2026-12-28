"""Per-architecture cell certificates (EMT4): the cells3d.py certificate with the power given by envelope tables.

For one parameter cell (Xg = 1/SCR in [xl, xh], P0 in [pl, ph]) and one architecture, the reduced model
(reduced.py, fitted in fit_reduced.py) gives on the angle grid S (NS points on [-pi, pi]):
  pre    the pre-fault (and post-fault) steady-state curve of the normal mode, with a validity mask
         (droop: current reference inside 1.2 pu; dVOC: converter current at most 0.95 ith, virtual impedance off),
  post   the post-fault LOWER curve: the minimum over every mode the limiter logic can be in at that angle,
  fault  per sag depth Vf, a band [lo, hi] that contains every mode's power during the fault.
Envelopes over the cell: the curves are sampled on NXS Xg slices and NPS P0 slices; each angle interval [S_i, S_i+1]
gets lo = min over samples at its two ends minus a pad, hi likewise. Pad = 0.75 x (largest change between neighbouring
angle samples within 2 intervals) + 0.75 x (largest change between neighbouring Xg slices) + 0.75 x (P0 slices).
PROOF GAP: these pads are sampled Lipschitz bounds with a 1.5x margin, not derived bounds (cells3d.py derives them
for the closed-form generic model). Everything downstream of the envelopes is the cells3d certificate unchanged:
validated Euler enclosure of the fault-on inclusion, then sup W < 0 with W = H w^2 + G(delta), G built from the
lower post-fault envelope.
"""
import ctypes, json, math, pathlib, sys
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent))
import reduced as rd

NS = 8001
S = np.linspace(-np.pi, np.pi, NS)
DS_ = S[1] - S[0]
DT = 2e-4
TMAX = 0.25
NXS, NPS = 7, 4
VF_ = [0.05, 0.3, 0.5]
H_ = [0.5, 1.0, 2.0, 4.0, 8.0]
D_ = [5.0, 10.0, 20.0, 40.0]
INFL = 1e-6
FIT = None


def fit():
    global FIT
    if FIT is None:
        FIT = json.load(open(HERE / "fit_reduced.json"))
    return FIT


# ---------------------------------------------------------------------------------------------- curves per arch
def curves(arch, Xg, P0):
    """Returns dict(pre=(P, valid), post=P_lower, fault={Vf: (lo, hi)}) on the grid S (one Xg, one P0)."""
    if arch == "generic":                                   # verify/model.py, for the machinery check
        import model
        P = model.power(S, 1.0, Xg)[0]
        return dict(pre=(P, np.ones(NS, bool)), post=P,
                    fault={v: (model.power(S, v, Xg)[0],) * 2 for v in VF_})
    if arch == "droop":
        M1 = rd.droop_modes(S, Xg, P0, 1.0)
        PV, okV = M1["V"]
        post = np.where(okV, PV, np.inf)
        for k in ("Cf", "Cs"):
            if k in M1:
                Pc, ok = M1[k]; post = np.minimum(post, np.where(ok, Pc, np.inf))
        post = np.where(np.isfinite(post), post, np.minimum(PV, M1.get("Cf", (PV, 0))[0]))   # nothing consistent: both
        mg = fit()["droop"]["margin"]
        post = post - mg["1.0"]
        fault = {}
        for v in VF_:
            M = rd.droop_modes(S, Xg, P0, v)
            PV, okV = M["V"]; cand_lo = []; cand_hi = []
            if "Cf" in M:
                Pc = M["Cf"][0]; cand_lo.append(Pc); cand_hi.append(Pc)
            cand_lo.append(np.where(okV, PV, np.inf)); cand_hi.append(np.where(okV, PV, -np.inf))
            fault[v] = (np.min(cand_lo, axis=0) - mg[str(v)], np.max(cand_hi, axis=0))
        return dict(pre=(M1["V"][0], M1["V"][1]), post=post, fault=fault)
    if arch == "dvoc":
        F = fit()["dvoc"]
        Pn, In, _ = rd.dvoc_qs(S, Xg, 1.0, vi=False)
        valid = In <= F["pre_current_max"]
        zc1 = complex(*F["zc"]["1.0"])
        Pc1, _, _ = rd.dvoc_qs(S, Xg, 1.0, zc=zc1)
        post = np.minimum(np.where(In <= rd.DVOC["ith"], Pn, np.inf), Pc1 - F["margin_lo"]["1.0"])
        fault = {}
        for v in VF_:
            zc = complex(*F["zc"][str(v)])
            Pc, _, _ = rd.dvoc_qs(S, Xg, v, zc=zc)
            Pv, Iv, _ = rd.dvoc_qs(S, Xg, v, vi=False)
            lo = np.minimum(Pc - F["margin_lo"][str(v)], np.where(Iv <= rd.DVOC["ith"], Pv, np.inf))
            hi = np.maximum(Pc + F["margin_hi"][str(v)], np.where(Iv <= rd.DVOC["ith"], Pv, -np.inf))
            fault[v] = (lo, hi)
        return dict(pre=(Pn, valid), post=post, fault=fault)
    raise ValueError(arch)


def _pad_angle(c):
    d = np.abs(np.diff(c))                                  # per interval
    d = np.where(np.isfinite(d), d, 0.0)
    m = d.copy()
    for s in (1, 2):
        m[s:] = np.maximum(m[s:], d[:-s]); m[:-s] = np.maximum(m[:-s], d[s:])
    return 0.75 * m


def _env(samples, lower):
    """samples: array [nx, np, NS] (one curve). Interval envelope [NS - 1] with pads."""
    a = samples
    ends_lo = np.minimum(a[..., :-1], a[..., 1:]); ends_hi = np.maximum(a[..., :-1], a[..., 1:])
    pad = _pad_angle_stack(a)
    dx = np.abs(np.diff(a, axis=0)).max(axis=(0, 1)) if a.shape[0] > 1 else np.zeros(NS)
    dp = np.abs(np.diff(a, axis=1)).max(axis=(0, 1)) if a.shape[1] > 1 else np.zeros(NS)
    dx = np.where(np.isfinite(dx), dx, 0.0); dp = np.where(np.isfinite(dp), dp, 0.0)
    pxi = 0.75 * np.maximum(dx[:-1], dx[1:]); ppi = 0.75 * np.maximum(dp[:-1], dp[1:])
    if lower:
        return ends_lo.min(axis=(0, 1)) - pad - pxi - ppi
    return ends_hi.max(axis=(0, 1)) + pad + pxi + ppi


def _pad_angle_stack(a):
    flat = a.reshape(-1, a.shape[-1])
    return np.max([_pad_angle(c) for c in flat], axis=0)


def envelopes(arch, xl, xh, pl, ph):
    xs = np.linspace(xl, xh, NXS) if xh > xl else np.array([xl])
    ps = np.linspace(pl, ph, NPS) if ph > pl else np.array([pl])
    C = [[curves(arch, x, p) for p in ps] for x in xs]
    pre = np.array([[c["pre"][0] for c in r] for r in C])
    valid = np.array([[c["pre"][1] for c in r] for r in C]).all(axis=(0, 1))
    valid_iv = valid[:-1] & valid[1:]
    post = np.array([[c["post"] for c in r] for r in C])
    out = dict(pre_lo_raw=_env(pre, True), pre_hi_raw=_env(pre, False), valid=valid_iv, post_lo=_env(post, True), fault={})
    for v in VF_:
        lo = np.array([[c["fault"][v][0] for c in r] for r in C]); hi = np.array([[c["fault"][v][1] for c in r] for r in C])
        out["fault"][v] = (_env(lo, True), _env(hi, False))
    return out


def potential(env, pl, ph):
    """Pre-fault equilibrium bracket from the pre envelope (raw curve; the bracket itself must lie in the valid
    region), then the reference u_lo and G from the post-fault lower envelope g = post_lo - P0_hi.
    u_lo: from ds_hi go up through any g <= 0 stretch (the post-fault lower model may have its stable equilibrium above
    the pre-fault one, e.g. dVOC in the chatter mode, droop in current limiting), then through the g > 0 run; u_lo is the
    end of that run. W = H w^2 + G(delta) with G(delta) >= -(1/W0) int_delta^u_lo (P_post - P0) is non-increasing for
    the lower post-fault model, and G(u_lo) = 0, so sup W < 0 at clearing means delta never reaches u_lo. Unlike
    cells3d.py this does not need P_post > P0 right above ds. None if there is no bracket or no positive run."""
    gh_pre = env["pre_hi_raw"] - pl; g_pre = env["pre_lo_raw"] - ph; g = env["post_lo"] - ph
    a = int(np.searchsorted(S, -0.5)) - 1
    if not gh_pre[a] < 0:
        return None
    j = a
    while j < NS - 1 and gh_pre[j] < 0:
        j += 1
    m = j
    while m < NS - 1 and not g_pre[m] > 0:
        m += 1
    if m >= NS - 1 or not env["valid"][j:m + 1].all():
        return None
    q = m
    while q < NS - 1 and not g[q] > 0:
        q += 1
    r = q
    while r < NS - 1 and g[r] > 0:
        r += 1
    if r >= NS - 1 or r == q:
        return None
    iu = r
    G = np.full(NS, np.inf)
    gg = np.where(np.isfinite(g[:iu]), g[:iu], -1e3)
    tail = np.concatenate([np.cumsum(gg[::-1])[::-1], [0.0]])
    G[:iu + 1] = -tail * DS_ / rd.W0
    return dict(G=np.ascontiguousarray(G), iu=iu, u_lo=float(S[iu]), ds_lo=float(S[j]), ds_hi=float(S[m]),
                post_eq=float(S[q]), d0_lo=float(S[j] - DS_), d0_hi=float(S[m + 1]))


_K = None


def kernel():
    global _K
    if _K is None:
        lib = HERE / ("envkern.dll" if sys.platform == "win32" else "envkern.so")
        k = ctypes.CDLL(str(lib)); d, i, P = ctypes.c_double, ctypes.c_int, ctypes.POINTER(ctypes.c_double)
        k.box_cct_env.restype = d
        k.box_cct_env.argtypes = [d] * 6 + [P, P, P, P, i, d, P, i, d, d, d, d, d, d, d]
        _K = k
    return _K


BLK = 64                                   # must match envkern.c


def blocks(flo, fhi):
    """per-block min / max of the band tables (blocks of BLK intervals; the last partial block is never used whole)"""
    n = len(flo) // BLK
    return (np.ascontiguousarray(flo[:n * BLK].reshape(n, BLK).min(axis=1)),
            np.ascontiguousarray(fhi[:n * BLK].reshape(n, BLK).max(axis=1)))


def box(hl, hh, dml, dmh, pl, ph, flo, fhi, pot, blk=None):
    if pot is None:
        return 0.0
    P = ctypes.POINTER(ctypes.c_double)
    if blk is None:
        blk = blocks(flo, fhi)
    return kernel().box_cct_env(hl, hh, dml, dmh, pl, ph, flo.ctypes.data_as(P), fhi.ctypes.data_as(P),
                                blk[0].ctypes.data_as(P), blk[1].ctypes.data_as(P), NS - 1, DS_,
                                pot["G"].ctypes.data_as(P), pot["iu"], pot["u_lo"], pot["ds_lo"] - 2 * np.pi,
                                pot["d0_lo"], pot["d0_hi"], DT, TMAX, rd.W0)


def bab(hl, hh, dml, dmh, pl, ph, flo, fhi, pot, max_depth, depth=0, c=None, blk=None):
    if blk is None:
        blk = blocks(flo, fhi)
    if c is None:
        c = box(hl, hh, dml, dmh, pl, ph, flo, fhi, pot, blk)
    if depth >= max_depth or c >= TMAX - 1e-12:
        return c
    hm, dm = (hl + hh) / 2, (dml + dmh) / 2
    kids = [(a, b, e, f) for a, b in ((hl, hm), (hm, hh)) for e, f in ((dml, dm), (dm, dmh))]
    vals = [box(*k, pl, ph, flo, fhi, pot, blk) for k in kids]
    if min(vals) <= c + 1e-12:
        return c
    return max(c, min(bab(*k, pl, ph, flo, fhi, pot, max_depth, depth + 1, v, blk) for k, v in zip(kids, vals)))


def task(args):
    arch, xl, xh, pl, ph, depth = args
    xl_, xh_ = xl * (1 - INFL), xh * (1 + INFL)
    pl_, ph_ = pl - INFL, ph + INFL
    env = envelopes(arch, xl_, xh_, pl_, ph_)
    pot = potential(env, pl_, ph_)
    out = np.zeros((len(H_) - 1, len(D_) - 1, len(VF_)))
    for v, vf in enumerate(VF_):
        flo = np.ascontiguousarray(env["fault"][vf][0]); fhi = np.ascontiguousarray(env["fault"][vf][1])
        flo = np.where(np.isfinite(flo), flo, -1e3); fhi = np.where(np.isfinite(fhi), fhi, 1e3)
        for j in range(len(H_) - 1):
            for k in range(len(D_) - 1):
                out[j, k, v] = bab(H_[j], H_[j + 1], D_[k], D_[k + 1], pl_, ph_, flo, fhi, pot, depth)
    br = None if pot is None else dict(ds_lo=pot["ds_lo"], ds_hi=pot["ds_hi"], post_eq=pot["post_eq"], u_lo=pot["u_lo"])
    return out.tolist(), br


SCR_GRID = [1.5, 2.0, 3.0, 5.0, 10.0]
P_EDGES = [0.2, 0.3, 0.4, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0]


def x_edges(nsub):
    xg = sorted([1.0 / s for s in SCR_GRID] + [0.0])
    out = [0.0]
    for a, b in zip(xg[:-1], xg[1:]):
        out += [a + (b - a) * k / nsub for k in range(1, nsub + 1)]
    return out


if __name__ == "__main__":
    import time
    from multiprocessing import Pool
    arch = sys.argv[1]
    nsub = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    procs = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    depth = 2
    xe = x_edges(nsub)
    pcells = list(zip(P_EDGES[:-1], P_EDGES[1:]))
    tag = ""
    if len(sys.argv) > 4:                      # optional P0-cell slice "a:b" (to split a run over machines)
        a_, b_ = map(int, sys.argv[4].split(":")); pcells = pcells[a_:b_]; tag = f"_p{a_}_{b_}"
    jobs = [(arch, xe[i], xe[i + 1], pl, ph, depth) for pl, ph in pcells for i in range(len(xe) - 1)]
    t0 = time.time()
    with Pool(procs) as pool:
        res = []
        for r in pool.imap(task, jobs, chunksize=1):
            res.append(r)
            if len(res) % 20 == 0:
                print(f"{len(res)}/{len(jobs)} ({time.time() - t0:.0f}s)", flush=True)
    nx = len(xe) - 1
    cell = np.array([r[0] for r in res]).reshape(len(pcells), nx, len(H_) - 1, len(D_) - 1, len(VF_))
    out = dict(arch=arch, p_cells=pcells, x_edges=xe, scr_edges=[(1.0 / x if x > 0 else None) for x in xe], H=H_, D=D_, VF=VF_,
               p_edges=P_EDGES, nsub=nsub, max_depth=depth, dt=DT, tmax=TMAX, ns=NS, nxs=NXS, nps=NPS, inflation=INFL,
               seconds=time.time() - t0, brackets=[r[1] for r in res], cell=cell.tolist(),
               env_cell=cell.min(axis=-1).tolist(), fit=(fit() if arch != "generic" else None))
    json.dump(out, open(HERE / f"cells_{arch}{tag}.json", "w"))
    print(f"wrote cells_{arch}{tag}.json in {out['seconds']:.0f}s")
