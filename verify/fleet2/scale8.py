"""Step 3b: the screen scaled to 8 inverters on a longer feeder, default controller vs current-limit P foldback.

Network (pu on the inverter rating): infinite grid, grid tie to substation bus 0, two radial feeders of four segments
each (0-1-2-3-4 and 0-5-6-7-8, every segment 0.015 + j0.075, i.e. half the 4-inverter segment so the far end is as
long electrically as twice the old feeder end), a weak tie 0.06 + j0.40 between the feeder ends 4 and 8. Inverters at
buses 1..8. Grid tie: 'base' X = 0.01 and 'weak' X = 0.025 (R = X / 5). Chosen so the most loaded inverter sits at the
same steady current as in the 4-inverter study (weak: 1.17 pu here vs 1.16 pu there, base: 1.10 vs 1.05). A first try
with X = 0.025 / 0.06 had no equilibrium at P0 = 1 pu on the weak tie (steady current above the 1.2 pu limit).
Local admission exactly as screen.py: planning SCR_i = 1 / |Z_ii|, snapped down to the cell grid, cells with proved
CCT >= t_req. Combos: every same-setting combo plus a random sample (seed 0) of mixed combos. Faults: grid sags 0.05,
0.3, 0.5 pu and a 0.05 pu shunt reactance at bus 1 (near) and bus 4 (far end), all for t_req; sags also for the
joint promise. Usage: python scale8.py <net> <n_sample> <tag> [opts...]  Output: scale8_<net>_<tag>.json
"""
import json, sys, time, itertools
import numpy as np
import common as C, fastsim as fs

net, NS, tag = sys.argv[1], int(sys.argv[2]), sys.argv[3]
opts = np.array([float(a) for a in sys.argv[4:10]]) if len(sys.argv) > 4 else None
XG = {"base": 0.01, "weak": 0.025}[net]
SEG = (0.015, 0.075)
LINES = [("g", 0, XG / 5, XG)] + [(a, b, *SEG) for a, b in ((0, 1), (1, 2), (2, 3), (3, 4), (0, 5), (5, 6), (6, 7), (7, 8))] + [(4, 8, 0.06, 0.40)]
NAMES = ["g"] + list(range(9)); INV = list(range(1, 9)); n = len(INV)


def reduce(inv=INV, Vg=1.0, extra=None):
    ix = {b: i for i, b in enumerate(NAMES)}; Y = np.zeros((len(NAMES), len(NAMES)), complex)
    for (a, b, r, x) in LINES:
        y = 1 / complex(r, x); i, j = ix[a], ix[b]
        Y[i, i] += y; Y[j, j] += y; Y[i, j] -= y; Y[j, i] -= y
    for b, ysh in (extra or {}).items(): Y[ix[b], ix[b]] += ysh
    keep = [ix[b] for b in inv]; g = ix["g"]; oth = [i for i in range(len(NAMES)) if i not in keep and i != g]
    K = keep + [g]
    Yr = Y[np.ix_(K, K)] - Y[np.ix_(K, oth)] @ np.linalg.solve(Y[np.ix_(oth, oth)], Y[np.ix_(oth, K)])
    m = len(keep); Zr = np.linalg.inv(Yr[:m, :m])
    return Zr, -Zr @ Yr[:m, m] * Vg


Z, Vth = reduce()
local_scr = [float(1 / abs(Z[i, i])) for i in range(n)]
snap = [max([j for j, s in enumerate(C.SCRg) if s <= ls], default=None) for ls in local_scr]
adm = []
for i in range(n):
    a = []
    if snap[i] is not None:
        for j in range(len(C.Hg) - 1):
            for k in range(len(C.Dg) - 1):
                c = float(C.env_cell[snap[i], j, k])
                if c >= C.T_REQ: a.append(((C.Hg[j] + C.Hg[j + 1]) / 2, (C.Dg[k] + C.Dg[k + 1]) / 2, c))
    adm.append(a)
print("local SCR", np.round(local_scr, 3), "admitted per inverter", [len(a) for a in adm], flush=True)
total = int(np.prod([len(a) for a in adm]))
rng = np.random.default_rng(0)
common_set = sorted(set.intersection(*[set((h, d) for h, d, _ in a) for a in adm])) if all(adm) else []
combos = [tuple(next(q for q, s in enumerate(a) if (s[0], s[1]) == hd) for a in adm) for hd in common_set]
seen = set(combos)
while len(combos) < len(common_set) + NS and all(adm):
    c = tuple(int(rng.integers(len(a))) for a in adm)
    if c not in seen: seen.add(c); combos.append(c)
Hc = np.array([[adm[i][c[i]][0] for i in range(n)] for c in combos]); Dc = np.array([[adm[i][c[i]][1] for i in range(n)] for c in combos])
prom = np.array([min(adm[i][c[i]][2] for i in range(n)) for c in combos])
x0, res = fs.equilibrium(1.0, Z, Vth, opts)
cur = np.hypot((np.sin(x0[:n]) - x0[3 * n:]) / fs.XV, (np.cos(x0[:n]) - x0[2 * n:3 * n]) / fs.XV)
print("eq residual", res, "eq current", np.round(cur, 3), flush=True)
xd, _ = fs.equilibrium(1.0, Z, Vth)
assert res < 1e-8 and np.all(cur < fs.IMAX), "no unsaturated equilibrium at P0 = 1 pu"
eq_shift = float(np.abs(x0 - xd).max())
FAULTS = {f"sag {v}": reduce(Vg=v) for v in (0.05, 0.3, 0.5)}
FAULTS.update({f"bus {b}": reduce(extra={b: 1 / complex(0, C.XF)}) for b in (1, 4)})
t0 = time.time(); okr = {}; okp = {}


def run(Zf, Vf, Tf):
    B = len(Hc); return fs.simulate(np.tile(x0, (B, 1)), np.ones((B, n)), Hc, Dc, Zf, Vf, Z, Vth, np.broadcast_to(Tf, (B,)),
                                    opts=None if opts is None else np.tile(opts, (B, 1)))[0]


for f, (Zf, Vf) in FAULTS.items():
    okr[f] = run(Zf, Vf, C.T_REQ)
    if f.startswith("sag"): okp[f] = run(Zf, Vf, prom)
    print(net, tag, f, "fail t_req", int((~okr[f]).sum()), "fail promise", int((~okp[f]).sum()) if f in okp else "-", round(time.time() - t0), flush=True)
fail = ~np.all(np.array(list(okr.values())), 0); failp = ~np.all(np.array(list(okp.values())), 0)
# solo control on the failing combos' members: each setting alone (others disconnected), every fault at t_req
solo_bad = 0
if fail.any():
    need = sorted({(i, combos[b][i]) for b in np.where(fail)[0] for i in range(n)})
    solo_ok = {}
    for (i, q) in need:
        Zs, Vs = reduce(inv=[INV[i]]); xs, _ = fs.equilibrium(1.0, Zs, Vs, opts); oks = []
        for f in FAULTS:
            Zf, Vf = reduce(inv=[INV[i]], Vg=float(f.split()[1])) if f.startswith("sag") else reduce(inv=[INV[i]], extra={int(f.split()[1]): 1 / complex(0, C.XF)})
            oks.append(bool(fs.simulate(xs[None], np.ones((1, 1)), np.array([[adm[i][q][0]]]), np.array([[adm[i][q][1]]]), Zf, Vf, Zs, Vs,
                                        np.array([C.T_REQ]), opts=None if opts is None else opts[None])[0][0]))
        solo_ok[(i, q)] = all(oks)
    solo_bad = int(sum(1 for b in np.where(fail)[0] if not all(solo_ok[(i, combos[b][i])] for i in range(n))))
out = dict(network=net, tag=tag, opts=None if opts is None else opts.tolist(), grid_tie_X=XG, local_SCR=local_scr,
           snapped_SCR=[C.SCRg[s] if s is not None else None for s in snap], admitted_per_inverter=[len(a) for a in adm],
           total_locally_admitted_combos=total, n_screened=len(combos), n_same_setting=len(common_set), eq_residual=res, eq_current=cur.tolist(), eq_shift=eq_shift,
           fail_t_req={f: int((~v).sum()) for f, v in okr.items()}, fail_promise={f: int((~v).sum()) for f, v in okp.items()},
           combos_fail_any=int(fail.sum()), combos_fail_promise_any_sag=int(failp.sum()),
           failing_combos_with_a_member_failing_alone=solo_bad,
           same_setting_fail=[dict(H=float(Hc[b, 0]), D=float(Dc[b, 0]), fail=bool(fail[b])) for b in range(len(common_set))],
           seconds=time.time() - t0)
json.dump(out, open(C.HERE / f"scale8_{net}_{tag}.json", "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != "same_setting_fail"}))
