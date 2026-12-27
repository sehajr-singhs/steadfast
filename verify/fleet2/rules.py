"""Step 2: candidate LOCAL fleet rules on the full screens (base and weak tie).

Usage: python rules.py <net> <tag> [mode v0 v1 ith kv kp]
  Runs every screen combo of verify/fleet/screen.py for network <net> with the controller option vector (default model
  if no option is given): all 7 faults at t_req, the 3 sags at the guards' joint promise min_i cell CCT_i, and the solo
  control (every admitted setting alone, same option, every fault at t_req). Writes rules_<net>_<tag>.json with the
  per-combo verdicts so band rules (pure admission rules) can be scored on top of any controller option without new runs.
"""
import json, sys, time
import numpy as np
import common as C, fastsim as fs

net, tag = sys.argv[1], sys.argv[2]
opts = np.array([float(a) for a in sys.argv[3:9]]) if len(sys.argv) > 3 else np.zeros(6)
S = C.setup(net); n = S["n"]
t0 = time.time()
x0, res = fs.equilibrium(1.0, S["Z"], S["Vth"], opts)
xd, _ = fs.equilibrium(1.0, S["Z"], S["Vth"])
ok_req = np.zeros((len(S["H"]), len(C.FNAME)), bool); ok_prom = np.zeros((len(S["H"]), 3), bool)
# Mirror symmetry of the feeder (inverters 1 <-> 3, 2 <-> 4): checked numerically below, then every sag verdict of a
# combo equals that of its mirror, and bus fault k on a combo equals bus fault mirror(k) on the mirrored combo.
perm = [2, 3, 0, 1]
Z, Vth = S["Z"], S["Vth"]
sym = np.allclose(Z[np.ix_(perm, perm)], Z, atol=1e-13) and np.allclose(Vth[perm], Vth, atol=1e-13)
for k in range(n):
    Zk, Vk = S["faults"][f"bus inv{k + 1}"]; Zm, Vm = S["faults"][f"bus inv{perm[k] + 1}"]
    sym = sym and np.allclose(Zk[np.ix_(perm, perm)], Zm, atol=1e-12) and np.allclose(Vk[perm], Vm, atol=1e-12)
sym = sym and [len(a) for a in S["adm"]] == [len(S["adm"][p]) for p in perm]
cidx = {c: b for b, c in enumerate(S["combos"])}
mirror = np.array([cidx[tuple(c[p] for p in perm)] for c in S["combos"]]) if sym else np.arange(len(S["combos"]))
canon = np.where(np.arange(len(mirror)) <= mirror)[0] if sym else np.arange(len(mirror))
print("mirror symmetry", sym, "canonical combos", len(canon), flush=True)
for q, f in enumerate(C.FNAME):
    if sym and f.startswith("bus") and int(f[-1]) - 1 in (2, 3):
        src = C.FNAME.index(f"bus inv{perm[int(f[-1]) - 1] + 1}")
        ok_req[:, q] = ok_req[mirror, src]
    elif f.startswith("bus"):
        ok_req[:, q] = C.run_fault(S, f, S["H"], S["D"], C.T_REQ, opts, x0)
    else:
        r = C.run_fault(S, f, S["H"][canon], S["D"][canon], C.T_REQ, opts, x0)
        ok_req[canon, q] = r; ok_req[mirror[canon], q] = r
        r = C.run_fault(S, f, S["H"][canon], S["D"][canon], S["t_prom"][canon], opts, x0)
        ok_prom[canon, q] = r; ok_prom[mirror[canon], q] = r
    print(net, tag, f, "fail t_req", int((~ok_req[:, q]).sum()), "fail promise", int((~ok_prom[:, q]).sum()) if q < 3 else "-",
          round(time.time() - t0), flush=True)
# solo control with the same option
solo = []
for i in range(n):
    Zs, Vs = S["fm"].reduce(inv=[S["fm"].INV_BUS[i]])
    xs, _ = fs.equilibrium(1.0, Zs, Vs, opts)
    row = []
    for a in S["adm"][i]:
        oks = []
        for f in C.FAULTS:
            if f[0] == "sag":
                Zf, Vf = S["fm"].reduce(inv=[S["fm"].INV_BUS[i]], Vg=f[1])
            else:
                Zf, Vf = S["fm"].reduce(inv=[S["fm"].INV_BUS[i]], extra_shunt={S["fm"].INV_BUS[f[1]]: 1.0 / complex(0.0, C.XF)})
            oks.append(bool(fs.simulate(xs[None], np.ones((1, 1)), np.array([[a["H"]]]), np.array([[a["D"]]]), Zf, Vf, Zs, Vs,
                                        np.array([C.T_REQ]), opts=opts[None])[0][0]))
        row.append(oks)
    solo.append(row)
solo_all = np.array([[all(solo[i][c[i]][q] for i in range(n)) for q in range(len(C.FNAME))] for c in S["combos"]])
out = dict(network=net, tag=tag, mirror_symmetry_used=bool(sym), opts=opts.tolist(), eq_residual=res, eq_shift=float(np.abs(x0 - xd).max()),
           eq_current=np.hypot(*[(lambda d, vr, vi: (np.sin(d) - vi) / fs.XV)(x0[:n], x0[2 * n:3 * n], x0[3 * n:]),
                                 (lambda d, vr, vi: -(np.cos(d) - vr) / fs.XV)(x0[:n], x0[2 * n:3 * n], x0[3 * n:])]).tolist(),
           eq_vmag=np.hypot(x0[2 * n:3 * n], x0[3 * n:]).tolist(),
           n_combos=len(S["H"]), faults=C.FNAME,
           fail_t_req={f: int((~ok_req[:, q]).sum()) for q, f in enumerate(C.FNAME)},
           fail_promise={f: int((~ok_prom[:, q]).sum()) for q, f in enumerate(C.FNAME[:3])},
           combos_fail_any_fault=int((~ok_req).any(1).sum()), combos_fail_any_sag=int((~ok_req[:, :3]).any(1).sum()),
           combos_fail_any_sag_promise=int((~ok_prom).any(1).sum()),
           solo_fail_any=int((~solo_all).any(1).sum()),
           interaction_any=int(((~ok_req) & solo_all).any(1).sum()),
           ok_req=ok_req.astype(int).tolist(), ok_prom=ok_prom.astype(int).tolist(), solo_all_ok=solo_all.astype(int).tolist(),
           seconds=time.time() - t0)
print(json.dumps({k: v for k, v in out.items() if k not in ("ok_req", "ok_prom", "solo_all_ok")}), flush=True)
json.dump(out, open(C.HERE / f"rules_{net}_{tag}.json", "w"))
