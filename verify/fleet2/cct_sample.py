"""Fleet CCT versus the guards' joint promise (min_i proved cell CCT_i), default controller and foldback, on a sample
of screen combos: every same-setting combo plus 24 random ones (seed 3), three grid sags. Simulated CCT by a 10 ms
scan to 0.4 s then 1 ms (common.fleet_cct). Usage: python cct_sample.py <net> <tag> [opts...]. Output: cct_<net>_<tag>.json"""
import json, sys, time
import numpy as np
import common as C

net, tag = sys.argv[1], sys.argv[2]
opts = np.array([float(a) for a in sys.argv[3:9]]) if len(sys.argv) > 3 else None
S = C.setup(net); n = S["n"]
uni = [b for b in range(len(S["H"])) if len({(S["H"][b, i], S["D"][b, i]) for i in range(n)}) == 1]
rng = np.random.default_rng(3)
rest = [b for b in range(len(S["H"])) if b not in uni]
samp = sorted(set(uni) | set(rng.choice(rest, 24, replace=False).tolist()))
t0 = time.time(); res = {}
for f in ("sag 0.05", "sag 0.3", "sag 0.5"):
    res[f] = C.fleet_cct(S, f, S["H"][samp], S["D"][samp], opts)
    print(net, tag, f, round(time.time() - t0), flush=True)
worst = np.min(np.array([res[f] for f in res]), axis=0)
ratio = worst / S["t_prom"][samp]
rows = [dict(H=S["H"][b].tolist(), D=S["D"][b].tolist(), promise_s=float(S["t_prom"][b]), **{f"cct_{f}": float(res[f][q]) for f in res},
             worst_over_promise=float(ratio[q])) for q, b in enumerate(samp)]
out = dict(network=net, tag=tag, opts=None if opts is None else opts.tolist(), n=len(samp),
           worst_over_promise=dict(min=float(ratio.min()), median=float(np.median(ratio)), max=float(ratio.max())),
           below_promise=int((ratio < 1).sum()), below_t_req=int((worst < C.T_REQ).sum()), rows=rows, seconds=time.time() - t0,
           note="CCT capped at 0.4 s (scan limit)")
json.dump(out, open(C.HERE / f"cct_{net}_{tag}.json", "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != "rows"}))
