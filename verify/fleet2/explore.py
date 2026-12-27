"""Quick exploration (not a result): candidate controller options on a fixed random subset of the weak screen,
sag 0.05 pu for t_req and for the promise. Prints counts; output explore.json. The full screens are in rules.py."""
import json, sys, time
import numpy as np
import common as C, fastsim as fs

S = C.setup(sys.argv[1] if len(sys.argv) > 1 else "weak"); n = S["n"]
rng = np.random.default_rng(5)
idx = rng.choice(len(S["H"]), 300, replace=False)
H, D, tp = S["H"][idx], S["D"][idx], S["t_prom"][idx]
x0, _ = fs.equilibrium(1.0, S["Z"], S["Vth"])
print("eq |v|", np.hypot(x0[2 * n:3 * n], x0[3 * n:]).round(4), flush=True)
OPTS = {"none": [0, 0, 0, 0, 0, 0]}
for v1 in (0.5, 0.8, 0.95):
    OPTS[f"pv_0_{v1}"] = [1, 0.0, v1, 0, 0, 0]
for ith, kv in ((1.05, 1.0), (1.05, 3.0), (1.1, 3.0)):
    OPTS[f"vi_{ith}_{kv}"] = [2, 0, 0, ith, kv, 0]
for kp in (0.5, 2.0):
    OPTS[f"ip_{kp}"] = [4, 0, 0, 0, 0, kp]
if len(sys.argv) > 2:
    OPTS = {k: v for k, v in OPTS.items() if k in sys.argv[2].split(",")}
out = {}
for k, o in OPTS.items():
    o = np.array(o, float); t0 = time.time()
    xo, r = fs.equilibrium(1.0, S["Z"], S["Vth"], o)
    rec = dict(eq_res=r, eq_shift=float(np.abs(xo - x0).max()))
    for f in ("sag 0.05", "sag 0.3"):
        rec[f + " fail t_req"] = int((~C.run_fault(S, f, H, D, C.T_REQ, o, xo)).sum())
        rec[f + " fail promise"] = int((~C.run_fault(S, f, H, D, tp, o, xo)).sum())
    rec["bus inv1 fail t_req"] = int((~C.run_fault(S, "bus inv1", H, D, C.T_REQ, o, xo)).sum())
    rec["s"] = round(time.time() - t0, 1)
    out[k] = rec; print(k, rec, flush=True)
json.dump(out, open(C.HERE / f"explore_{S['name']}.json", "w"), indent=1)
