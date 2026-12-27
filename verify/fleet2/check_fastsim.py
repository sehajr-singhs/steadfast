"""Check the numba kernel against fleet_model.simulate (a few cases, exact numbers) and against every stored verdict
of verify/fleet/screen_weak.json and screen.json at t_req (all faults). Output: check_fastsim.json"""
import json, time, sys
import numpy as np
import common as C, fastsim as fs

out = {}
for name, fn in (("weak", "screen_weak.json"), ("base", "screen.json")):
    S = C.setup(name); fm = S["fm"]
    St = json.load(open(C.FLEET / fn))
    assert len(St["combos"]) == len(S["combos"])
    for r, h, d in zip(St["combos"], S["H"], S["D"]):
        assert r["H"] == h.tolist() and r["D"] == d.tolist()
    x0, _ = fs.equilibrium(1.0, S["Z"], S["Vth"])
    # a) exact comparison with the numpy model on 6 cases
    idx = np.linspace(0, len(S["H"]) - 1, 6).astype(int)
    Zf, Vf = S["faults"]["sag 0.05"]; B = len(idx)
    t0 = time.time()
    ok_np, mx_np, last_np = fm.simulate(np.tile(x0, (B, 1)), np.ones((B, 4)), S["H"][idx], S["D"][idx], np.tile(Zf, (B, 1, 1)),
                                        np.tile(Vf, (B, 1)), np.tile(S["Z"], (B, 1, 1)), np.tile(S["Vth"], (B, 1)), np.full(B, 0.02))
    t_np = time.time() - t0
    fs.simulate(np.tile(x0, (1, 1)), np.ones((1, 4)), S["H"][:1], S["D"][:1], Zf, Vf, S["Z"], S["Vth"], np.full(1, 0.02))  # compile
    t0 = time.time()
    ok_f, mx_f, last_f = fs.simulate(np.tile(x0, (B, 1)), np.ones((B, 4)), S["H"][idx], S["D"][idx], Zf, Vf, S["Z"], S["Vth"], np.full(B, 0.02))
    t_f = time.time() - t0
    keep = ok_np  # maxdev comparable only where the run went the full horizon
    rec = dict(n_exact_cases=int(B), verdicts_equal=bool((ok_np == ok_f).all()),
               max_abs_diff_lastdev_ok_cases=float(np.abs(last_np - last_f)[keep].max()) if keep.any() else None,
               max_abs_diff_maxdev_ok_cases=float(np.abs(mx_np - mx_f)[keep].max()) if keep.any() else None,
               seconds_numpy=t_np, seconds_numba=t_f)
    # b) every stored verdict at t_req
    t0 = time.time(); mism = {}; fails = {}
    for fname in C.FNAME:
        ok = C.run_fault(S, fname, S["H"], S["D"], C.T_REQ)
        stored = np.array([r["fleet_ok_t_req"][fname] for r in St["combos"]])
        mism[fname] = int((ok != stored).sum()); fails[fname] = int((~ok).sum())
        print(name, fname, "fails", fails[fname], "stored", int((~stored).sum()), "mismatch", mism[fname], round(time.time() - t0), flush=True)
    rec.update(fails_t_req=fails, mismatches_vs_stored=mism, seconds_full=time.time() - t0)
    out[name] = rec
    print(name, json.dumps(rec), flush=True)
json.dump(out, open(C.HERE / "check_fastsim.json", "w"), indent=1)
