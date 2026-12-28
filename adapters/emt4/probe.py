"""Quasi-static P(delta) probes of the EMT hosts (EMT4 fit data).

The controller frequency is forced to a small constant slip (ctrl_slip hook in ctrl.c) from t = 3 s, so the angle
between the inverter and the grid EMF sweeps slowly through a full turn while the grid EMF is held at Vg (1 pu, or a
sustained sag that starts at 3 s). Every other loop (voltage PI, current PI, limiter, dVOC voltage dynamics, power
filters) runs unchanged. Records the controller's own measured power, the converter current magnitude and the limiter
flag against the angle. Pre-fault operation at P0 sets the droop voltage-PI integrator that freezes in current limiting.
"""
import json, sys, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from emtrun import run, HERE

SLIP = 0.0015          # pu: 0.566 rad/s, one turn in 11.1 s


def probe(arch, scr, p0, vf, sign=1, slip=SLIP):
    turn = 2 * np.pi / (slip * 2 * np.pi * 60)
    t0 = 3.0
    cfg = dict(arch=arch, scr=scr, p=p0, h=2.0, d=20.0, policy="fixed", hcomm=2.0, dcomm=20.0, tsw=0.0,
               probe_slip=sign * slip, probe_t0=t0, probe_t1=t0 + turn, t0=t0 if vf < 1 else 50.0,
               ev="sag" if vf < 1 else "none", vf=vf if vf < 1 else 1.0, tf=turn + 1.0, tpost=0.0)
    if vf >= 1:
        cfg["ev"] = "none"
    r, T = run(cfg, trace=True, timeout=900)
    t = T["t"]; m = (t >= t0 + 0.05) & (t < t0 + turn)
    out = dict(arch=arch, scr=scr, p0=p0, vf=vf, sign=sign, slip=sign * slip, scr_exact=r["scr_exact"],
               delta=T["ang"][m].tolist(), pm=T["pm"][m].tolist(), sat=T["sat"][m].tolist(),
               dbg=[T["d%d" % j][m].tolist() for j in range(8)], vpcc=T["vpcc"][m].tolist())
    return out


if __name__ == "__main__":
    which = sys.argv[1]
    jobs = []
    if which == "all":          # fit set
        for arch in ("droop", "dvoc"):
            for scr in (1.5, 3.0, 10.0):
                for p0 in (1.0, 0.4):
                    for vf in (1.0, 0.5, 0.3, 0.05):
                        for sign in (1, -1):
                            jobs.append((arch, scr, p0, vf, sign))
    elif which == "val":        # held-out validation set: other SCRs and P0
        for arch in ("droop", "dvoc"):
            for scr in (2.0, 5.0):
                for p0 in (0.7,):
                    for vf in (1.0, 0.5, 0.3, 0.05):
                        for sign in (1, -1):
                            jobs.append((arch, scr, p0, vf, sign))
    t0 = time.time()
    with ThreadPoolExecutor(3) as ex:
        res = list(ex.map(lambda a: probe(*a), jobs))
    (HERE / "build").mkdir(exist_ok=True)
    json.dump(dict(what=__doc__, slip=SLIP, seconds=round(time.time() - t0, 1), probes=res),
              open(HERE / "build" / f"probe_{which}_raw.json", "w"))
    # compact copy for the repo: 0.02 rad bins of the angle (mean, min, max of the controller power, limiter duty)
    comp = []
    for o in res:
        d = np.array(o["delta"]); pm = np.array(o["pm"]); s = np.array(o["sat"]); v = np.array(o["dbg"][0])
        pe = pm / (v * v) if o["arch"] == "dvoc" else pm
        b = np.floor(d / 0.02).astype(int)
        rows = []
        for k in np.unique(b):
            m = b == k
            if m.sum() < 3: continue
            rows.append([round((k + 0.5) * 0.02, 4), round(float(pe[m].mean()), 4), round(float(pe[m].min()), 4),
                         round(float(pe[m].max()), 4), round(float(s[m].mean()), 3), int(m.sum())])
        comp.append({k: o[k] for k in ("arch", "scr", "p0", "vf", "sign", "slip", "scr_exact")} | dict(
            cols=["delta_bin_centre", "P_mean", "P_min", "P_max", "limiter_duty", "samples"], bins=rows))
    json.dump(dict(what=__doc__ + "\nCompact: 0.02 rad angle bins. P is the controller's power (dVOC: p / v^2).",
                   slip=SLIP, seconds=round(time.time() - t0, 1), probes=comp), open(HERE / f"probe_{which}.json", "w"))
    print(len(res), "probes", time.time() - t0)
