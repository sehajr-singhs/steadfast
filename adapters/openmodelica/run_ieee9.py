"""Multi-machine test: the GFM (Steadfast VSM) replaces generator 2 of OpenIPSL's IEEE 9-bus system (SteadfastOMC.IEEE9GFM).

For each tie reactance Xtie and GFM rating Sn (P0 = 85 MW / Sn), the equivalent SCR at the GFM terminal is computed from
the network (ieee9_eq.py, machines at x1d and at x1q). The C guard gets the SCR interval [0.9 min, 1.1 max] and returns
the proved time for each (H, D) at P0 (same rule as the Modelica wrapper). Faults: shunt faults at buses 3..9, bolted
or X = 0.05 pu, from t = 0.5 s for the proved time minus 1 ms (and, for a sensitivity subset, 2x and 4x the proved time).
Loss of synchronism of the GFM: |GFM angle - machine COI angle| moves by pi or more from its pre-fault value.
Machine separation: |delta_gen1 - delta_gen3| moves by pi or more. Writes omc_ieee9.json."""
import json, sys, time, os
from multiprocessing import Pool
import numpy as np
from omclib import build, run, versions, REPO, HERE, BUILD
import ieee9_eq as Q
from run_smib import guard_lib
sys.path.insert(0, str(REPO / "verify"))
import model as M

FILT = "time|gfm.theta|gfm.w|gfm.Iabs|vG|gen1.gen.delta|gen3.gen.delta|gen1.gen.w|gen3.gen.w"
EXE = BUILD / "SteadfastOMC_IEEE9GFM" / "SteadfastOMC.IEEE9GFM"
TF0 = 0.5
XTIES = [0.0, 0.1, 0.2, 0.3, 0.45]
SNS = [85e6, 85e6 / 0.7]
HS = [0.5, 1.0, 2.0, 4.0, 8.0]
DS = [5.0, 20.0, 40.0]
FAULTS = [(b, 0.0, x) for b in ("3", "4", "5", "6", "7", "8", "9") for x in (0.001, 0.05)]


def sim(job):
    par = dict(Sn_gfm=job["Sn"], Xtie=job["Xtie"], H_gfm=job["H"], D_gfm=job["D"], faultBus=int(job["bus"]),
               faultR=0.0, faultX=job["fX"], tF=TF0, Tf=job["Tf"], stopTime=TF0 + 3.0)
    out = f"/tmp/n{os.getpid()}.csv"
    r, log = run(EXE, {k: repr(v) if isinstance(v, float) else v for k, v in par.items()}, out)
    res = dict(job)
    if r is None:
        res["error"] = log[-300:]; return res
    t = r["time"]
    coi = (12.8 * r["gen1.gen.delta"] + 47.28 * r["gen3.gen.delta"]) / (12.8 + 47.28)
    rel = r["gfm.theta"] - coi; rel = rel - rel[0]
    dsm = r["gen1.gen.delta"] - r["gen3.gen.delta"]; dsm = dsm - dsm[0]
    pre = t < TF0
    res.update(prefault_drift=float(np.abs(rel[pre]).max()), max_rel=float(np.abs(rel).max()), final_rel=float(rel[-1]),
               slip_gfm=bool(np.abs(rel).max() >= np.pi), slip_sm=bool(np.abs(dsm).max() >= np.pi),
               max_dsm=float(np.abs(dsm).max()), min_vG=float(r["vG"].min()), max_I=float(r["gfm.Iabs"].max()),
               final_dw=float(r["gfm.w"][-1] - ((12.8 * (r["gen1.gen.w"][-1] - 1) + 47.28 * (r["gen3.gen.w"][-1] - 1)) / 60.08)))
    return res


def main():
    build("SteadfastOMC.IEEE9GFM", filt=FILT, openipsl=True)
    cct = guard_lib()
    cases, jobs = [], []
    for xt in XTIES:
        for sn in SNS:
            P0 = round(85e6 / sn, 6)
            eqv = Q.equivalent(xt, sn, FAULTS)
            lo, hi = 0.9 * eqv["scr_min"], 1.1 * eqv["scr_max"]
            ds, du = M.equilibria(np.array([P0]), np.array([1 / eqv["scr_min"]]))
            Vt = Q.PF["3"][0] * np.exp(1j * Q.PF["3"][1]); I = np.conj((Q.P2 + 1j * Q.P2 * 0 + 1j * Q.Q2) / Vt)
            VG = Vt + 1j * max(xt, 1e-6) * I; E = abs(VG + 1j * 0.15 * (Q.SB / sn) * I)
            case = dict(Xtie=xt, Sn=sn, P0=P0, eq=eqv, scr_lo=lo, scr_hi=hi, E=float(E), smib_margin=float(du[0] - ds[0]), settings=[])
            for H in HS:
                for D in DS:
                    c, ok = cct(lo, hi, P0, H, D)
                    case["settings"].append(dict(H=H, D=D, cct=c, proved=ok))
                    if not ok or c <= 1e-3:
                        continue
                    mults = [None] + ([2.0, 4.0] if (H, D) in ((1.0, 20.0), (4.0, 20.0)) else [])
                    for (b, _, fx) in FAULTS:
                        for m in mults:
                            jobs.append(dict(case=len(cases), Xtie=xt, Sn=sn, P0=P0, H=H, D=D, bus=b, fX=fx, cct=c,
                                             Tf=(c - 1e-3) if m is None else c * m, mult=m,
                                             Vf_eq=min(v["sag"][f"{b}:{fx}"]["Vf_eq"] for v in eqv["rows"].values())))
            cases.append(case)
    print("jobs", len(jobs), flush=True)
    t0 = time.time()
    with Pool(3) as p:
        res = p.map(sim, jobs, chunksize=4)
    json.dump(dict(versions=versions(), wall_s=time.time() - t0, cases=cases, rows=res), open(HERE / "omc_ieee9.json", "w"))
    sound = [r for r in res if r["mult"] is None and "error" not in r]
    print("proved-time runs", len(sound), "GFM slips", sum(r["slip_gfm"] for r in sound), "SM slips", sum(r["slip_sm"] for r in sound),
          "errors", sum("error" in r for r in res))
    for m in (2.0, 4.0):
        rr = [r for r in res if r["mult"] == m and "error" not in r]
        print(f"{m}x runs", len(rr), "GFM slips", sum(r["slip_gfm"] for r in rr))


if __name__ == "__main__":
    main()
