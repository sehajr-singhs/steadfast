"""SMIB experiments in OpenModelica with the C guard inside the model (SteadfastOMC.GuardedSMIB).

  python3 run_smib.py guardcheck   Modelica external-function guard vs the same guard through ctypes (random queries)
  python3 run_smib.py sound        faults at the guard's proved time minus 1 ms over SCR/interval x H x D x P0 x sag
  python3 run_smib.py closed       test-list tuner proposes (H, D); guarded vs unguarded; faults at t_req, true SCR

Slip = the angle reaches model.equilibria's post-fault unstable point du (event in the model), the repo's criterion.
Also recorded: not resettled (|delta(end) - ds| > 0.05 rad or |w(end)| > 1e-4)."""
import ctypes, json, subprocess, sys, time, os
from multiprocessing import Pool
import numpy as np
from omclib import build, run, versions, REPO, HERE, BUILD
sys.path.insert(0, str(REPO / "verify"))
import model as M

EXE = None
FILT = "time|delta|w|slipped|cctOut|cctPropOut|HOut|DOut|TfOut|admOut"
TF0 = 0.1


def exe():
    p = BUILD / "SteadfastOMC_GuardedSMIB" / "SteadfastOMC.GuardedSMIB"
    return p


def eq(P0, scr):
    ds, du = M.equilibria(np.array([P0]), np.array([1.0 / scr]))
    return float(ds[0]), float(du[0])


def sim(job):
    """job: dict of model parameters (+ 'scr_true'); returns a result dict."""
    P0, st = job["P0"], job["scr_true"]
    ds, du = eq(P0, st)
    par = dict(P0=P0, SCR=st, Vf=job["Vf"], tF=TF0, useD0="false", d0=ds, du=du, stopTime=TF0 + 4.0, stepSize=0.005,
               scr_lo=job["scr_lo"], scr_hi=job["scr_hi"], H_prop=job["H"], D_prop=job["D"], t_req=job.get("t_req", 0.0),
               faultMode=job.get("faultMode", 1), Tf_req=job.get("Tf_req", 0.04), H_fb=job.get("H_fb", 8.0),
               D_fb=job.get("D_fb", 40.0))
    out = f"/tmp/r{os.getpid()}.csv"
    r, log = run(exe(), {k: repr(v) if isinstance(v, float) else v for k, v in par.items()}, out)
    res = dict(job)
    if r is None:
        res["error"] = log[-300:]; return res
    res.update(ds=ds, du=du, cct=float(r["cctOut"][-1]), cct_prop=float(r["cctPropOut"][-1]), H_used=float(r["HOut"][-1]),
               D_used=float(r["DOut"][-1]), Tf=float(r["TfOut"][-1]), admitted=int(round(r["admOut"][-1])),
               slipped=bool(r["slipped"][-1] > 0.5), dmax=float(r["delta"].max()),
               unsettled=bool(abs(r["delta"][-1] - ds) > 0.05 or abs(r["w"][-1]) > 1e-4))
    return res


def pool_map(jobs):
    with Pool(3) as p:
        return p.map(sim, jobs, chunksize=8)


def guard_lib():
    so = BUILD / "libhfguard.so"
    subprocess.run(["gcc", "-O2", "-std=c99", "-shared", "-fPIC", "-o", str(so), str(REPO / "guard" / "steadfast_guard.c"), "-lm"], check=True)
    lib = ctypes.CDLL(str(so)); f = ctypes.c_float

    class Dec(ctypes.Structure):
        _fields_ = [("admitted", ctypes.c_int), ("cct_lb", f), ("proved", ctypes.c_int)]

    class Der(ctypes.Structure):
        _fields_ = [("proved", ctypes.c_int), ("p_max", f), ("p_cell_lo", f), ("H", f), ("D", f), ("cct_lb", f)]
    lib.hf_guard_admit_range.restype = Dec; lib.hf_guard_admit_range.argtypes = [f] * 5
    lib.hf_guard_derate.restype = Der; lib.hf_guard_derate.argtypes = [f] * 6

    def cct(lo, hi, p0, H, D):   # same rule as hfm_cct in hf_modelica.h
        best, ok = 0.0, 0
        if p0 == 1.0:
            d = lib.hf_guard_admit_range(lo, hi, H, D, 0.0)
            if d.proved: ok = 1; best = max(best, d.cct_lb)
        r = lib.hf_guard_derate(lo, hi, p0, H, D, 0.0)
        if r.proved and r.p_cell_lo <= np.float32(p0) <= r.p_max: ok = 1; best = max(best, r.cct_lb)
        return best, ok
    return cct


SCRS = [1.5, 1.75, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0, 20.0]
HS = [0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0]
DS = [5.0, 7.5, 10.0, 15.0, 20.0, 30.0, 40.0]
P0S = [0.4, 0.7, 1.0]
VF_PROVED = [0.05, 0.3, 0.5]
VF_BETWEEN = [0.15, 0.4]


def intervals():
    out = []
    for s in SCRS:
        out.append((s, 0.0, s, s, s))
        if s * 0.8 >= 1.5:
            for st in (s * 0.8, s, s * 1.2):
                out.append((s, 0.2, s * 0.8, s * 1.2, st))
    return out


def main_sound():
    jobs = []
    for (s, e, lo, hi, st) in intervals():
        for H in HS:
            for D in DS:
                for P0 in P0S:
                    vfs = VF_PROVED + (VF_BETWEEN if e == 0.0 else [])
                    for vf in vfs:
                        jobs.append(dict(scr_nom=s, scr_err=e, scr_lo=lo, scr_hi=hi, scr_true=st, H=H, D=D, P0=P0, Vf=vf,
                                         faultMode=1, t_req=0.0, H_fb=H, D_fb=D, sag_in_proof=vf in VF_PROVED))
    t0 = time.time(); res = pool_map(jobs); wall = time.time() - t0
    json.dump(dict(versions=versions(), wall_s=wall, dT=1e-3, rows=res), open(HERE / "omc_sound.json", "w"))
    tested = [r for r in res if "error" not in r and r["cct"] > 1e-3]
    print("runs", len(res), "errors", sum("error" in r for r in res), "tested", len(tested),
          "slips proved-sag", sum(r["slipped"] for r in tested if r["sag_in_proof"]),
          "slips between-sag", sum(r["slipped"] for r in tested if not r["sag_in_proof"]), "wall", wall)


def main_guardcheck():
    cct = guard_lib()
    rng = np.random.default_rng(3)
    jobs = []
    for _ in range(300):
        s = float(np.exp(rng.uniform(np.log(1.5), np.log(30)))); e = float(rng.choice([0.0, 0.05, 0.2, 0.4]))
        lo, hi = s * (1 - e), s * (1 + e)
        P0 = float(rng.choice([0.2, 0.35, 0.5, 0.62, 0.8, 0.95, 1.0]))
        jobs.append(dict(scr_lo=lo, scr_hi=hi, scr_true=s, H=float(rng.uniform(0.4, 8.2)), D=float(rng.uniform(4, 41)),
                         P0=P0, Vf=0.3, faultMode=0, Tf_req=0.0, t_req=0.0, H_fb=1.0, D_fb=10.0))
    res = pool_map(jobs)
    mism = []
    for r in res:
        if "error" in r: mism.append(dict(err=r["error"])); continue
        c, ok = cct(r["scr_lo"], r["scr_hi"], r["P0"], r["H"], r["D"])
        if abs(c - r["cct_prop"]) > 1e-7: mism.append(dict(q=[r["scr_lo"], r["scr_hi"], r["P0"], r["H"], r["D"]], omc=r["cct_prop"], ctypes=c))
    nz = sum(r.get("cct_prop", 0) > 0 for r in res)
    json.dump(dict(n=len(res), nonzero=nz, mismatches=mism), open(HERE / "omc_guardcheck.json", "w"), indent=1)
    print("queries", len(res), "nonzero", nz, "mismatches", len(mism))


TREQS = [0.02, 0.03, 0.04, 0.06]
SITES = [1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0]
ERRS = [0.0, 0.1, 0.2]
TUNE_H = HS
TUNE_D = 10.0


def tune_job(a):
    """Test-list tuner: smallest H in TUNE_H (D = TUNE_D) that rides the shallow 0.5 pu sag at t_req at the ESTIMATED SCR."""
    est, P0, treq = a
    for H in TUNE_H:
        r = sim(dict(scr_lo=est, scr_hi=est, scr_true=est, H=H, D=TUNE_D, P0=P0, Vf=0.5, faultMode=0, Tf_req=treq,
                     t_req=0.0, H_fb=H, D_fb=TUNE_D))
        if "error" not in r and not r["slipped"]:
            return H
    return TUNE_H[-1]


def main_closed():
    rng = np.random.default_rng(7)
    cct = guard_lib()
    sites = []
    for st in SITES:
        for e in ERRS:
            for P0 in (0.7, 1.0):
                for treq in TREQS:
                    u = float(rng.uniform(-e, e)); est = st / (1 + u)
                    sites.append(dict(scr_true=st, err=e, est=est, lo=est * (1 - e), hi=est * (1 + e), P0=P0, t_req=treq))
    with Pool(3) as p:
        tunedH = p.map(tune_job, [(s["est"], s["P0"], s["t_req"]) for s in sites])
    jobs = []
    pairs = [(h, d) for h in HS for d in DS]
    for s, Ht in zip(sites, tunedH):
        s["tuned"] = (Ht, TUNE_D)
        g = None
        for (h, d) in [(Ht, TUNE_D)] + [(h, d) for (h, d) in pairs if h >= Ht]:
            c, ok = cct(s["lo"], s["hi"], s["P0"], h, d)
            if ok and c >= s["t_req"]:
                g = (h, d); break
        s["guarded"] = g
        for pol, hd in (("tuner", s["tuned"]), ("guarded", g)):
            if hd is None: continue
            for vf in VF_PROVED:
                # the guard runs again inside the model: proposal hd, fallback = hd (fallback unused when admitted)
                jobs.append(dict(site=len(jobs), policy=pol, scr_lo=s["lo"], scr_hi=s["hi"], scr_true=s["scr_true"],
                                 H=hd[0], D=hd[1], H_fb=hd[0], D_fb=hd[1], P0=s["P0"], Vf=vf, faultMode=0,
                                 Tf_req=s["t_req"], t_req=s["t_req"], err=s["err"], est=s["est"]))
    res = pool_map(jobs)
    json.dump(dict(versions=versions(), sites=sites, rows=res, tune_D=TUNE_D), open(HERE / "omc_closed.json", "w"))
    for pol in ("tuner", "guarded"):
        rr = [r for r in res if r["policy"] == pol and "error" not in r]
        print(pol, "runs", len(rr), "slips", sum(r["slipped"] for r in rr), "admitted&slipped",
              sum(r["slipped"] and r["admitted"] == 1 for r in rr))
    print("no proved setting:", sum(s["guarded"] is None for s in sites), "of", len(sites))


if __name__ == "__main__":
    build("SteadfastOMC.GuardedSMIB", filt=FILT)
    {"sound": main_sound, "guardcheck": main_guardcheck, "closed": main_closed}[sys.argv[1]]()
