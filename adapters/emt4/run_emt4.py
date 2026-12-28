"""Drive the EMT4 host (build/emt4_generic.exe; guard with the per-architecture tables and the ramp rule) and write JSON.

  python run_emt4.py sound  [arch]   fixed settings, balanced sags: proved time (arch tables, exact Thevenin SCR, the
                                     run's own P0), a fault 1 ms shorter, and the EMT CCT by bisection (6 steps).
                                     Points: the EMT3 points (same SCR, H, D, P0, Vf) and a fresh random set (seed 4)
                                     -> emt4_sound_<arch>.json
  python run_emt4.py ramp   [arch]   no fault; P held at 0.5 pu, then the setting switched in and a 0.5 pu/s ramp to the
                                     target; pre-fault slip counted against the guard's ramp rule -> emt4_ramp_<arch>.json
  python run_emt4.py closed [arch]   the EMT3 closed loop (static, tuner, steadfast, oracle; t_req 150 and 40 ms) with the
                                     guard on the per-architecture tables and the ramp rule -> emt4_closed_<arch>.json
Every number comes from a host run. At most 3 host processes at a time. OpenIBR is not rerun (its tables and guard path
are unchanged from EMT3)."""
import ctypes, json, math, os, pathlib, random, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

HERE = pathlib.Path(__file__).resolve().parent
B = HERE / "build"
REPO = HERE.parents[1]
E3 = REPO / "adapters" / "emt3"
sys.path.insert(0, str(E3))
import run_emt3 as r3            # noqa: E402  (EVENTS, SCRS, static settings, static_p)

WORKERS = 3
RETRIES = []


def run_one(cfg):
    env = dict(os.environ); env["PATH"] = r"C:\msys64\ucrt64\bin;" + env["PATH"]
    env.update({("EMT_" + k.upper()): str(v) for k, v in cfg.items()})
    for _ in range(3):
        try:
            out = subprocess.run([str(B / "emt4_generic.exe")], env=env, capture_output=True, text=True, timeout=300)
            break
        except subprocess.TimeoutExpired:
            RETRIES.append(dict(cfg))
    else:
        raise RuntimeError(f"timed out 3 times: {cfg}")
    if out.returncode != 0:
        raise RuntimeError(f"host failed {cfg}: {out.stderr[-400:]}")
    r = json.loads(out.stdout.strip().splitlines()[-1]); r["cfg"] = cfg
    return r


def run_many(cfgs, fn=run_one):
    with ThreadPoolExecutor(WORKERS) as ex:
        return list(ex.map(fn, cfgs))


# ---------------- soundness ----------------
def sound_points(arch):
    pts = [dict(p, set="emt3_points") for p in r3.sound_points(arch)]
    rng = random.Random(4)
    for _ in range(240):
        pts.append(dict(arch=arch, scr=round(math.exp(rng.uniform(math.log(1.5), math.log(12.0))), 3),
                        h=round(rng.uniform(0.5, 8.0), 3), d=round(rng.uniform(5.0, 40.0), 2), p=round(rng.uniform(0.2, 1.0), 3),
                        vf=rng.choice([0.05, 0.3, 0.5]), set="random"))
    return pts


def sound_one(pt):
    base = {k: v for k, v in pt.items() if k != "set"}
    base = dict(base, policy="fixed", ev="sag", tpost=2.0)
    probe = run_one(dict(base, tf=0.001))
    T = probe["decision"]["cct_used_true_scr"]
    res = dict(pt, proved=T, prefault_slip=probe["emt"]["prefault_slip"], prefault_ok=probe["emt"]["prefault_ok"], runs=1)
    if probe["emt"]["prefault_slip"]:
        return res
    slip = lambda tf: run_one(dict(base, tf=round(tf, 5)))["emt"]["slipped"]
    lo, hi = 0.0, 0.6
    if T is not None and T > 0.0015:
        s = slip(T - 0.001); res["runs"] += 1
        res["at_proved_minus_1ms_slipped"] = s
        if s: hi = T - 0.001
        else: lo = T - 0.001
    if pt.get("set") == "random":
        return res
    if probe["emt"]["slipped"]:
        res.update(emt_cct=0.0); return res
    if lo > 0 or hi == 0.6:
        res["runs"] += 1
        if not slip(0.6):
            res.update(emt_cct=">=0.6", emt_cct_lb=0.6); return res
    for _ in range(6):
        m = 0.5 * (lo + hi); res["runs"] += 1
        if slip(m): hi = m
        else: lo = m
    res.update(emt_cct=round(lo, 4), emt_cct_lb=round(lo, 4), emt_cct_ub=round(hi, 4))
    return res


def sound(arch):
    t0 = time.time(); res = run_many(sound_points(arch), sound_one)
    json.dump(dict(what=f"{arch}: fixed settings, balanced grid-EMF sags; proved time from the per-architecture tables at "
                        "the exact Thevenin SCR and the run's P0 (cct_used_true_scr); slip = angle swing > 180 deg",
                   seconds=round(time.time() - t0, 1), retries=RETRIES, points=res),
              open(HERE / f"emt4_sound_{arch}.json", "w"), indent=1)
    print(f"sound {arch}: {len(res)} points in {time.time() - t0:.0f} s")


# ---------------- ramp rule check ----------------
class Dec(ctypes.Structure):
    _fields_ = [("admitted", ctypes.c_int), ("cct_lb", ctypes.c_float), ("proved", ctypes.c_int)]


def guard_lib():
    lib = ctypes.CDLL(str(B / "hfg.dll"))
    lib.hf_guard_ramp_dmin.restype = ctypes.c_float
    lib.hf_guard_ramp_dmin.argtypes = [ctypes.c_int] + [ctypes.c_float] * 4
    return lib


def ramp(arch):
    lib = guard_lib(); aid = 1 if arch == "droop" else 2
    cfgs = []
    for scr in (1.5, 2.0, 3.0, 5.0, 10.0):
        for p in (0.6, 0.8, 1.0):
            for h in (0.5, 1.0, 2.0, 4.0, 8.0):
                for d in (5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 40.0):
                    cfgs.append(dict(arch=arch, scr=scr, h=h, d=d, p=p, policy="fixed", ev="none", t0=8.0, tpost=0.0,
                                     phold=0.5, thold=3.0, tsw=3.0, hcomm=8.0, dcomm=40.0))
    t0 = time.time(); res = run_many(cfgs)
    for r in res:
        c = r["cfg"]
        # the rule at the run's exact Thevenin SCR (a point interval)
        r["ramp_dmin"] = float(lib.hf_guard_ramp_dmin(aid, r["scr_exact"], r["scr_exact"], c["p"], c["h"]))
        r["rule_admits"] = c["d"] >= r["ramp_dmin"]
    json.dump(dict(what=f"{arch}: P held at 0.5 pu to 3 s with (8, 40), then (H, D) switched in and a 0.5 pu/s ramp to P; "
                        "no fault; prefault_slip = lost synchronism before 8 s", seconds=round(time.time() - t0, 1),
                   runs=res), open(HERE / f"emt4_ramp_{arch}.json", "w"), indent=1)
    print(f"ramp {arch}: {len(res)} runs in {time.time() - t0:.0f} s")


# ---------------- closed loop ----------------
def closed(arch):
    st = json.load(open(E3 / "emt3_static.json"))["generic"]
    cfgs = []
    for scr in r3.SCRS:
        for e in r3.EVENTS:
            ev = {k: v for k, v in e.items() if k != "name"}
            com = dict(arch=arch, scr=scr, static_h=st["H"], static_d=st["D"], static_p=r3.static_p(scr), tpost=4.0, **ev)
            cfgs.append(dict(com, policy="static"))
            for treq in (0.15, 0.04):
                for pol in ("tuner", "steadfast", "oracle"):
                    cfgs.append(dict(com, policy=pol, treq=treq))
    t0 = time.time(); res = run_many(cfgs)
    for r in res:
        r["event_name"] = next(e["name"] for e in r3.EVENTS if all(r["cfg"].get(k) == v for k, v in e.items() if k != "name"))
    json.dump(dict(what=f"{arch}: closed loop as EMT3, guard on the per-architecture tables + ramp rule", static=st,
                   events=r3.EVENTS, scrs=r3.SCRS, seconds=round(time.time() - t0, 1), retries=RETRIES, runs=res),
              open(HERE / f"emt4_closed_{arch}.json", "w"), indent=1)
    print(f"closed {arch}: {len(res)} runs in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    what = sys.argv[1]; archs = sys.argv[2:] or ["droop", "dvoc"]
    for a in archs:
        dict(sound=sound, ramp=ramp, closed=closed)[what](a)
