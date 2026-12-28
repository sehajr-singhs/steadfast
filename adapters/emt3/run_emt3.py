"""Drive the EMT3 hosts (build/emt3_generic.exe, build/emt3_openibr.exe) and write JSON results next to this file.

  python run_emt3.py static    the static OEM-proxy settings (from the guard tables) -> emt3_static.json
  python run_emt3.py sound     per architecture: fault at the proved time minus 1 ms and the EMT critical clearing time
                               by bisection, fixed settings, balanced sags -> emt3_sound_<arch>.json
  python run_emt3.py closed_pcomm1   the estimator policies again with commissioning at 1.0 pu (no ramp after an admit)
  python run_emt3.py closed    closed loop: static / tuner / steadfast / oracle over SCR x the full fault set
                               -> emt3_closed_<arch>.json
Every number in the result files comes from a run of an emt3 host; this script only chooses inputs, collects and counts.
At most 3 host processes at a time.
"""
import ctypes, json, os, pathlib, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

HERE = pathlib.Path(__file__).resolve().parent
B = HERE / "build"
REPO = HERE.parents[1]
WORKERS = 3
RETRIES = []
ARCHS = ["openibr", "droop", "dvoc"]


def run_one(cfg):
    exe = B / ("emt3_openibr.exe" if cfg["arch"] == "openibr" else "emt3_generic.exe")
    env = dict(os.environ)
    env["PATH"] = r"C:\msys64\ucrt64\bin;" + env["PATH"]
    env.update({("EMT_" + k.upper()): str(v) for k, v in cfg.items()})
    for _ in range(3):
        try:
            out = subprocess.run([str(exe)], env=env, capture_output=True, text=True, timeout=240)
            break
        except subprocess.TimeoutExpired:
            RETRIES.append(dict(cfg))
    else:
        raise RuntimeError(f"timed out 3 times: {cfg}")
    if out.returncode != 0:
        raise RuntimeError(f"host failed {cfg}: {out.stderr[-400:]}")
    r = json.loads(out.stdout.strip().splitlines()[-1])
    r["cfg"] = cfg
    return r


def run_many(cfgs, fn=run_one):
    with ThreadPoolExecutor(WORKERS) as ex:
        return list(ex.map(fn, cfgs))


# ---------------- static OEM-proxy settings ----------------
SCR_MIN_MW = 3.0   # curtail so that SCR in MW terms (SC MVA / P) stays >= 3: my threshold choice, see RESULT_EMT3.md


def static_settings():
    class Dec(ctypes.Structure):
        _fields_ = [("admitted", ctypes.c_int), ("cct_lb", ctypes.c_float), ("proved", ctypes.c_int)]
    lib = ctypes.CDLL(str(B / "hfg.dll"))
    lib.hf_guard_admit_range.restype = Dec
    lib.hf_guard_admit_range.argtypes = [ctypes.c_float] * 5
    Hs, Ds = [0.5, 1.0, 2.0, 4.0, 8.0], [5.0, 10.0, 20.0, 40.0]
    best = max(((lib.hf_guard_admit_range(1.5, 1.5, h, d, 0.0).cct_lb, -h, -d) for h in Hs for d in Ds))
    gen = dict(H=-best[1], D=-best[2], cct_at_scr_1p5=round(best[0], 4),
               rule="(H, D) with the largest proved CCT at the weakest table SCR (1.5), P0 = 1; ties: lowest H, D")
    t = json.load(open(REPO / "adapters" / "openibr" / "sil" / "build" / "tables.json"))
    c = t["cct_min_over_vf"][0]
    bi = max(((c[i][j], -t["H"][i], -t["D"][j]) for i in range(len(t["H"])) for j in range(len(t["D"]))))
    oi = dict(H=-bi[1], D=-bi[2], cct_at_scr_2=bi[0],
              rule="(H, D) with the largest certified CCT at the weakest OpenIBR table SCR (2), P = 1; ties: lowest H, D")
    out = dict(generic=gen, openibr=oi, curtailment=f"P = min(1, SCR / {SCR_MIN_MW}) from the planning (nominal) SCR",
               current_limit_pu=1.2)
    json.dump(out, open(HERE / "emt3_static.json", "w"), indent=1)
    return out


def static_p(scr):
    return round(min(1.0, scr / SCR_MIN_MW), 4)


# ---------------- soundness / tightness ----------------
def sound_points(arch):
    pts = []
    if arch == "openibr":
        for s in (2.2, 3.3, 5.5, 10.0):
            for h in (1.0, 2.5, 5.0):
                for d in (1.0, 2.0, 4.0):
                    for vf in (0.0, 0.05, 0.3, 0.5):
                        pts.append(dict(arch=arch, scr=s, h=h, d=d, p=1.0, vf=vf))
    else:
        for s in (1.5, 2.0, 3.0, 5.0, 10.0):
            for h, d in ((0.5, 5.0), (0.5, 40.0), (1.0, 10.0), (2.0, 20.0), (4.0, 5.0), (8.0, 40.0)):
                for p in (1.0, 0.7, 0.4):
                    for vf in (0.0, 0.05, 0.3, 0.5):
                        pts.append(dict(arch=arch, scr=s, h=h, d=d, p=p, vf=vf))
    return pts


def sound_one(pt):
    tmax = 1.0 if pt["arch"] == "openibr" else 0.6
    base = dict(pt, policy="fixed", ev="sag", tpost=2.0)
    probe = run_one(dict(base, tf=0.001))
    T = probe["decision"]["cct_used_true_scr"]
    runs = [probe]
    pre_bad = probe["emt"]["prefault_slip"]
    res = dict(pt, proved=T, prefault_slip=pre_bad, prefault_ok=probe["emt"]["prefault_ok"])
    slip = lambda tf: (runs.append(run_one(dict(base, tf=round(tf, 5)))) or runs[-1]["emt"]["slipped"])
    if pre_bad:
        res.update(at_proved=None, emt_cct=None, runs=len(runs)); return res
    lo, hi = 0.0, tmax
    if T is not None and T > 0.0015:
        s = slip(T - 0.001)
        res["at_proved_minus_1ms_slipped"] = s
        if s: hi = T - 0.001
        else: lo = T - 0.001
    if probe["emt"]["slipped"]:
        res.update(emt_cct=0.0, runs=len(runs)); return res
    if lo > 0 or hi == tmax:
        if not slip(tmax):
            res.update(emt_cct=f">={tmax}", emt_cct_lb=tmax, runs=len(runs)); return res
    for _ in range(6):
        m = 0.5 * (lo + hi)
        if slip(m): hi = m
        else: lo = m
    res.update(emt_cct=round(lo, 4), emt_cct_lb=round(lo, 4), emt_cct_ub=round(hi, 4), runs=len(runs))
    return res


def sound(arch):
    t0 = time.time()
    res = run_many(sound_points(arch), sound_one)
    json.dump(dict(what=f"{arch}: fixed settings, balanced grid-EMF sags; proved time from the guard tables at the exact "
                        "Thevenin SCR; EMT critical clearing time by bisection (slip = angle swing > 180 deg)",
                   seconds=round(time.time() - t0, 1), retries=RETRIES, points=res),
              open(HERE / f"emt3_sound_{arch}.json", "w"), indent=1)
    print(f"sound {arch}: {len(res)} points in {time.time() - t0:.0f} s")


# ---------------- closed loop ----------------
EVENTS = [
    dict(ev="sag", vf=0.0, tf=0.15, name="ZVRT 0 pu 150 ms"),
    dict(ev="sag", vf=0.05, tf=0.04, name="sag 0.05 pu 40 ms"), dict(ev="sag", vf=0.05, tf=0.15, name="sag 0.05 pu 150 ms"),
    dict(ev="sag", vf=0.3, tf=0.04, name="sag 0.3 pu 40 ms"), dict(ev="sag", vf=0.3, tf=0.15, name="sag 0.3 pu 150 ms"),
    dict(ev="sag", vf=0.5, tf=0.04, name="sag 0.5 pu 40 ms"), dict(ev="sag", vf=0.5, tf=0.15, name="sag 0.5 pu 150 ms"),
    dict(ev="slg", tf=0.15, rf=0.01, name="SLG at PCC 150 ms"), dict(ev="ll", tf=0.15, rf=0.01, name="LL at PCC 150 ms"),
    dict(ev="jump", jump=25.0, name="phase jump +25 deg"), dict(ev="jump", jump=-25.0, name="phase jump -25 deg"),
    dict(ev="rocof", rocof=5.0, df=0.2, name="+5 Hz/s to +0.2 Hz"), dict(ev="rocof", rocof=5.0, df=-0.2, name="-5 Hz/s to -0.2 Hz"),
    dict(ev="rocof", rocof=5.0, df=1.0, name="+5 Hz/s to +1 Hz"), dict(ev="rocof", rocof=5.0, df=-1.0, name="-5 Hz/s to -1 Hz"),
    dict(ev="b2b", vf=0.3, tf=0.15, gap=0.6, name="two 0.3 pu 150 ms sags 0.6 s apart"),
    dict(ev="b2b", vf=0.0, tf=0.15, gap=0.6, name="two 0 pu 150 ms sags 0.6 s apart"),
]
SCRS = [1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0]


def closed(arch, st, pcomm=None):
    s = st["openibr" if arch == "openibr" else "generic"]
    cfgs = []
    for scr in SCRS:
        for e in EVENTS:
            ev = {k: v for k, v in e.items() if k != "name"}
            com = dict(arch=arch, scr=scr, static_h=s["H"], static_d=s["D"], static_p=static_p(scr), tpost=4.0, **ev)
            if pcomm is None: cfgs.append(dict(com, policy="static"))
            else: com["pcomm"] = pcomm
            for treq in (0.15, 0.04):
                for pol in ("tuner", "steadfast", "oracle"):
                    cfgs.append(dict(com, policy=pol, treq=treq))
    t0 = time.time()
    res = run_many(cfgs)
    for r in res:
        r["event_name"] = next(e["name"] for e in EVENTS if all(r["cfg"].get(k) == v for k, v in e.items() if k != "name"))
    json.dump(dict(what=f"{arch}: closed loop, estimator + tuner + guard decide at the commit (static: fixed setting "
                        "and planning curtailment); one EMT run per (SCR, event, policy, t_req)",
                   static=s, events=EVENTS, scrs=SCRS, seconds=round(time.time() - t0, 1), retries=RETRIES, runs=res),
              open(HERE / (f"emt3_closed_{arch}.json" if pcomm is None else f"emt3_closed_{arch}_pcomm{pcomm:g}.json"), "w"), indent=1)
    print(f"closed {arch}: {len(res)} runs in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    what = sys.argv[1]
    archs = sys.argv[2:] or ARCHS
    if what == "static":
        print(json.dumps(static_settings(), indent=1))
    elif what == "sound":
        for a in archs: sound(a)
    elif what == "closed":
        st = static_settings()
        for a in archs: closed(a, st)
    elif what == "closed_pcomm1":   # sensitivity: commissioning at 1.0 pu, so an admitted P = 1 setting is not followed by a ramp
        st = static_settings()
        for a in (sys.argv[2:] or ["droop", "dvoc"]): closed(a, st, pcomm=1.0)
