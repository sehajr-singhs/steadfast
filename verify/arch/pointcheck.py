"""Pre-check before the table runs: proved time of the per-architecture certificate at the EXACT parameters of the EMT3
fixed-setting points (adapters/emt3/emt3_sound_<arch>.json), against the EMT critical clearing time found there.
A point is optimistic if the proved time exceeds the EMT CCT lower bound (bisection lo) by more than 1 ms.
Writes pointcheck_<arch>.json. Not a substitute for the EMT4 soundness sweep (that uses the exported tables)."""
import json, pathlib, sys, time
from multiprocessing import Pool
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cells_arch as ca


def one(pt):
    arch, x, h, d, p, vf = pt["arch"], 1.0 / pt["scr_exact"], pt["h"], pt["d"], pt["p"], pt["vf"]
    env = ca.envelopes(arch, x, x, p, p)
    pot = ca.potential(env, p, p)
    lo, hi = env["fault"][vf]
    lo = np.ascontiguousarray(np.where(np.isfinite(lo), lo, -1e3)); hi = np.ascontiguousarray(np.where(np.isfinite(hi), hi, 1e3))
    T = ca.box(h, h, d, d, p, p, lo, hi, pot)
    return dict(pt, proved_arch=T)


if __name__ == "__main__":
    arch = sys.argv[1]
    S = json.load(open(HERE.parents[1] / "adapters" / "emt3" / f"emt3_sound_{arch}.json"))["points"]
    R = json.load(open(HERE.parents[1] / "adapters" / "emt3" / f"emt3_closed_{arch}.json"))["runs"]
    sx = {r["cfg"]["scr"]: r["scr_exact"] for r in R}
    pts = []
    for p in S:
        if p["vf"] not in ca.VF_ or p.get("emt_cct") is None:
            continue
        lo = p.get("emt_cct_lb", 0.0 if p["emt_cct"] == 0.0 else None)
        pts.append(dict(arch=arch, scr=p["scr"], scr_exact=sx.get(p["scr"], p["scr"]), h=p["h"], d=p["d"], p=p["p"],
                        vf=p["vf"], emt_cct_lb=lo, emt_cct=p["emt_cct"], proved_generic=p["proved"]))
    t0 = time.time()
    with Pool(3) as pool:
        res = pool.map(one, pts)
    opt = [r for r in res if r["emt_cct_lb"] is not None and r["proved_arch"] > r["emt_cct_lb"] + 0.001]
    json.dump(dict(points=res, optimistic=len(opt), n=len(res), seconds=time.time() - t0), open(HERE / f"pointcheck_{arch}.json", "w"), indent=1)
    print(arch, "points", len(res), "optimistic", len(opt), "proved>0", sum(r["proved_arch"] > 0 for r in res))
    for r in opt[:20]:
        print("  OPT", {k: r[k] for k in ("scr", "h", "d", "p", "vf", "proved_arch", "emt_cct")})
