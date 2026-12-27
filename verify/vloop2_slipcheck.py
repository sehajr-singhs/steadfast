"""Re-simulates every slip case listed in vloop2_sound.json and splits them by kind:
  no_equilibrium: the reduced model (E = h) has no stable equilibrium for that member (stiff grid, Vref = 1 pu);
  lost_sync:      the angle reached du of the reduced post-fault model;
  not_settled:    the angle stayed below du but was not within 0.05 rad of ds after 6 s (lightly damped);
and records the small-signal decay rate (max real eigenvalue of the linearized 3-state model at ds)."""
import json, pathlib
import numpy as np
from model import W0
from vloop2_sound import simulate, reduced_eq, h_pt, net

HERE = pathlib.Path(__file__).parent

if __name__ == "__main__":
    S = json.load(open(HERE / "vloop2_sound.json"))["cases"]
    out = {}
    for name, r in S.items():
        sc = r["slip_cases"]
        if not sc:
            continue
        kinds = []
        for Vf in sorted({c["Vf"] for c in sc}):
            q = [c for c in sc if c["Vf"] == Vf]
            a = lambda k: np.array([c[k] for c in q])
            ok, dmax, du = simulate(a("H"), a("D"), a("Xg"), a("tf"), a("tau"), Vf)
            ds, _ = reduced_eq(a("Xg"))
            for c, o, dm, u, s in zip(q, ok, dmax, du, ds):
                eig = None
                if np.isfinite(s):
                    e = 1e-6; E0 = h_pt(s, 1.0, c["Xg"])
                    Pd = (net(s + e, E0, 1.0, c["Xg"])[0] - net(s - e, E0, 1.0, c["Xg"])[0]) / (2 * e)
                    PE = (net(s, E0 + e, 1.0, c["Xg"])[0] - net(s, E0 - e, 1.0, c["Xg"])[0]) / (2 * e)
                    hd = (h_pt(s + e, 1.0, c["Xg"]) - h_pt(s - e, 1.0, c["Xg"])) / (2 * e)
                    A = np.array([[0, W0, 0], [-Pd / (2 * c["H"]), -c["D"] / (2 * c["H"]), -PE / (2 * c["H"])],
                                  [hd / c["tau"], 0, -1 / c["tau"]]])
                    eig = float(np.linalg.eigvals(A).real.max())
                kind = "no_equilibrium" if not np.isfinite(s) else ("lost_sync" if not dm < u else "not_settled")
                kinds.append(dict(c, kind=kind, dmax=float(dm), du=float(u), max_re_eig=eig, reproduced=bool(not o)))
        cnt = {k: sum(x["kind"] == k for x in kinds) for k in ("no_equilibrium", "lost_sync", "not_settled")}
        out[name] = dict(slips=r["slips"], listed=len(sc), counts=cnt, reproduced=sum(x["reproduced"] for x in kinds),
                         cases=kinds)
        print(name, cnt, flush=True)
    json.dump(out, open(HERE / "vloop2_slipcheck.json", "w"), indent=1)
