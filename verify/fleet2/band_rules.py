"""Step 2a/2c: pure admission rules scored on the full screens (no new simulation).

Data: default controller verdicts from verify/fleet/screen.json and screen_weak.json (reproduced by the fast kernel,
check_fastsim.json); foldback verdicts from rules_<net>_<tag>.json. A combo FAILS if the fleet fails any of the 7
faults at t_req (same definition as the screen's combos_fail_any_fault); SAFE otherwise.
(a) Coherent damping band: each guard admits its own (H_i, D_i) only if D_i / H_i is in [a_min, a_max]. Band chosen
    on a random half of the weak-tie combos (seed 0): zero failures on that half, most safe combos kept, then
    validated on the held-out half and applied to both ties in full.
(a') Best possible local admission set (upper bound for ANY rule that looks only at the inverter's own setting and
    own snapped planning SCR): exhaustive search over every admission subset A_SCR of the cell centres per snapped SCR
    (weak tie: SCR 3.0 for inverters 1 and 3, SCR 2.0 for inverters 2 and 4), keeping the combos in A x A x A x A with
    zero failures and the most combos. The SCR 3.0 subset is then also applied on the base tie (inverters 2 and 4 snap
    to SCR 3.0 there; inverters 1 and 3 snap to 5.0 and keep everything).
(c) Band on top of a foldback controller.
Output: band_rules.json
"""
import json, itertools, pathlib, sys
import numpy as np
import common as C

HERE = C.HERE
out = {}


def load(net):
    St = json.load(open(C.FLEET / ("screen.json" if net == "base" else "screen_weak.json")))
    H = np.array([c["H"] for c in St["combos"]]); D = np.array([c["D"] for c in St["combos"]])
    fail = np.array([not c["fleet_ok"] for c in St["combos"]])
    failp = np.array([not all(c["fleet_ok_promise"].values()) for c in St["combos"]])
    return St, H, D, fail, failp


data = {net: load(net) for net in ("base", "weak")}
ratios = sorted({round(d / h, 6) for net in data for h, d in zip(data[net][1].ravel(), data[net][2].ravel())})
out["ratio_values"] = ratios


def band_mask(H, D, lo, hi):
    r = np.round(D / H, 6)
    return ((r >= lo) & (r <= hi)).all(1)


# (a) band chosen on half of the weak combos
St, H, D, fail, failp = data["weak"]
rng = np.random.default_rng(0)
perm = rng.permutation(len(H)); tr = np.zeros(len(H), bool); tr[perm[:len(H) // 2]] = True
best = None; table = []
for lo, hi in itertools.combinations_with_replacement(ratios, 2):
    m = band_mask(H, D, lo, hi)
    f_tr = int((m & tr & fail).sum()); k_tr = int((m & tr & ~fail).sum())
    table.append(dict(a_min=lo, a_max=hi, train_fail=f_tr, train_safe_kept=k_tr))
    if f_tr == 0 and (best is None or k_tr > best[2]):
        best = (lo, hi, k_tr)
res_a = dict(train_combos=int(tr.sum()), train_safe=int((tr & ~fail).sum()), train_fail=int((tr & fail).sum()))
if best is not None:
    lo, hi, _ = best
    res_a["band"] = [lo, hi]
    for split, sel in (("train", tr), ("heldout", ~tr), ("all", np.ones(len(H), bool))):
        m = band_mask(H, D, lo, hi)
        res_a[f"weak_{split}"] = dict(combos=int(sel.sum()), safe=int((sel & ~fail).sum()), fail=int((sel & fail).sum()),
                                      kept=int((m & sel).sum()), kept_fail=int((m & sel & fail).sum()), kept_safe=int((m & sel & ~fail).sum()),
                                      kept_fail_promise=int((m & sel & failp).sum()))
    Sb, Hb, Db, fb_, fbp = data["base"]
    m = band_mask(Hb, Db, lo, hi)
    res_a["base_all"] = dict(combos=len(Hb), safe=int((~fb_).sum()), kept=int(m.sum()), kept_fail=int((m & fb_).sum()),
                             kept_safe=int((m & ~fb_).sum()))
# least-failing band that keeps at least half of the safe weak combos (to show the trade-off)
cands = [t for t in table if t["train_safe_kept"] >= 0.5 * res_a["train_safe"]]
res_a["best_band_keeping_half_train_safe"] = min(cands, key=lambda t: (t["train_fail"], -t["train_safe_kept"])) if cands else None
res_a["bands_with_zero_train_fail"] = [t for t in table if t["train_fail"] == 0]
out["band"] = res_a

# (a') best local admission subsets on weak
adm = St["admitted"]
set3 = [(a["H"], a["D"]) for a in adm[0]]; set2 = [(a["H"], a["D"]) for a in adm[1]]
idx3 = {s: j for j, s in enumerate(set3)}; idx2 = {s: j for j, s in enumerate(set2)}
code = np.array([[idx3[(h[0], d[0])], idx2[(h[1], d[1])], idx3[(h[2], d[2])], idx2[(h[3], d[3])]] for h, d in zip(H, D)])
bit3 = 1 << code[:, [0, 2]]; bit2 = 1 << code[:, [1, 3]]
need3 = bit3[:, 0] | bit3[:, 1]; need2 = bit2[:, 0] | bit2[:, 1]
f3, f2 = need3[fail], need2[fail]
bestx = None
for m3 in range(1, 1 << len(set3)):
    ok3 = (f3 & ~m3) == 0               # failing combos whose SCR3 settings are all inside m3
    c3 = bin(m3).count("1")
    for m2 in range(1, 1 << len(set2)):
        if np.any(ok3 & ((f2 & ~m2) == 0)):
            continue
        kept = c3 ** 2 * bin(m2).count("1") ** 2
        if bestx is None or kept > bestx[0]:
            bestx = (kept, m3, m2)
kept, m3, m2 = bestx
A3 = [set3[j] for j in range(len(set3)) if m3 >> j & 1]; A2 = [set2[j] for j in range(len(set2)) if m2 >> j & 1]
Sb, Hb, Db, fb_, fbp = data["base"]
inA3 = lambda h, d: (h, d) in A3
mb = np.array([inA3(h[1], d[1]) and inA3(h[3], d[3]) for h, d in zip(Hb, Db)])
out["best_local_admission"] = dict(
    weak=dict(A_scr3=A3, A_scr2=A2, kept=kept, kept_safe=kept, safe_total=int((~fail).sum()), combos=len(H),
              note="exhaustive over all subset pairs; kept combos have zero failures by construction"),
    base_with_scr3_subset=dict(kept=int(mb.sum()), combos=len(Hb), kept_fail=int((mb & fb_).sum()), safe_total=int((~fb_).sum())))

# (b)/(c) foldback runs, alone and with the band
fbk = {}
for p in sorted(HERE.glob("rules_*_*.json")):
    R = json.load(open(p)); net = R["network"]
    okr = np.array(R["ok_req"], bool); okp = np.array(R["ok_prom"], bool)
    f = ~okr.all(1); fp = ~okp.all(1)
    _, Hn, Dn, fdef, _ = data[net]
    rec = dict(network=net, tag=R["tag"], opts=R["opts"], eq_shift=R["eq_shift"], combos=len(f), fail_any_fault=int(f.sum()),
               fail_promise_any_sag=int(fp.sum()), solo_fail_any=R["solo_fail_any"], interaction_any=R["interaction_any"],
               kept=len(f), default_safe=int((~fdef).sum()))
    if "band" in res_a:
        m = band_mask(Hn, Dn, *res_a["band"])
        rec["with_band"] = dict(kept=int(m.sum()), fail=int((m & f).sum()), fail_promise=int((m & fp).sum()))
    fbk[p.stem] = rec
out["foldback"] = fbk
json.dump(out, open(HERE / "band_rules.json", "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != "band"}, indent=1))
print(json.dumps({k: v for k, v in res_a.items() if k != "bands_with_zero_train_fail"}, indent=1))
