"""Fit and validate the reduced models (reduced.py) against the EMT forced-slip probes (adapters/emt4/probe.py).

Fit set: probe_all.json (SCR 1.5, 3, 10; P0 1.0 and 0.4; Vg 1.0, 0.5, 0.3, 0.05; both sweep directions).
Held-out validation set: probe_val.json (SCR 2 and 5, P0 0.7). Only the dVOC chatter mode has fitted parameters; the
droop model has none (every number is a controller or plant constant), so for droop both sets are validation.

dVOC chatter mode: per grid-voltage level Vg, a constant effective impedance Zc (2 real parameters) replaces the
virtual impedance (a describing-function stand-in for the limit cycle), fitted by least squares on angle bins with
limiter duty > 0.6 (bins with lower duty mix the normal and chatter modes and lie between the two curves, which the min/max envelopes cover) and angle in [-0.5, 3.0] rad. margin_lo / margin_hi: the largest amount an EMT bin mean (any duty, angle in [0, 3.0]) falls
below min(chatter fit, no-VI curve where its current is below ith) / rises above the max of the two, over the FIT set,
plus 0.02 pu. The post-fault lower curve uses
(fit - margin_lo); the fault band uses [fit - margin_lo, fit + margin_hi].
pre_current_max: the normal (no-VI) mode counts as a valid pre-fault state only up to this converter current
(0.95 ith = 1.045 pu); the probes show limiter activity starting at about 1.05 to 1.09 pu (checked below).
Writes fit_reduced.json.
"""
import json, pathlib, sys
import numpy as np
from scipy.optimize import least_squares

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import reduced as rd

PR = HERE.parents[1] / "adapters" / "emt4"
LO, HI = -0.5, 3.0


def load(name):
    out = []
    for o in json.load(open(PR / name))["probes"]:
        b = np.array(o["bins"])
        d = (b[:, 0] + np.pi) % (2 * np.pi) - np.pi                       # wrap to [-pi, pi)
        o["d"] = d; o["P"] = b[:, 1]; o["duty"] = b[:, 4]
        out.append(o)
    return out


def droop_check(probes):
    rows = []
    for o in probes:
        if o["arch"] != "droop":
            continue
        Xg = 1.0 / o["scr"]
        m = (o["d"] >= LO) & (o["d"] <= HI)
        M = rd.droop_modes(o["d"][m], Xg, o["p0"], o["vf"])
        PV, okV = M["V"]; Pe = o["P"][m]; du = o["duty"][m]
        uns = (du < 0.05) & okV
        sat = du > 0.95
        # in limiting the EMT is in one of the C modes: score the closer consistent one (the sweep history decides).
        # Only forward sweeps (sign +1) enter the limit the way a post-fault forward swing does; backward sweeps enter
        # it on the negative side with a different frozen integrator (a branch the forward-swing proof does not use).
        cands = [np.where(M[k][1], M[k][0], np.nan) for k in ("Cf", "Cs") if k in M]
        with np.errstate(all="ignore"):
            err_c = np.nanmin(np.abs(np.array(cands) - Pe), axis=0) if cands else np.full(Pe.shape, np.nan)
            low_c = np.nanmin(np.array(cands), axis=0) - Pe if cands else np.full(Pe.shape, np.nan)
        if o["sign"] < 0:
            err_c[:] = np.nan; low_c[:] = np.nan
        late = o["d"][m] < 0.0                    # forward sweep bins below 0 rad come after a full turn
        err_c[late] = np.nan; low_c[late] = np.nan
        rows.append(dict(scr=o["scr"], p0=o["p0"], vf=o["vf"], sign=o["sign"],
                         n_unsat=int(uns.sum()), V_rms=float(np.sqrt(np.mean((PV[uns] - Pe[uns]) ** 2))) if uns.any() else None,
                         V_max=float(np.max(np.abs(PV[uns] - Pe[uns]))) if uns.any() else None,
                         n_sat=int((sat & np.isfinite(err_c)).sum()),
                         C_rms=float(np.sqrt(np.nanmean(err_c[sat] ** 2))) if (sat & np.isfinite(err_c)).any() else None,
                         C_max=float(np.nanmax(err_c[sat])) if (sat & np.isfinite(err_c)).any() else None,
                         C_emt_below_lowest_max=float(np.nanmax(low_c[sat])) if (sat & np.isfinite(low_c)).any() else None))
    return rows


def droop_margins(fitp, valp):
    """Per Vg: the largest amount an EMT bin mean (forward sweeps, angle in [0, 3.0], any duty) falls below the lowest
    model curve that is consistent there (V, Cf, Cs), plus 0.02 pu. The droop model has no fitted constants; this
    margin is the only number taken from the probes, and it lowers the post-fault curve and the fault band."""
    out = dict(margin={}, val_below_max={}, val_inside={})
    for vf in (1.0, 0.5, 0.3, 0.05):
        def below(probes):
            r = []
            for o in probes:
                if o["arch"] != "droop" or o["vf"] != vf or o["sign"] < 0:
                    continue
                m = (o["d"] >= 0.0) & (o["d"] <= HI)
                M = rd.droop_modes(o["d"][m], 1.0 / o["scr"], o["p0"], vf)
                low = np.min([np.where(M[k][1], M[k][0], np.inf) for k in M], axis=0)
                ok = np.isfinite(low)
                r.append((low - o["P"][m])[ok])
            return np.concatenate(r)
        b = below(fitp); v = below(valp)
        mg = float(max(b.max(), 0.0)) + 0.02
        k = str(vf)
        out["margin"][k] = mg; out["val_below_max"][k] = float(v.max()); out["val_inside"][k] = float(np.mean(v <= mg))
    return out


def dvoc_bins(probes, vf):
    out = []
    for o in probes:
        if o["arch"] != "dvoc" or abs(o["vf"] - vf) > 1e-9:
            continue
        m = (o["d"] >= LO) & (o["d"] <= HI) & (o["duty"] > 0.6)
        out.append((1.0 / o["scr"], o["d"][m], o["P"][m], o))
    return out


def dvoc_env_bins(probes, vf):
    """Every bin with angle in [0, HI] (all duties), for the margins of the envelope actually used."""
    out = []
    for o in probes:
        if o["arch"] != "dvoc" or abs(o["vf"] - vf) > 1e-9:
            continue
        m = (o["d"] >= 0.0) & (o["d"] <= HI)
        out.append((1.0 / o["scr"], o["d"][m], o["P"][m], o))
    return out


def model_ch(z, bins, vf):
    return [rd.dvoc_qs(d, Xg, vf, zc=complex(z[0], z[1]))[0] for Xg, d, P, _ in bins]


def fit_dvoc(fitp, valp):
    res = dict(zc={}, margin_lo={}, margin_hi={}, rms_fit={}, rms_val={}, val_inside={}, val_bins={}, fit_bins={},
               val_below_max={}, val_above_max={})
    for vf in (1.0, 0.5, 0.3, 0.05):
        B = dvoc_bins(fitp, vf)
        f = lambda z: np.concatenate([m - P for m, (Xg, d, P, _) in zip(model_ch(z, B, vf), B)])
        s = least_squares(f, x0=[0.5, 0.8], bounds=([0.0, 0.0], [5.0, 5.0]))
        r = f(s.x)
        z = complex(s.x[0], s.x[1])

        def resid(bins):
            lo_r, hi_r = [], []
            for Xg, d, P, _ in bins:
                Pc = rd.dvoc_qs(d, Xg, vf, zc=z)[0]
                Pn, In, _ = rd.dvoc_qs(d, Xg, vf, vi=False)
                ok = In <= rd.DVOC["ith"]
                lo_r.append(np.minimum(Pc, np.where(ok, Pn, np.inf)) - P)     # > 0: EMT below the lower curve
                hi_r.append(P - np.maximum(Pc, np.where(ok, Pn, -np.inf)))    # > 0: EMT above the upper curve
            return np.concatenate(lo_r), np.concatenate(hi_r)
        flo, fhi = resid(dvoc_env_bins(fitp, vf))
        mlo = float(max(np.max(flo), 0.0)) + 0.02; mhi = float(max(np.max(fhi), 0.0)) + 0.02
        vlo, vhi = resid(dvoc_env_bins(valp, vf))
        V = dvoc_bins(valp, vf)
        rv = np.concatenate([m - P for m, (Xg, d, P, _) in zip(model_ch(s.x, V, vf), V)])
        k = str(vf)
        res["zc"][k] = [float(s.x[0]), float(s.x[1])]
        res["margin_lo"][k] = mlo; res["margin_hi"][k] = mhi
        res["rms_fit"][k] = float(np.sqrt(np.mean(r ** 2))); res["rms_val"][k] = float(np.sqrt(np.mean(rv ** 2)))
        res["fit_bins"][k] = int(r.size); res["val_bins"][k] = int(rv.size)
        res["val_inside"][k] = float(np.mean((vlo <= mlo) & (vhi <= mhi)))
        res["val_below_max"][k] = float(np.max(vlo)); res["val_above_max"][k] = float(np.max(vhi))
    return res


def dvoc_pre_check(probes):
    """Limiter duty against the model's no-VI current, unsaturated part of every Vg = 1 probe."""
    I, du = [], []
    for o in probes:
        if o["arch"] != "dvoc" or o["vf"] != 1.0:
            continue
        _, In, _ = rd.dvoc_qs(o["d"], 1.0 / o["scr"], 1.0, vi=False)
        I.append(In); du.append(o["duty"])
    I = np.concatenate(I); du = np.concatenate(du)
    edges = [0.9, 0.95, 1.0, 1.045, 1.07, 1.1, 1.15]
    return [dict(I_lo=a, I_hi=b, bins=int(((I >= a) & (I < b)).sum()),
                 duty_mean=float(du[(I >= a) & (I < b)].mean()) if ((I >= a) & (I < b)).any() else None)
            for a, b in zip(edges[:-1], edges[1:])]


if __name__ == "__main__":
    fitp, valp = load("probe_all.json"), load("probe_val.json")
    out = dict(what=__doc__, angle_range=[LO, HI],
               droop=dict(fit_set=droop_check(fitp), val_set=droop_check(valp)) | droop_margins(fitp, valp),
               dvoc=fit_dvoc(fitp, valp) | dict(pre_current_max=0.95 * rd.DVOC["ith"],
                                               pre_check=dvoc_pre_check(fitp + valp)))
    json.dump(out, open(HERE / "fit_reduced.json", "w"), indent=1)
    for k in ("fit_set", "val_set"):
        r = out["droop"][k]
        print("droop", k, "V rms max", max(x["V_rms"] or 0 for x in r), "V max", max(x["V_max"] or 0 for x in r),
              "C rms max", max(x["C_rms"] or 0 for x in r), "C max", max(x["C_max"] or 0 for x in r),
              "EMT below lowest C max", max(x["C_emt_below_lowest_max"] or -9 for x in r))
    print("droop margins", out["droop"]["margin"], "val below max", out["droop"]["val_below_max"], out["droop"]["val_inside"])
    print(json.dumps({k: v for k, v in out["dvoc"].items() if k != "pre_check"}))
    print(out["dvoc"]["pre_check"])
