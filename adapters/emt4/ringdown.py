"""Small-signal ring-down of the swing mode in EMT (EMT4 fit data for the damping correction).

Fixed setting, no dither, a 5 ms dip to 0.7 pu at t = 4 s; the inverter frequency deviation from 4.05 s to 6 s is fitted
by a damped sinusoid (15 ms moving average, then the log of successive |f - 60| extrema at least 40 ms apart against time). The reduced model predicts decay rate
sigma = D / (4H) [1/s] and frequency f_n = sqrt(W0 K / 2H) / 2 pi. Writes ringdown.json."""
import json, sys, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from emtrun import run, HERE


def one(c):
    r, T = run(dict(arch=c[0], scr=c[1], h=c[2], d=c[3], p=c[4], policy="fixed", ev="sag", vf=0.7, tf=0.005, tpost=2.0),
               trace=True)
    t = T["t"]; f = T["f_inv"] - 60.0
    m = (t >= 4.05) & (t <= 6.0)
    k = np.ones(15) / 15.0                                   # 15 ms moving average: removes ADC noise and chatter
    tt, ff = t[m], np.convolve(f, k, "same")[m]
    pk = [i for i in range(1, len(ff) - 1) if abs(ff[i]) >= abs(ff[i - 1]) and abs(ff[i]) > abs(ff[i + 1]) and abs(ff[i]) > 2e-3]
    keep = []
    for i in pk:                                              # extrema at least 40 ms apart (swing modes below 12 Hz)
        if not keep or tt[i] - tt[keep[-1]] > 0.04:
            keep.append(i)
        elif abs(ff[i]) > abs(ff[keep[-1]]):
            keep[-1] = i
    pk = keep
    out = dict(arch=c[0], scr=c[1], H=c[2], D=c[3], P0=c[4], slipped=r["emt"]["slipped"], swing_deg=r["emt"]["max_swing_deg"])
    if len(pk) >= 4:
        a = np.polyfit(tt[pk], np.log(np.abs(ff[pk])), 1)
        out.update(sigma_emt=float(-a[0]), f_osc=float(0.5 / np.mean(np.diff(tt[pk]))), peaks=len(pk))
    else:
        out.update(sigma_emt=None, f_osc=None, peaks=len(pk))
    return out


if __name__ == "__main__":
    cfg = [(a, s, h, d, p) for a in ("droop", "dvoc") for s in (1.5, 3.0, 5.0, 10.0) for h in (0.5, 1.0, 2.0, 4.0)
           for d in (5.0, 10.0) for p in (0.4, 0.7)]
    t0 = time.time()
    with ThreadPoolExecutor(3) as ex:
        res = list(ex.map(one, cfg))
    json.dump(dict(what=__doc__, seconds=round(time.time() - t0, 1), runs=res), open(HERE / "ringdown.json", "w"), indent=1)
    print(len(res), time.time() - t0)
