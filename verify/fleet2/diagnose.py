"""Step 1: why do 992 locally admitted combos fail as a fleet on the weak tie (sag to 0.05 pu, 20 ms)?

A. Statistics over all 2916 combos (verdicts recomputed with the fast kernel, identical to screen_weak.json, see
   check_fastsim.json): failure rate against the smallest H, the sum of H, the spread of D_i / H_i, the spread of the
   local natural frequencies, and per-inverter settings.
B. Trajectories of a sample of failing and passing combos: saturation timing per inverter (limiter engaged = |z| > IMAX),
   common-mode versus differential angle motion, which inverter leaves first.
C. Frozen-time eigen-analysis along each sampled post-fault trajectory: Jacobian of the full model (limiter mode as it is
   at that state) every 20 ms up to 4 s, the eigenvalue with the largest real part, and its participation factors grouped by
   inverter and by state (angle, frequency, filtered voltage). Also at the post-fault equilibrium.
Output: diagnose.json
"""
import json, time
import numpy as np
import common as C, fastsim as fs

S = C.setup("weak"); n = S["n"]; Z, Vth = S["Z"], S["Vth"]
x0, _ = fs.equilibrium(1.0, Z, Vth)
H, D = S["H"], S["D"]
t0 = time.time()
ok = C.run_fault(S, "sag 0.05", H, D, C.T_REQ)
fail = ~ok
print("fails", int(fail.sum()), time.time() - t0, flush=True)


def jac(x, h, d, Zc, Vc):
    k = len(x); J = np.zeros((k, k)); eps = 1e-7
    for q in range(k):
        xp = x.copy(); xp[q] += eps; xm = x.copy(); xm[q] -= eps
        J[:, q] = (fs.rhs_np(xp, 1.0, h, d, Zc, Vc) - fs.rhs_np(xm, 1.0, h, d, Zc, Vc)) / (2 * eps)
    return J


def zmag(x):
    d = x[:n]; vr = x[2 * n:3 * n]; vi = x[3 * n:]
    return np.hypot(np.cos(d) - vr, np.sin(d) - vi) / fs.XV


def table(key, vals):
    rows = []
    for v in np.unique(vals):
        m = vals == v
        rows.append(dict(value=float(v), combos=int(m.sum()), fail=int(fail[m].sum()), rate=float(fail[m].mean())))
    return rows


# ---------------- A. statistics
ratio = D / H
feat = dict(min_H=H.min(1), sum_H=H.sum(1), H_inv1=H[:, 0], H_inv2=H[:, 1], D_inv1=D[:, 0], D_inv2=D[:, 1],
            n_distinct_ratio=np.array([len(set(np.round(r, 6))) for r in ratio]),
            ratio_spread=np.round(ratio.max(1) / ratio.min(1), 6), min_ratio=np.round(ratio.min(1), 6),
            sum_D=D.sum(1), H_spread=H.max(1) / H.min(1))
stats = {k: table(k, v) for k, v in feat.items()}
# natural frequency of inverter i alone against its planning Thevenin source (small signal): Ks from the default
# equilibrium, omega_n = sqrt(W0 Ks / (2 H)), zeta = D / (2 sqrt(2 H W0 Ks))
Ks = []
for i in range(n):
    Zs, Vs = C.fm.reduce(inv=[C.fm.INV_BUS[i]])
    xs, _ = fs.equilibrium(1.0, Zs, Vs)
    J1 = jac(xs, np.array([3.0]), np.array([15.0]), Zs, Vs)
    # dP/ddelta through the full local loop: eliminate the filter states (quasi-static) -> -2H dwdot/ddelta
    A = J1; idx_v = [2, 3]
    Ared = A[1, 0] - A[1, idx_v] @ np.linalg.solve(A[np.ix_(idx_v, idx_v)], A[idx_v, 0])
    Ks.append(float(-Ared * 2 * 3.0))
Ks = np.array(Ks)
wn = np.sqrt(fs.W0 * Ks[None, :] / (2 * H)); zeta = D / (2 * np.sqrt(2 * H * fs.W0 * Ks[None, :]))
feat2 = dict(wn_spread=np.round(wn.max(1) / wn.min(1), 4), min_zeta=np.round(zeta.min(1), 4), min_wn=np.round(wn.min(1), 3))
for k, v in feat2.items():
    # binned
    q = np.quantile(v, [0, .2, .4, .6, .8, 1.0])
    rows = []
    for a, b in zip(q[:-1], q[1:]):
        m = (v >= a) & (v <= b)
        rows.append(dict(lo=float(a), hi=float(b), combos=int(m.sum()), fail=int(fail[m].sum()), rate=float(fail[m].mean()) if m.any() else None))
    stats[k] = rows
# separability: does any single threshold on a simple feature separate fail / pass?
sep = {}
for k, v in {**feat, **feat2}.items():
    v = np.asarray(v, float); best = (0, None, None)
    for th in np.unique(v):
        for sgn in (1, -1):
            pred_fail = sgn * v < sgn * th if sgn == 1 else v > th
            acc = float((pred_fail == fail).mean())
            if acc > best[0]: best = (acc, float(th), "fail if below" if sgn == 1 else "fail if above")
    sep[k] = dict(best_accuracy=best[0], threshold=best[1], rule=best[2])
print("stats done", time.time() - t0, flush=True)

# ---------------- B/C. trajectories
rng = np.random.default_rng(0)
fi = np.where(fail)[0]; pi_ = np.where(ok)[0]
samp = list(rng.choice(fi, 24, replace=False)) + list(rng.choice(pi_, 12, replace=False))
Zf, Vf = S["faults"]["sag 0.05"]
traj_rows = []
for b in samp:
    h, d = H[b], D[b]
    t, X = fs.trajectory(x0, 1.0, h, d, Zf, Vf, Z, Vth, C.T_REQ, T=8.0, every=8)
    good = np.isfinite(X).all(1)
    t, X = t[good], X[good]
    dev = X[:, :n] - x0[:n]
    zm = np.array([zmag(x) for x in X]); sat = zm > fs.IMAX
    # saturation timing per inverter
    sat_on = [float(t[np.argmax(sat[:, i])]) if sat[:, i].any() else None for i in range(n)]
    sat_off = []
    for i in range(n):
        if not sat[:, i].any(): sat_off.append(None); continue
        last = np.where(sat[:, i])[0][-1]
        sat_off.append(float(t[last]) if last < len(t) - 1 else "never (still saturated at end of record)")
    leave = np.abs(dev).max(1) > np.pi
    k_leave = int(np.argmax(leave)) if leave.any() else None
    cm = dev.mean(1); dm = np.abs(dev - cm[:, None]).max(1)
    # frozen-time eigen-analysis every 5 ms after clearing, up to 0.3 s or loss
    eig_rows = []
    kend = k_leave if k_leave is not None else len(t) - 1
    for k in range(0, kend, int(round(0.02 / (t[1] - t[0])))):
        if t[k] < C.T_REQ or t[k] > 4.0: continue
        J = jac(X[k], h, d, Z, Vth)
        w, Vr = np.linalg.eig(J); Lft = np.linalg.inv(Vr)
        j = int(np.argmax(w.real))
        p = np.abs(Vr[:, j] * Lft[j, :]); p = p / p.sum()
        eig_rows.append(dict(t=float(t[k]), max_real=float(w[j].real), imag=float(abs(w[j].imag)),
                             part_by_inverter=[float(p[[i, n + i, 2 * n + i, 3 * n + i]].sum()) for i in range(n)],
                             part_by_state=dict(angle=float(p[:n].sum()), freq=float(p[n:2 * n].sum()), vfilt=float(p[2 * n:].sum())),
                             saturated=sat[k].tolist(),
                             angle_dev=dev[k].tolist()))
    traj_rows.append(dict(combo=int(b), fleet_ok=bool(ok[b]), H=h.tolist(), D=d.tolist(),
                          sat_on_s=sat_on, sat_off_s=sat_off,
                          t_loss_s=float(t[k_leave]) if k_leave is not None else None,
                          first_to_leave=int(np.argmax(np.abs(dev[k_leave]))) + 1 if k_leave is not None else None,
                          max_common_mode_dev=float(np.abs(cm[:kend + 1]).max()), max_differential_dev=float(dm[:kend + 1].max()),
                          common_at_loss=float(cm[k_leave]) if k_leave is not None else None,
                          differential_at_loss=float(dm[k_leave]) if k_leave is not None else None,
                          dev_at_loss=dev[k_leave].tolist() if k_leave is not None else None,
                          frac_postfault_time_with_unstable_frozen_eig=float(np.mean([r["max_real"] > 0 for r in eig_rows])) if eig_rows else None,
                          frozen_eig=eig_rows))
    print(b, ok[b], h, d, "loss", traj_rows[-1]["t_loss_s"], "sat_off", sat_off, flush=True)

# equilibrium modes (post-fault = pre-fault network) for the sample
eq_modes = []
for b in samp[:6]:
    J = jac(x0, H[b], D[b], Z, Vth); w, Vr = np.linalg.eig(J); Lft = np.linalg.inv(Vr)
    o = np.argsort(-w.real)[:6]
    eq_modes.append(dict(combo=int(b), H=H[b].tolist(), D=D[b].tolist(),
                         modes=[dict(re=float(w[j].real), im=float(w[j].imag),
                                     part_by_inverter=[float(v) for v in (lambda p: [p[[i, n + i, 2 * n + i, 3 * n + i]].sum() for i in range(n)])(np.abs(Vr[:, j] * Lft[j, :]) / np.abs(Vr[:, j] * Lft[j, :]).sum())])
                                for j in o]))

fr = [r for r in traj_rows if not r["fleet_ok"]]; pr = [r for r in traj_rows if r["fleet_ok"]]
summary = dict(
    n_fail=int(fail.sum()), n_combos=len(fail),
    sample_fail=len(fr), sample_pass=len(pr),
    fail_with_pi_crossing=sum(r["t_loss_s"] is not None for r in fr),
    fail_without_pi_crossing_but_not_settled=sum(r["t_loss_s"] is None for r in fr),
    fail_loss_time_s=(lambda L_: dict(min=min(L_), median=float(np.median(L_)), max=max(L_)) if L_ else None)([r["t_loss_s"] for r in fr if r["t_loss_s"] is not None]),
    fail_common_over_differential_at_loss=(lambda L_: dict(median=float(np.median(L_)), min=float(min(L_))) if L_ else None)(
        [abs(r["common_at_loss"]) / max(r["differential_at_loss"], 1e-9) for r in fr if r["t_loss_s"] is not None]),
    fail_never_desaturates=sum(any(isinstance(s, str) for s in r["sat_off_s"]) for r in fr),
    pass_last_desat_s=[max([s for s in r["sat_off_s"] if isinstance(s, float)], default=None) for r in pr],
    fail_last_desat_s=[max([s for s in r["sat_off_s"] if isinstance(s, float)], default=None) if not any(isinstance(s, str) for s in r["sat_off_s"]) else "never" for r in fr],
    fail_first_to_leave_counts={str(i): sum(r["first_to_leave"] == i for r in fr) for i in range(1, n + 1)},
    fail_frac_unstable_frozen=[r["frac_postfault_time_with_unstable_frozen_eig"] for r in fr],
    pass_frac_unstable_frozen=[r["frac_postfault_time_with_unstable_frozen_eig"] for r in pr],
    pass_max_differential=float(max(r["max_differential_dev"] for r in pr)),
)
print(json.dumps(summary, indent=1))
json.dump(dict(fleet_ok_sag005=ok.astype(int).tolist(), network="weak", fault="sag 0.05", t_req=C.T_REQ, Ks_planning=Ks.tolist(), stats=stats, single_feature_separation=sep,
               summary=summary, trajectories=traj_rows, equilibrium_modes=eq_modes, seconds=time.time() - t0),
          open(C.HERE / "diagnose.json", "w"), indent=1)
