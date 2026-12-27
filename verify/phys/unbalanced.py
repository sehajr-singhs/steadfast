"""Goal 2: unbalanced faults (SLG, LL, LLG) in positive and negative sequence, dual-sequence current limit, and the
2-omega power ripple as a bounded disturbance in the energy certificate.

Fault model. As in model.py, a fault is a dip of the Thevenin source. For an unbalanced fault the source dips per
phase with characteristic voltage V (Bollen's sag types), seen by the inverter behind a delta winding (no zero sequence):
    SLG  (type B without zero sequence):  V1 = (2 + V)/3,  |V2| = (1 - V)/3
    LL   (type C):                        V1 = (1 + V)/2,  |V2| = (1 - V)/2
    LLG  (type E without zero sequence):  V1 = (1 + 2V)/3, |V2| = (1 - V)/3
    balanced (type A):                    V1 = V,          V2 = 0
V runs over the same depths as the balanced study (0.05, 0.3, 0.5).

Inverter in negative sequence: zero internal negative-sequence EMF behind the same virtual impedance R + j XV
(as a voltage source behind reactance does), so the demanded negative-sequence current is
    I2_dem = |V2| / |R + j (XV + Xg)|.
Dual-sequence limiter, peak form:  |I1| + |I2| <= Imax.  This is the variant that bounds every phase current:
the phase-a current is I1 e^{j..} + I2 e^{-j..} and its peak over phases and time is exactly |I1| + |I2|. The circular
variant |I1|^2 + |I2|^2 <= Imax^2 allows phase peaks up to sqrt(2) Imax, so it does not protect the switches.
Allocation (grid codes ask for negative-sequence current in unbalanced faults): the negative sequence gets
    |I2| = min(I2_dem, KAPPA Imax)
and the positive-sequence loop keeps its circular limiter with the remaining budget  I1max = Imax - |I2|.
KAPPA = 0.5 is the main case; KAPPA = 0 (no negative-sequence injection) is a sensitivity run.

Power seen by the swing equation: measured at the internal EMF, as model.py does. With a positive-sequence EMF E and
currents I1, I2, p(t) = Re(E conj I1) + E |I2| cos(2 w t + phi): the mean is the positive-sequence power and the
2-omega ripple has amplitude E |I2| (no low-pass filter assumed). The certificate treats the ripple as an arbitrary
disturbance |d(t)| <= Pr = E |I2|max during the fault. After clearing V2 = 0, so I2 = 0, the ripple is gone and the
limit is back to Imax = 1.2 pu: the post-fault certificate is the published one.

Proof per box (cellphys.c): fault-on source V1, fault-on limit I1max in [Imax - I2hi, Imax - I2lo] over the Xg box
(sliced, Lipschitz pad in the limit), disturbance Pr. Rated power, the 80 SCR cells and 12 (H, D) cells of
cells3d.py A, depth 3.   python unbalanced.py [kappa]  -> unbalanced_k{kappa}.json
"""
import json, sys, time
import numpy as np
import physcommon as pc

IMAX_U = 1.2
FAULTS = ["SLG", "LL", "LLG"]
NPROC = int(__import__("os").environ.get("HF_NPROC", "3"))


def seq(fault, V):
    if fault == "SLG":
        return (2 + V) / 3, (1 - V) / 3
    if fault == "LL":
        return (1 + V) / 2, (1 - V) / 2
    if fault == "LLG":
        return (1 + 2 * V) / 3, (1 - V) / 3
    if fault == "BAL":
        return V, 0.0
    raise ValueError(fault)


def i2_dem(v2, x):
    return v2 / abs(complex(pc.R, pc.XV + x))


def limits(fault, V, xl, xh, kappa, imax=IMAX_U):
    """(V1, I1max interval, ripple bound Pr, I2 interval) for every Xg in [xl, xh]."""
    v1, v2 = seq(fault, V)
    i2lo = min(i2_dem(v2, xh), kappa * imax); i2hi = min(i2_dem(v2, xl), kappa * imax)
    return v1, (imax - i2hi, imax - i2lo), pc.E * i2hi, (i2lo, i2hi)


def task(args):
    xl, xh, kappa, depth = args
    xl_, xh_, (pl_, ph_) = pc.inflate(xl, xh, 1.0, 1.0)
    pot = pc.potential_box(xl_, xh_, pl_, ph_)
    out = np.zeros((len(FAULTS), len(pc.H_) - 1, len(pc.D_) - 1, len(pc.VF_))); boxes = 0
    for a, ft in enumerate(FAULTS):
        for v, V in enumerate(pc.VF_):
            v1, (i1lo, i1hi), Pr, _ = limits(ft, V, xl_, xh_, kappa)
            for j in range(len(pc.H_) - 1):
                for k in range(len(pc.D_) - 1):
                    f = lambda hl, hh, dl, dh: pc.box(hl, hh, dl, dh, xl_, xh_, pl_, ph_, v1, i1lo, i1hi, Pr, pot)
                    out[a, j, k, v], n = pc.bab(f, pc.H_[j], pc.H_[j + 1], pc.D_[k], pc.D_[k + 1], depth)
                    boxes += n
    bracket = None if pot is None else dict(d0_lo=pot["d0_lo"], d0_hi=pot["d0_hi"], u_lo=pot["u_lo"])
    return out.tolist(), boxes, bracket


if __name__ == "__main__":
    kappa = float(sys.argv[1]) if len(sys.argv) > 1 else 0.5
    nsub, depth = 16, (3 if kappa > 0 else 2)
    xe = pc.x_edges(nsub)
    jobs = [(xe[i], xe[i + 1], kappa, depth) for i in range(len(xe) - 1)]
    res, secs = pc.run_jobs(task, jobs, pc.HERE / (f"unbalanced_k{kappa:g}" + ".ckpt"), NPROC)
    cell = np.array([r[0] for r in res])                     # [x][fault][H][D][V]
    out = dict(kappa=kappa, imax=IMAX_U, faults=FAULTS, x_edges=xe, scr_edges=[(1.0 / x if x > 0 else None) for x in xe],
               H=pc.H_, D=pc.D_, VF=pc.VF_, nsub=nsub, max_depth=depth, dt=pc.DT, tmax=pc.TMAX, inflation=pc.INFL,
               boxes=int(sum(r[1] for r in res)), seconds=secs,
               brackets=[r[2] for r in res],
               cell=cell.tolist(), env_cell=cell.min(axis=-1).tolist(),
               layout="cell[x][fault][H cell][D cell][char. voltage]; env_cell = min over char. voltages")
    json.dump(out, open(pc.HERE / f"unbalanced_k{kappa:g}.json", "w"))
    print(f"wrote unbalanced_k{kappa:g}.json: {cell.size} values, {out['boxes']} boxes, {out['seconds']:.0f}s")
