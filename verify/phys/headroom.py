"""Goal 1, energy part: proved ride-through time per (SCR cell, H cell, D cell, P0 cell) for each short-term current
limit Imax in IMAX_GRID applied during the fault (the limit returns to 1.2 pu at clearing, so the post-fault energy
certificate is the published one). Same proof as cells3d.py; only the fault-on limit changes (cellphys.c).
Combined with the thermal proof (thermal.json) in combine_headroom.py.

  python headroom.py A     rated power, SCR cells of cells3d.py A (nsub 16), depth 3   -> headroom_A.json
  python headroom.py B     P0 cells, coarser SCR cells (nsub 4), depth 2               -> headroom_B.json
"""
import json, sys, time
import numpy as np
import physcommon as pc
from thermal import IMAX_GRID

NPROC = int(__import__("os").environ.get("HF_NPROC", "3"))


def task(args):
    xl, xh, pl, ph, depth = args
    xl_, xh_, (pl_, ph_) = pc.inflate(xl, xh, pl, ph)
    pot = pc.potential_box(xl_, xh_, pl_, ph_)
    out = np.zeros((len(IMAX_GRID), len(pc.H_) - 1, len(pc.D_) - 1, len(pc.VF_))); boxes = 0
    for a, im in enumerate(IMAX_GRID):
        for j in range(len(pc.H_) - 1):
            for k in range(len(pc.D_) - 1):
                for v, vf in enumerate(pc.VF_):
                    f = lambda hl, hh, dl, dh: pc.box(hl, hh, dl, dh, xl_, xh_, pl_, ph_, vf, im, im, 0.0, pot)
                    out[a, j, k, v], n = pc.bab(f, pc.H_[j], pc.H_[j + 1], pc.D_[k], pc.D_[k + 1], depth)
                    boxes += n
    bracket = None if pot is None else dict(d0_lo=pot["d0_lo"], d0_hi=pot["d0_hi"], u_lo=pot["u_lo"])
    return out.tolist(), boxes, bracket


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "A"
    if which == "A":
        nsub, depth, p_edges = 16, 3, None
    else:
        nsub, depth, p_edges = 4, 2, [0.2, 0.4, 0.6, 0.8, 0.9, 1.0]
    xe = pc.x_edges(nsub)
    pcells = [(1.0, 1.0)] if p_edges is None else list(zip(p_edges[:-1], p_edges[1:]))
    jobs = [(xe[i], xe[i + 1], pl, ph, depth) for pl, ph in pcells for i in range(len(xe) - 1)]
    res, secs = pc.run_jobs(task, jobs, pc.HERE / (f"headroom_{which}" + ".ckpt"), NPROC)
    cell = np.array([r[0] for r in res]).reshape(len(pcells), len(xe) - 1, len(IMAX_GRID), len(pc.H_) - 1, len(pc.D_) - 1, len(pc.VF_))
    out = dict(x_edges=xe, scr_edges=[(1.0 / x if x > 0 else None) for x in xe], H=pc.H_, D=pc.D_, VF=pc.VF_,
               imax_grid=IMAX_GRID, p_edges=p_edges, nsub=nsub, max_depth=depth, dt=pc.DT, tmax=pc.TMAX,
               inflation=pc.INFL, boxes=int(sum(r[1] for r in res)), seconds=secs,
               brackets=[r[2] if len(r) > 2 else None for r in res],
               cell=cell.tolist(), env_cell=cell.min(axis=-1).tolist(),
               layout="cell[p][x][imax][H cell][D cell][sag]; env_cell = min over sag depths")
    json.dump(out, open(pc.HERE / f"headroom_{which}.json", "w"))
    print(f"wrote headroom_{which}.json: {cell.size} values, {out['boxes']} boxes, {out['seconds']:.0f}s")
