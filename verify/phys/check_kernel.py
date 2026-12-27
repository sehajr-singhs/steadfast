"""cellphys.c with limit 1.2 pu and no disturbance must give exactly cellkern.c (the published kernel).
Also: a wider limit interval or a disturbance can only lower the proved time (sanity, not a proof)."""
import json, time
import numpy as np
import physcommon as pc
from cells3d import box_cct_c, kernel as kern0

assert kern0() is not None
rng = np.random.default_rng(1)
xe = pc.x_edges(16)
n = same = mono = 0; worst = 0.0; t0 = time.time()
for _ in range(60):
    i = int(rng.integers(len(xe) - 1)); xl, xh = xe[i], xe[i + 1]
    pl, ph = (1.0, 1.0) if rng.random() < 0.5 else (lambda p: (p, p + 0.05))(float(rng.choice([0.2, 0.5, 0.75, 0.95])))
    pot = pc.potential_box(xl, xh, pl, ph)
    for _k in range(6):
        j = int(rng.integers(4)); kk = int(rng.integers(3)); vf = float(rng.choice(pc.VF_))
        h0, h1 = sorted(rng.uniform(pc.H_[j], pc.H_[j + 1], 2)); d0, d1 = sorted(rng.uniform(pc.D_[kk], pc.D_[kk + 1], 2))
        a = box_cct_c(h0, h1, d0, d1, xl, xh, pl, ph, vf, pot)
        b = pc.box(h0, h1, d0, d1, xl, xh, pl, ph, vf, 1.2, 1.2, 0.0, pot)
        c = pc.box(h0, h1, d0, d1, xl, xh, pl, ph, vf, 1.0, 1.2, 0.05, pot)
        n += 1; same += int(a == b); worst = max(worst, abs(a - b)); mono += int(c <= b)
out = dict(boxes=n, identical_to_cellkern=same, max_abs_diff=worst, wider_limit_and_ripple_not_higher=mono,
           seconds=time.time() - t0)
json.dump(out, open(pc.HERE / "check_kernel.json", "w"), indent=1)
print(out)
