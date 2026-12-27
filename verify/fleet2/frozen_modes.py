"""Frozen-time stability of the current-limited mode: largest real part of the full-model Jacobian at the equilibrium
with every angle pushed forward by a shift (which drives inverters into the limit), default controller and current-limit
P foldback with several gains. H = 3, D = 15 on every inverter. Output: frozen_modes.json"""
import json
import numpy as np
import common as C, fastsim as fs

rows = []
for net in ("weak", "base"):
    S = C.setup(net); n = S["n"]; Z, Vth = S["Z"], S["Vth"]
    H = np.full(n, 3.0); D = np.full(n, 15.0)
    x0, _ = fs.equilibrium(1.0, Z, Vth)
    for kp in (0.0, 0.25, 0.5, 1.0, 2.0, 5.0):
        o = np.array([4, 0, 0, 0, 0, kp], float); pts = []
        for sh in (0.0, 0.02, 0.05, 0.1, 0.2):
            x = x0.copy(); x[:n] += sh
            J = np.zeros((4 * n, 4 * n))
            for q in range(4 * n):
                e = np.zeros(4 * n); e[q] = 1e-7
                J[:, q] = (fs.rhs_np(x + e, 1.0, H, D, Z, Vth, o) - fs.rhs_np(x - e, 1.0, H, D, Z, Vth, o)) / 2e-7
            d = x[:n]; m = np.hypot(np.sin(d) - x[3 * n:], np.cos(d) - x[2 * n:3 * n]) / fs.XV
            pts.append(dict(angle_shift=sh, modes="".join("L" if v > fs.IMAX else "u" for v in m), max_real=float(np.linalg.eigvals(J).real.max())))
        rows.append(dict(network=net, kp=kp, points=pts)); print(rows[-1], flush=True)
json.dump(dict(note="modes: L = current-limited, u = not; max_real in 1/s", rows=rows), open(C.HERE / "frozen_modes.json", "w"), indent=1)
