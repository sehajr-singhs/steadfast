"""Thevenin equivalent of the IEEE9GFM network seen from the GFM terminal bus BG (network data as in IEEE9GFM.mo).

Machines: Norton shunts 1/(j x) with x = x1d or x1q (Order4 transient reactances); loads: constant impedance at their
power-flow voltage (OpenIPSL VoltageDependent with alpha = 2 is exactly constant impedance); line shunts B are half
susceptances (OpenIPSL PwLine). Pre-fault: Zth, open-circuit Vth. During a fault (shunt R + jX at bus k, bolted = 1e-6):
Zth_f and Vth_f with the machine EMFs held at their pre-fault transient values (classical first-swing assumption).
SCR on the GFM base = (S_b / Sn) / |Zth|. Equivalent sag = |Vth_f| / |Vth|."""
import numpy as np

SB = 100e6
BUS = ["1", "2", "3", "4", "5", "6", "7", "8", "9", "G"]
IX = {b: i for i, b in enumerate(BUS)}
PF = {"1": (1.04, 0.0), "2": (1.025, 0.16196655458), "3": (1.025, 0.08141611894), "4": (1.0258, -0.03869045885),
      "5": (0.995630859628167, -0.0696176932), "6": (1.012654326639182, -0.06435727083), "7": (1.0258, 0.06492101218),
      "8": (1.015882581760390, 0.01269796844), "9": (1.0324, 0.03432539039)}
BR = [("1", "4", 0, 0.0576, 0), ("2", "7", 0, 0.0625, 0), ("3", "9", 0, 0.0586, 0), ("6", "4", .017, .092, .079),
      ("4", "5", .01, .085, .088), ("9", "6", .039, .17, .179), ("5", "7", .032, .161, .153), ("8", "9", .0119, .1008, .1045),
      ("7", "8", .0085, .072, .0745)]
LOADS = {"5": (1.25, 0.5), "6": (0.9, 0.3), "8": (1.0, 0.35)}
GENS = {"2": dict(P=1.63, Q=0.066536560198189, x1d=0.1198, x1q=0.1969), "1": dict(P=0.716410214993680, Q=0.270459279594234, x1d=0.0608, x1q=0.0969)}
P2, Q2 = 0.85, -0.108597088920594


def ybus(xtie, xkey):
    Y = np.zeros((10, 10), complex)
    for a, b, r, x, bh in BR + [("G", "3", 0, max(xtie, 1e-6), 0)]:
        i, j = IX[a], IX[b]; y = 1 / complex(r, x)
        Y[i, i] += y + 1j * bh; Y[j, j] += y + 1j * bh; Y[i, j] -= y; Y[j, i] -= y
    for b, (p, q) in LOADS.items():
        Y[IX[b], IX[b]] += (p - 1j * q) / PF[b][0] ** 2
    for b, g in GENS.items():
        Y[IX[b], IX[b]] += 1 / (1j * g[xkey])
    return Y


def emfs(xkey):
    out = {}
    for b, g in GENS.items():
        V = PF[b][0] * np.exp(1j * PF[b][1]); I = np.conj((g["P"] + 1j * g["Q"]) / V)
        out[b] = V + 1j * g[xkey] * I
    return out


def thevenin(xtie, xkey, fault=None):
    """fault = (bus, R, X) or None. Returns (Zth, Vth) at bus G (system base)."""
    Y = ybus(xtie, xkey)
    if fault is not None:
        k, R, X = fault
        Y[IX[k], IX[k]] += 1 / complex(R, X) if (R or X) else 1e6
    Z = np.linalg.inv(Y)
    Iinj = np.zeros(10, complex)
    for b, E in emfs(xkey).items():
        Iinj[IX[b]] = E / (1j * GENS[b][xkey])
    V = Z @ Iinj                      # open-circuit voltages (GFM removed)
    return Z[IX["G"], IX["G"]], V[IX["G"]]


def equivalent(xtie, sn, faults=()):
    rows = {}
    for xk in ("x1d", "x1q"):
        Zt, Vt = thevenin(xtie, xk)
        r = dict(Zth=[Zt.real, Zt.imag], scr=float((SB / sn) / abs(Zt)), Vth=float(abs(Vt)), x_over_r=float(Zt.imag / max(Zt.real, 1e-12)))
        r["sag"] = {}
        for f in faults:
            Zf, Vf = thevenin(xtie, xk, f)
            r["sag"][f"{f[0]}:{f[2]}"] = dict(Vf_eq=float(abs(Vf) / abs(Vt)), scr_during=float((SB / sn) / abs(Zf)))
        rows[xk] = r
    s = [rows[k]["scr"] for k in rows]
    return dict(rows=rows, scr_min=min(s), scr_max=max(s))


if __name__ == "__main__":
    for xt in (0.0, 0.05, 0.1, 0.2, 0.3, 0.45):
        e = equivalent(xt, 85e6)
        print(xt, round(e["scr_min"], 3), round(e["scr_max"], 3), {k: round(v["Vth"], 4) for k, v in e["rows"].items()})
