"""Export the per-architecture tables to guard/steadfast_arch_autogen.h (EMT4).

Inputs: cells_droop*.json, cells_dvoc*.json (cells_arch.py; P0-cell slices are merged), ramp_droop.json, ramp_dvoc.json
(ramp.py), adapters/emt4/ringdown.json (EMT ring-down). Ring-down screen: a cell is set to 0 if any EMT ring-down point
in its bracket grew (decay rate <= 0) or slipped. Brackets: measured SCR 1.5, 3, 5, 10 (the nearest measured values at or
outside the cell's ends; above 10 uses 10), measured H 0.5, 1, 2, 4 (the cell [4, 8] uses 4), measured D 5 and 10 (cells
above 10 use 10), measured P0 0.4 and 0.7 (cells below 0.4 use 0.4, above 0.7 use 0.7). Values are rounded down to
float32. Writes also arch_tables.json (what was exported, the screen mask counts)."""
import glob, json, pathlib
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[1]
ARCHS = ["droop", "dvoc"]
MS, MH, MD, MP = [1.5, 3.0, 5.0, 10.0], [0.5, 1.0, 2.0, 4.0], [5.0, 10.0], [0.4, 0.7]


def merge(arch):
    parts = [json.load(open(f)) for f in sorted(glob.glob(str(HERE / f"cells_{arch}*.json")))]
    parts = [p for p in parts if p.get("arch") == arch]
    base = parts[0]
    pe = base["p_edges"]; cells = {}
    for p in parts:
        for i, (pl, ph) in enumerate(p["p_cells"]):
            cells[pe.index(pl)] = np.array(p["cell"])[i]
    n = len(pe) - 1
    assert sorted(cells) == list(range(n)), f"{arch}: missing P0 cells {set(range(n)) - set(cells)}"
    return base, np.array([cells[i] for i in range(n)])          # [p, x, h, d, vf]


def bracket(vals, lo, hi):
    a = max([v for v in vals if v <= lo + 1e-9], default=vals[0])
    b = min([v for v in vals if v >= hi - 1e-9], default=vals[-1])
    return [v for v in vals if a - 1e-9 <= v <= b + 1e-9]


def ring_mask(arch, x_edges, p_edges, H, D):
    R = [r for r in json.load(open(REPO / "adapters" / "emt4" / "ringdown.json"))["runs"] if r["arch"] == arch]
    bad = [r for r in R if r["slipped"] or (r["sigma_emt"] is not None and r["sigma_emt"] <= 0.0)]
    nx, npc = len(x_edges) - 1, len(p_edges) - 1
    m = np.ones((npc, nx, len(H) - 1, len(D) - 1), bool)
    for p in range(npc):
        bp = bracket(MP, p_edges[p], p_edges[p + 1])
        for x in range(nx):
            s_lo = 1.0 / x_edges[x + 1]; s_hi = 1.0 / x_edges[x] if x_edges[x] > 0 else np.inf
            bs = bracket(MS, s_lo, min(s_hi, 10.0))
            for j in range(len(H) - 1):
                bh = bracket(MH, H[j], min(H[j + 1], 4.0))
                for k in range(len(D) - 1):
                    bd = bracket(MD, D[k], min(D[k + 1], 10.0))
                    if any(r["scr"] in bs and r["H"] in bh and r["D"] in bd and r["P0"] in bp for r in bad):
                        m[p, x, j, k] = False
    return m, [dict(scr=r["scr"], H=r["H"], D=r["D"], P0=r["P0"], sigma=r["sigma_emt"], slipped=r["slipped"]) for r in bad]


def f32down(a):
    a = np.asarray(a, float); f = a.astype(np.float32)
    f = np.where(f.astype(float) > a, np.nextafter(f, np.float32(-np.inf)), f)
    return np.maximum(f, np.float32(0.0))


def fmt(v):
    t = f"{float(v):.9g}"
    if "." not in t and "e" not in t:
        t += ".0"
    return t + "f"


def arr(a):
    if a.ndim == 1:
        return "{" + ", ".join(fmt(v) for v in a) + "}"
    return "{" + ", ".join(arr(b) for b in a) + "}"


if __name__ == "__main__":
    import sys
    partial = "--partial" in sys.argv                   # allow a missing architecture (filled with 0 = nothing proved)
    info = {}; tabs = []
    for arch in ARCHS:
        if partial and not glob.glob(str(HERE / f"cells_{arch}*.json")):
            tabs.append(None); info[arch] = dict(missing=True); continue
        base, cell = merge(arch)
        env = cell.min(axis=-1)                                   # min over sag depths: [p, x, h, d]
        mask, bad = ring_mask(arch, base["x_edges"], base["p_edges"], base["H"], base["D"])
        out = np.where(mask, env, 0.0)
        tabs.append(f32down(out))
        info[arch] = dict(cells=int(env.size), proved_positive=int((env > 0).sum()), masked_by_ringdown=int((~mask & (env > 0)).sum()),
                          exported_positive=int((out > 0).sum()), ringdown_failures=bad, seconds=base["seconds"])
    shape = next(t.shape for t in tabs if t is not None)
    tabs = [np.zeros(shape, np.float32) if t is None else t for t in tabs]
    xe = np.array(base["x_edges"]); pe = np.array(base["p_edges"])
    R = [json.load(open(HERE / f"ramp_{a}.json")) if (HERE / f"ramp_{a}.json").exists() else None for a in ARCHS]
    R = [r if r is not None else dict(next(q for q in R if q is not None), dmin=None) for r in R]
    for r in R:
        if r["dmin"] is None:
            ref = next(q for q in R if q["dmin"] is not None)["dmin"]
            r["dmin"] = [[[None for _ in b] for b in a] for a in ref]
    rxe = np.array(R[0]["x_edges"])
    dmin = np.array([[[[1e30 if v is None else v for v in r2] for r2 in r1] for r1 in r["dmin"]] for r in R])   # [a, x, p, h]
    for a, r in zip(ARCHS, R):
        info.setdefault(a, {})
        info[a]["ramp_no_rule_cells"] = int(sum(v is None for r1 in r["dmin"] for r2 in r1 for v in r2))
        info[a]["ramp_rate"] = r["rate"]
    T = np.array(tabs)
    h = ["/* AUTO-GENERATED by verify/arch/export_arch.py. Do not edit.",
         " * Per-architecture proved ride-through time [s] (min over sag depths 0.05, 0.3, 0.5 pu) for every Xg = 1/SCR in an Xg",
         " * cell, every P0 in a P0 cell and every (H, D) in an (H, D) cell of steadfast_envelope_autogen.h; arch 0 = droop + cascaded",
         " * PI (HF_ARCH_DROOP_PI), 1 = dVOC + virtual impedance (HF_ARCH_DVOC_VI). Reduced models: verify/arch/reduced.py, fitted",
         " * in fit_reduced.py; certificate: cells_arch.py. Cells whose EMT ring-down grew are 0. HFA_DMIN: ramp screen (ramp.py),",
         " * smallest D that passed, 1e30 = none. */",
         "#ifndef STEADFAST_ARCH_AUTOGEN_H", "#define STEADFAST_ARCH_AUTOGEN_H",
         f"#define HFA_N_X {len(xe) - 1}", f"#define HFA_N_P {len(pe) - 1}", f"#define HFA_RN_X {len(rxe) - 1}",
         f"static const float HFA_X_EDGE[{len(xe)}] = {arr(xe.astype(np.float32))};",
         f"static const float HFA_P_EDGE[{len(pe)}] = {arr(pe.astype(np.float32))};",
         f"static const float HFA_RX_EDGE[{len(rxe)}] = {arr(rxe.astype(np.float32))};",
         f"static const float HFA_CCT[2][{T.shape[1]}][{T.shape[2]}][{T.shape[3]}][{T.shape[4]}] = {arr(T)};",
         f"static const float HFA_DMIN[2][{dmin.shape[1]}][{dmin.shape[2]}][{dmin.shape[3]}] = {arr(dmin.astype(np.float32))};",
         "#endif", ""]
    (REPO / "guard" / "steadfast_arch_autogen.h").write_text("\n".join(h))
    json.dump(info, open(HERE / "arch_tables.json", "w"), indent=1)
    print(json.dumps({a: {k: v for k, v in info[a].items() if k != "ringdown_failures"} for a in info}, indent=1))
    if partial:
        print("PARTIAL EXPORT: missing architectures have no proved cells and no ramp rule")
