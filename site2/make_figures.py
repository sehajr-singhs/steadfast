"""Every figure of the Steadfast sites and papers, from the repo's result JSON (no number is typed in here).

  python site2/make_figures.py

Style: the certified-interconnection site (cluster-screen): grayscale only (#111111, #8a8a8a, #cfcfcf), TeX Gyre Heros,
no top or right spines. Writes PNG to site2/figs/ (the site), PDF to site/whitepaper/figs/ (the whitepaper and the four
papers include them from there), and the PNG of the published f1 to f7 also to site/figs/ (the older site).
TeX Gyre Heros ships as CFF OpenType, which matplotlib can only embed in a PDF as Type 3; so for the figures the .otf
files in site2/assets/ are converted once to TrueType in site2/figs/.font/ (gitignored) and embedded as Type 42.
Labels and axis names are typed here; every plotted value and every number in a label is read from a result file.
"""
import json, pathlib, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.animation import FuncAnimation, PillowWriter

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
PNG = HERE / "figs"; PNG.mkdir(exist_ok=True)
PDF = ROOT / "site" / "whitepaper" / "figs"; PDF.mkdir(parents=True, exist_ok=True)
OLD = ROOT / "site" / "figs"
INK, MID, LIGHT = "#111111", "#8a8a8a", "#cfcfcf"
SRC = {}     # figure -> result files it reads (written to site2/figs/sources.json for SITE6.md and the audit list)


def font():
    out = PNG / ".font"; out.mkdir(exist_ok=True)
    from fontTools.ttLib import TTFont, newTable
    from fontTools.pens.cu2quPen import Cu2QuPen
    from fontTools.pens.ttGlyphPen import TTGlyphPen
    for w in ("regular", "bold"):
        dst = out / f"texgyreheros-{w}.ttf"
        if not dst.exists():
            f = TTFont(HERE / "assets" / f"texgyreheros-{w}.otf")
            order = f.getGlyphOrder(); gs = f.getGlyphSet()
            f["loca"] = newTable("loca"); glyf = f["glyf"] = newTable("glyf")
            glyf.glyphOrder = order; glyf.glyphs = {}
            for g in order:
                pen = TTGlyphPen(gs); gs[g].draw(Cu2QuPen(pen, 1.0, reverse_direction=True)); glyf[g] = pen.glyph()
            del f["CFF "]
            if "VORG" in f: del f["VORG"]
            m = f["maxp"] = newTable("maxp"); m.tableVersion = 0x00010000
            for k in ("maxZones", "maxTwilightPoints", "maxStorage", "maxFunctionDefs", "maxInstructionDefs",
                      "maxStackElements", "maxSizeOfInstructions", "maxComponentElements"):
                setattr(m, k, 1 if k == "maxZones" else 0)
            p = f["post"]; p.formatType = 2.0; p.extraNames = []; p.mapping = {}; p.glyphOrder = order
            f["head"].glyphDataFormat = 0
            f.sfntVersion = "\x00\x01\x00\x00"
            f.save(dst)
        fm.fontManager.addfont(str(dst))


# Certified Interconnection site style: black ink on a transparent background, monospace, unfilled hatched bars.
plt.rcParams.update({"font.family": "DejaVu Sans Mono", "font.size": 9.5, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.edgecolor": INK, "axes.labelcolor": INK,
                     "xtick.color": INK, "ytick.color": INK, "text.color": INK, "legend.frameon": False,
                     "pdf.fonttype": 42, "ps.fonttype": 42, "axes.titlesize": 9.5, "axes.titlelocation": "left",
                     "axes.facecolor": "none", "figure.facecolor": "none", "savefig.transparent": True,
                     "hatch.color": INK, "hatch.linewidth": 0.6,
                     "lines.linewidth": 1.4, "axes.linewidth": 0.9})

# Bars are drawn unfilled with a hatch per series (light grey = ////, mid grey = xxxx, black = plain outline).
_HATCH = {LIGHT.lower(): "////", MID.lower(): "xxxx", INK.lower(): "", "#b0b0b0": "xxxx", "#a8a8a8": "xxxx", "#555555": "xxxx"}
_orig_bar = matplotlib.axes.Axes.bar
_orig_plot = matplotlib.axes.Axes.plot


def _bar(self, x, height, *args, **kw):
    c = kw.pop("color", None)
    if c is None:
        c = kw.pop("facecolor", None)
    kw.pop("edgecolor", None)
    kw["edgecolor"] = INK
    if c is not None:
        if isinstance(c, (list, tuple, np.ndarray)):
            kw["facecolor"] = "none"
            kw["hatch"] = [_HATCH.get(str(v).lower(), "") for v in c]
        else:
            kw["facecolor"] = "none"
            kw["hatch"] = _HATCH.get(str(c).lower(), "")
    return _orig_bar(self, x, height, *args, **kw)


def _plot(self, *args, **kw):
    c = kw.get("color")
    ck = str(c).lower() if c is not None else ""
    if ck == MID.lower():
        kw["color"] = INK
        if "ls" not in kw and "linestyle" not in kw:
            if kw.get("lw", 1.4) < 3:
                kw["linestyle"] = "--"
    elif ck == LIGHT.lower():
        kw["color"] = INK
        if "ls" not in kw and "linestyle" not in kw:
            if kw.get("lw", 1.4) < 3:
                kw["linestyle"] = ":"
    if "mec" in kw and str(kw["mec"]).lower() == "white":
        kw["mec"] = INK
    return _orig_plot(self, *args, **kw)


matplotlib.axes.Axes.bar = _bar
matplotlib.axes.Axes.plot = _plot


def J(rel, fig=None):
    if fig: SRC.setdefault(fig, []).append(rel) if rel not in SRC.get(fig, []) else None
    return json.load(open(ROOT / rel, encoding="utf-8"))


def _fit_titles(fig):
    """Shrink a title that would run past the right edge of the figure (monospace is wider)."""
    for _ in range(3):
        fig.canvas.draw(); r = fig.canvas.get_renderer()
        changed = False
        for ax in fig.axes:
            for t in (ax.title, getattr(ax, "_left_title", None), getattr(ax, "_right_title", None)):
                if t is None or not t.get_text():
                    continue
                for _ in range(16):
                    bb = t.get_window_extent(r)
                    if bb.x1 <= fig.bbox.x1 - 2 or t.get_fontsize() <= 5.5:
                        break
                    t.set_fontsize(t.get_fontsize() - 0.5); changed = True
                    fig.canvas.draw(); r = fig.canvas.get_renderer()
        if not changed:
            break


def save(fig, name, old=False):
    fig.tight_layout()
    _fit_titles(fig)
    fig.savefig(PNG / f"{name}.png", dpi=220, transparent=True)
    fig.savefig(PDF / f"{name}.pdf", transparent=True)
    if old: fig.savefig(OLD / f"{name}.png", dpi=220, transparent=True)
    plt.close(fig); print("wrote", name)


def barlabels(ax, bars, fmt="{:g}", dy=None):
    top = max([b.get_height() for b in bars] + [1e-9])
    for b in bars:
        h = b.get_height()
        ax.text(b.get_x() + b.get_width() / 2, h + (dy if dy is not None else 0.015 * top), fmt.format(h),
                ha="center", va="bottom", fontsize=9, color=INK)


# ---------------------------------------------------------------- traces (adapters/traces/*.json)
def trace(name, fig):
    d = J(f"adapters/traces/{name}.json", fig)
    assert d["rerun_matches_recorded"], name
    c = {k: np.array(v) for k, v in d["columns"].items()}
    t = c["t"] - d["t_fault"]
    pre = c["angle_rad"][(t >= -0.5) & (t < 0)].mean()
    c["dang"] = np.degrees(c["angle_rad"] - pre)
    return d, t, c


def fault_band(ax, d):
    ax.axvspan(0, d["t_clear"] - d["t_fault"], facecolor="none", edgecolor=INK, hatch="....", lw=0, alpha=0.5, zorder=0)


def decay_sil():
    fig_name = "fig_decay_sil"
    g, tg, cg = trace("sil_scr5_guarded", fig_name)
    u, tu, cu = trace("sil_scr5_tuner", fig_name)
    sw = lambda d: d["recorded"]["max_swing_deg"]
    lab_g = f"guard: H {g['decision']['H']:g} s, D {g['decision']['D']:g} (proved {g['decision']['guard_cct_lb']:g} s)"
    lab_u = f"unguarded tuner: H {u['decision']['H']:g} s, D {u['decision']['D']:g} (proved {u['decision']['guard_cct_lb']:g} s)"
    fig, ax = plt.subplots(3, 1, figsize=(7.2, 6.4), sharex=True)
    for a, k, yl in [(ax[0], "dang", "rotor angle change [deg]"), (ax[1], "f_hz", "rotor frequency [Hz]"),
                     (ax[2], "vpcc_pu", "PCC voltage [pu]")]:
        fault_band(a, g)
        a.plot(tu, cu[k], color=MID, lw=1.4, label=lab_u)
        a.plot(tg, cg[k], color=INK, lw=1.6, label=lab_g)
        a.set_ylabel(yl)
    ax[0].legend(fontsize=8.5, loc="lower right")
    ax[0].set_title(f"OpenIBR firmware in its EMT loop, SCR {g['cfg']['HARNESS_SCR']:g}, "
                    f"{g['cfg']['HARNESS_VF']:g} pu sag for {1000 * g['cfg']['HARNESS_TF']:.0f} ms: "
                    f"largest swing {sw(g):.1f} vs {sw(u):.1f} deg", fontsize=10)
    ax[2].set_xlabel("time after fault [s]"); ax[2].set_xlim(-0.5, 3.0)
    save(fig, fig_name)


def decay_emt3():
    fig_name = "fig_decay_emt3"
    h, th, ch = trace("emt3_droop_scr3_steadfast", fig_name)
    u, tu, cu = trace("emt3_droop_scr3_tuner", fig_name)
    o, to, co = trace("emt3_droop_scr1p5_oracle", fig_name)
    fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.3))
    a = ax[0]; fault_band(a, h)
    a.plot(tu, cu["dang"], color=MID, label=f"unguarded tuner: H {u['decision']['H']:g} s, D {u['decision']['D']:g}: slips")
    why = (f"no {1000 * h['selector']['t_req']:.0f} ms proof, keeps static" if h["decision"]["path"] == "nocert" else "admitted")
    a.plot(th, ch["dang"], color=INK, label=f"Steadfast ({why}) H {h['decision']['H']:g} s, D {h['decision']['D']:g}: rides through")
    a.set_ylim(-30, 400); a.set_xlim(-0.3, 2.5)
    a.set_title(f"droop, SCR {h['cfg']['scr']:g}, {h['cfg']['vf']:g} pu sag, {1000 * h['cfg']['tf']:.0f} ms", fontsize=10)
    a.set_xlabel("time after fault [s]"); a.set_ylabel("angle change [deg]"); a.legend(fontsize=8, loc="center right")
    a = ax[1]; fault_band(a, o)
    a.plot(to, co["dang"], color=INK, label=f"guard, exact SCR: derated to P {o['decision']['P']:g} pu,\n"
                                             f"H {o['decision']['H']:g} s, D {o['decision']['D']:g}: slips")
    a.set_ylim(-30, 400); a.set_xlim(-0.3, 2.5)
    a.set_title(f"droop, SCR {o['cfg']['scr']:g}, {o['cfg']['vf']:g} pu sag, {1000 * o['cfg']['tf']:.0f} ms", fontsize=10)
    a.set_xlabel("time after fault [s]"); a.legend(fontsize=8, loc="upper left")
    save(fig, fig_name)


def hero_gif():
    fig_name = "hero.gif"
    g, tg, cg = trace("sil_scr5_guarded", fig_name)
    u, tu, cu = trace("sil_scr5_tuner", fig_name)
    t_end, step = 3.0, 0.05
    frames = list(np.arange(-0.4, t_end + 1e-9, step)) + [t_end] * 12
    fig, ax = plt.subplots(2, 1, figsize=(7.2, 4.4), dpi=110, sharex=True)
    lo0 = min(cg["dang"].min(), cu["dang"].min()) * 1.1; hi0 = max(cg["dang"].max(), cu["dang"].max(), 1) * 1.1
    m = (tg > -0.5) & (tg < t_end)
    lo1 = min(cg["f_hz"][m].min(), cu["f_hz"][m].min()) - 0.02; hi1 = max(cg["f_hz"][m].max(), cu["f_hz"][m].max()) + 0.02

    def draw(tt):
        for a in ax: a.clear()
        for a in ax: fault_band(a, g)
        for a, k, (lo, hi), yl in [(ax[0], "dang", (lo0, hi0), "rotor angle change [deg]"),
                                   (ax[1], "f_hz", (lo1, hi1), "rotor frequency [Hz]")]:
            mu, mg = tu <= tt, tg <= tt
            a.plot(tu[mu], cu[k][mu], color=MID, lw=1.6, label="unguarded tuner")
            a.plot(tg[mg], cg[k][mg], color=INK, lw=1.8, label="tuner behind the Steadfast guard")
            a.set_xlim(-0.5, t_end); a.set_ylim(lo, hi); a.set_ylabel(yl, fontsize=10)
            a.spines["top"].set_visible(False); a.spines["right"].set_visible(False)
        ax[0].legend(fontsize=9, loc="lower right")
        ax[0].set_title(f"OpenIBR firmware, SCR {g['cfg']['HARNESS_SCR']:g}, {g['cfg']['HARNESS_VF']:g} pu sag for "
                        f"{1000 * g['cfg']['HARNESS_TF']:.0f} ms (gray band), t = {tt:+.2f} s", fontsize=10.5, loc="left")
        ax[1].set_xlabel("time after fault [s]", fontsize=10)
        fig.tight_layout()

    anim = FuncAnimation(fig, draw, frames=frames, interval=80)
    anim.save(PNG / "hero.gif", writer=PillowWriter(fps=12))
    plt.close(fig); print("wrote hero.gif")


# ---------------------------------------------------------------- impact charts
def benchmark():
    fig_name = "f3_benchmark"
    b = J("bench/benchmark.json", fig_name)
    names = [("fixed", "one fixed\nsetting"), ("adaptive", "tuner on a\ntest list"), ("guarded", "tuner +\nguard")]
    n = len(b["rows"])
    fails = [sum(1 for r in b["rows"] if r[k]["rides_all"] is False) for k, _ in names]
    meanH = [np.mean([r[k]["H"] for r in b["rows"] if r[k]["H"] is not None]) for k, _ in names]
    none = sum(1 for r in b["rows"] if r["guarded"]["H"] is None)
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.1))
    cols = [MID, LIGHT, INK]
    x = np.arange(3)
    bb = ax[0].bar(x, fails, 0.6, color=cols); barlabels(ax[0], bb, "{:.0f}")
    ax[0].set_xticks(x, [l for _, l in names]); ax[0].set_ylabel(f"sites failing a required sag (of {n})")
    ax[0].set_ylim(0, n)
    bb = ax[1].bar(x, meanH, 0.6, color=cols); barlabels(ax[1], bb, "{:.2f}")
    ax[1].set_xticks(x, [l for _, l in names]); ax[1].set_ylabel("mean inertia H used [s]")
    ax[1].set_title(f"tuner + guard: {none} of {n} sites has no proved setting at rated power", fontsize=9)
    save(fig, fig_name, old=True)


def soundness():
    fig_name = "fig_soundness"
    env = J("verify/envelope.json", fig_name)
    sn = J("bench/cell3d_soundness.json", fig_name); rc = J("bench/cell3d_soundness_recheck.json", fig_name)
    js = J("verify/joint_sound.json", fig_name); ph = J("bench/phys_soundness.json", fig_name)
    em = J("adapters/emt3/emt3_summary.json", fig_name)["sound"]
    p1, p2 = ph["part1_current_limit"], ph["part2_unbalanced"]
    rows = [("grid points, 1 ms short", np.array(env["cct"]).size, env["soundness_violations"]),
            ("SCR cells through the C guard", sn["total_faults_simulated"], sn["total_slipped"]),
            ("same, new seed", rc["total_faults_simulated"], rc["total_slipped"]),
            ("joint sag + jump + ramp", js["total_simulated"], js["total_slips"]),
            ("thermal current limit", p1["faults"], p1["slips"]),
            ("unbalanced faults", p2["faults_cos"] + p2["faults_adv"], p2["slips_cos"] + p2["slips_adv"])]
    fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.4), gridspec_kw=dict(width_ratios=[1.5, 1]))
    a = ax[0]; y = np.arange(len(rows))[::-1]
    a.barh(y, [r[1] for r in rows], 0.6, color=LIGHT)
    a.barh(y, [r[2] for r in rows], 0.6, color=INK)
    for yy, r in zip(y, rows):
        a.text(r[1] * 1.03, yy, f"{r[2]} slips in {r[1]:,}", va="center", fontsize=8.5)
    a.set_yticks(y, [r[0] for r in rows], fontsize=9); a.set_xscale("log")
    a.set_xlim(10, max(r[1] for r in rows) * 30); a.set_xlabel("faults simulated at the proved time minus 1 ms")
    a.set_title("phasor model: checks of the proofs", fontsize=10)
    a = ax[1]
    arch = [("openibr", "OpenIBR\nVSM"), ("droop", "droop\n+ PI"), ("dvoc", "dVOC")]
    w = [em[k]["in"]["with_proof"] for k, _ in arch]; s = [em[k]["in"]["slipped_at_proved_minus_1ms"] for k, _ in arch]
    x = np.arange(3)
    a.bar(x, w, 0.6, color=LIGHT, label="points with a proof"); bb = a.bar(x, s, 0.6, color=INK, label="slipped")
    for xx, ww, ss in zip(x, w, s): a.text(xx, max(ss, 1) + 0.02 * max(w), f"{ss} of {ww}", ha="center", va="bottom", fontsize=8.5,
                                           color=INK)
    a.set_xticks(x, [l for _, l in arch], fontsize=9); a.set_ylabel("EMT points")
    a.set_title("averaged-switch EMT (EMT3)", fontsize=10); a.legend(fontsize=8, loc="upper left")
    a.set_ylim(0, max(w) * 1.25)
    save(fig, fig_name)


def emt3_bars():
    fig_name = "fig_emt3"
    C = J("adapters/emt3/emt3_summary.json", fig_name)["closed"]
    pols = [("static", "static OEM proxy", LIGHT), ("steadfast (t_req 150 ms)", "Steadfast, 150 ms", INK),
            ("steadfast (t_req 40 ms)", "Steadfast, 40 ms", INK), ("tuner (t_req 150 ms)", "tuner, 150 ms", MID),
            ("tuner (t_req 40 ms)", "tuner, 40 ms", "#b0b0b0")]
    arch = [("openibr", "OpenIBR VSM"), ("droop", "droop + cascaded PI"), ("dvoc", "dVOC")]
    fig, ax = plt.subplots(figsize=(7.4, 3.4))
    w = 0.16; x = np.arange(3)
    for i, (k, lab, col) in enumerate(pols):
        v = [C[a]["policies"][k]["ride_through"] for a, _ in arch]
        bb = ax.bar(x + (i - 2) * w, v, w, color=col, label=lab, edgecolor=INK if col == LIGHT else col, lw=0.5)
        for b_ in bb: ax.text(b_.get_x() + w / 2, b_.get_height() + 1.5, f"{b_.get_height():.0f}", ha="center", fontsize=7)
    n = C["openibr"]["policies"]["static"]["runs"]
    ax.set_xticks(x, [l for _, l in arch]); ax.set_ylabel(f"runs that ride through (of {n})")
    ax.set_ylim(0, n * 1.18); ax.legend(fontsize=8, ncol=3, loc="upper right")
    save(fig, fig_name)


def emt4():
    fig_name = "fig_emt4"
    S = J("adapters/emt4/emt4_summary.json", fig_name)
    C, D = S["closed"], S["sound"]
    arch = [("droop", "droop + PI"), ("dvoc", "dVOC")]
    fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.3))
    a = ax[0]; x = np.arange(2); w = 0.24
    pols = [("static", "static OEM proxy", LIGHT), ("steadfast (t_req 40 ms)", "Steadfast, 40 ms", INK),
            ("tuner (t_req 40 ms)", "tuner, 40 ms", "#b0b0b0")]
    for i, (k, lab, col) in enumerate(pols):
        v = [C[ar]["policies"][k]["ride_through"] for ar, _ in arch]
        bb = a.bar(x + (i - 1) * w, v, w, color=col, label=lab, edgecolor=INK if col == LIGHT else col, lw=0.5)
        for b_ in bb: a.text(b_.get_x() + w / 2, b_.get_height() + 1.5, f"{b_.get_height():.0f}", ha="center", fontsize=7)
    n = C["droop"]["policies"]["static"]["runs"]
    a.set_xticks(x, [l for _, l in arch]); a.set_ylabel(f"runs that ride through (of {n})")
    a.set_ylim(0, n * 1.2); a.set_title("closed loop at a 40 ms requirement", fontsize=10); a.legend(fontsize=7.5, loc="upper right")
    a = ax[1]
    rows = []
    for ar, lab in arch:
        s3 = J("adapters/emt3/emt3_summary.json", fig_name)["sound"][ar]["in"]
        rows.append((f"{lab}\ngeneric tables", s3["with_proof"], s3["slipped_at_proved_minus_1ms"]))
        dd = D[ar]
        rows.append((f"{lab}\nper-architecture", dd["emt3_points"]["proved_positive"] + dd["random"]["proved_positive"],
                     dd["emt3_points"]["in"]["slipped_at_proved_minus_1ms"] + dd["random"]["in"]["slipped_at_proved_minus_1ms"]))
    y = np.arange(len(rows))[::-1]
    a.barh(y, [r[1] for r in rows], 0.55, color=LIGHT, edgecolor=INK, lw=0.5, label="points with a proof")
    a.barh(y, [r[2] for r in rows], 0.55, color=INK, label="slipped at proved minus 1 ms")
    for yy, r in zip(y, rows): a.text(r[1] * 1.04 + 4, yy, f"{r[2]} of {r[1]}", va="center", fontsize=8)
    a.set_xlim(0, max(r[1] for r in rows) * 1.38); a.set_yticks(y, [r[0] for r in rows], fontsize=8)
    a.set_xlabel("points with a proof (black: slipped)"); a.set_title("soundness in EMT", fontsize=10)
    save(fig, fig_name)


def siemens():
    fig_name = "fig_siemens"
    G = J("site2/data/siemens_generalize.json", fig_name)["models"]
    keys = [("2s", "2-state\n(the model built on)"), ("3s", "3-state\nvoltage loop"), ("3s_aw", "3-state\nanti-windup")]
    fig, a = plt.subplots(figsize=(6.4, 3.1))
    x = np.arange(3); w = 0.26
    ride = [G[k]["ride_through"] for k, _ in keys]
    cert = [G[k]["certified"] for k, _ in keys]
    fals = [G[k]["certified_but_slipped"] for k, _ in keys]
    for i, (v, lab, col, edge) in enumerate(((ride, "ride through", LIGHT, INK), (cert, "certified", INK, INK), (fals, "certified, then slipped", MID, MID))):
        bb = a.bar(x + (i - 1) * w, v, w, color=col, label=lab, edgecolor=edge, lw=0.5)
        for b_ in bb:
            h = b_.get_height()
            a.text(b_.get_x() + w / 2, h + max(ride) * 0.015, f"{h:,}", ha="center", fontsize=7.5)
    a.set_xticks(x, [l for _, l in keys]); a.set_ylabel("faults")
    a.set_ylim(0, max(ride) * 1.16); a.legend(fontsize=8, ncol=3, loc="upper right")
    save(fig, fig_name)


def fleet2():
    fig_name = "fig_fleet2"
    w0 = J("verify/fleet/screen_weak.json", fig_name)["summary"]; b0 = J("verify/fleet/screen.json", fig_name)["summary"]
    w1 = J("verify/fleet2/rules_weak_ip0.5.json", fig_name); b1 = J("verify/fleet2/rules_base_ip0.5.json", fig_name)
    kp = w1["opts"][-1]
    fig, ax = plt.subplots(figsize=(6.4, 3.0))
    x = np.arange(2); w = 0.34
    a0 = [w0["combos_fleet_fail_any_fault"], b0["combos_fleet_fail_any_fault"]]
    a1 = [w1["combos_fail_any_fault"], b1["combos_fail_any_fault"]]
    n = [w0["n_combos"], b0["n_combos"]]
    bb0 = ax.bar(x - w / 2, a0, w, color=MID, label="local guards only")
    bb1 = ax.bar(x + w / 2, a1, w, color=INK, label=f"plus current-limit power foldback, kp {kp:g}")
    for b_, nn in zip(list(bb0) + list(bb1), n + n):
        ax.text(b_.get_x() + w / 2, b_.get_height() + 15, f"{b_.get_height():.0f} of {nn:,}", ha="center", fontsize=8.5)
    ax.set_xticks(x, ["weak grid tie", "base grid tie"]); ax.set_ylabel("admitted 4-inverter combos\nthat fail together")
    ax.set_ylim(0, max(a0) * 1.3); ax.legend(fontsize=8.5, loc="upper right")
    save(fig, fig_name)


def vloop2():
    fig_name = "fig_vloop2"
    sys.path.insert(0, str(ROOT / "verify"))
    import make_result_vloop2 as mv
    import glob
    for f in ["verify/vloop2.json"] + sorted(str(pathlib.Path(p).relative_to(ROOT)).replace("\\", "/")
                                             for p in glob.glob(str(ROOT / "verify" / "vloop2_p0_*.json"))):
        SRC.setdefault(fig_name, []).append(f)
    meta, cells = mv.load_all()
    i10 = meta["taus"].index(0.1); FR = meta["fracs"]
    names = [mv.pname(p).replace("P0 = 1.0", "P0 1.0").replace("P0 ", "") for p in cells]
    cols = {0.5: LIGHT, 0.75: MID, 0.9: INK}
    fig, ax = plt.subplots(figsize=(7.2, 3.2))
    x = np.arange(len(cells)); w = 0.26
    for i, f in enumerate(sorted(FR)):
        v = [sum(c["c"]["T2"] > 0 and c["c"]["track"]["T"][i10] >= f * c["c"]["T2"] - 1e-12 for c in cs) for cs in cells.values()]
        ax.bar(x + (i - 1) * w, v, w, color=cols[f], label=f"proved time at least {f:g} of the 2-state time",
               edgecolor=INK if f == 0.5 else cols[f], lw=0.5)
    n = len(next(iter(cells.values())))
    ax.set_xticks(x, names, fontsize=9); ax.set_xlabel("pre-fault power P0 cell [pu]")
    ax.set_ylabel(f"cell-sags (of {n} each)")
    ax.set_title("every voltage-loop time constant up to 0.1 s, which covers the study's loops", fontsize=10)
    ax.legend(fontsize=8, loc="upper right"); ax.set_ylim(0, n * 0.3)
    save(fig, fig_name)


def pil():
    fig_name = "fig_pil"
    p = J("adapters/pil/pil_result.json", fig_name)["counts"]
    fns = list(p["guard m4 -Os"]["per_call"])
    short = {k: k.replace("hf_guard_", "") for k in fns}
    fig, ax = plt.subplots(figsize=(7.4, 3.8))
    y = np.arange(len(fns) + 1)[::-1]
    labels = [short[k] for k in fns] + ["sm_update (estimator)"]
    for j, (t, col, dy) in enumerate([("m4", MID, 0.18), ("m7", INK, -0.18)]):
        g = p[f"guard {t} -Os"]["per_call"]; s = p[f"sil {t} -Os"]["sm_update"]
        med = [g[k]["p50"] for k in fns] + [s["p50"]]; mx = [g[k]["max"] for k in fns] + [s["max"]]
        ax.barh(y + dy, mx, 0.34, color=LIGHT, edgecolor=col, lw=0.8)
        ax.barh(y + dy, med, 0.34, color=col, label=f"{p[f'guard {t} -Os']['target'].split(' (')[0]} -Os: median bar / max outline")
    ax.set_yticks(y, labels, fontsize=9); ax.set_xscale("log")
    ax.set_xlabel("instructions executed per call (QEMU, not cycles)"); ax.legend(fontsize=7.5, loc="lower left", bbox_to_anchor=(0, 1.02), ncol=2, borderaxespad=0, handlelength=1.6, columnspacing=1.2)
    save(fig, fig_name)


def omc():
    fig_name = "fig_omc"
    S = J("adapters/openmodelica/omc_sound.json", fig_name); CL = J("adapters/openmodelica/omc_closed.json", fig_name)
    N9 = J("adapters/openmodelica/omc_ieee9.json", fig_name)
    fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
    a = ax[0]; x = np.arange(2)
    rr = {pol: [r for r in CL["rows"] if r["policy"] == pol and "error" not in r] for pol in ("tuner", "guarded")}
    n = [len(rr["tuner"]), len(rr["guarded"])]; sl = [sum(r["slipped"] for r in rr["tuner"]), sum(r["slipped"] for r in rr["guarded"])]
    a.bar(x, n, 0.55, color=LIGHT, label="runs"); a.bar(x, sl, 0.55, color=INK, label="slipped")
    for xx, nn, ss in zip(x, n, sl): a.text(xx, nn + 8, f"{ss} of {nn} slip", ha="center", fontsize=8.5)
    a.set_xticks(x, ["tuner on a\nshort test list", "tuner +\nguard"]); a.set_ylabel("closed-loop runs, all sags")
    a.set_ylim(0, max(n) * 1.2); a.set_title("OpenModelica SMIB", fontsize=10); a.legend(fontsize=8, loc="upper right")
    a = ax[1]
    t = [r for r in S["rows"] if "error" not in r and r["cct"] > 1e-3]
    pr = [r for r in N9["rows"] if "error" not in r and r["mult"] is None]
    rows = [("SMIB", len(t), sum(r["slipped"] for r in t)), ("IEEE 9-bus\n(OpenIPSL)", len(pr), sum(r["slip_gfm"] for r in pr))]
    y = np.arange(2)[::-1]
    a.barh(y, [r[1] for r in rows], 0.5, color=LIGHT); a.barh(y, [r[2] for r in rows], 0.5, color=INK)
    for yy, r in zip(y, rows): a.text(r[1] * 1.05, yy, f"{r[2]} slips in {r[1]:,}", va="center", fontsize=8.5)
    a.set_xscale("log"); a.set_xlim(100, max(r[1] for r in rows) * 40); a.set_yticks(y, [r[0] for r in rows], fontsize=9)
    a.set_xlabel("faults at the proved time minus 1 ms"); a.set_title("soundness in OpenModelica", fontsize=10)
    save(fig, fig_name)


def stack():
    """The stack diagram, drawn (no numbers)."""
    fig_name = "fig_stack"
    fig, ax = plt.subplots(figsize=(7.4, 3.9)); ax.set_axis_off(); ax.set_xlim(0, 100); ax.set_ylim(0, 54)
    fig.subplots_adjust(left=0.004, right=0.996, top=0.996, bottom=0.004)

    def box(x, y, w, h, title, sub, shade=False):
        ax.add_patch(plt.Rectangle((x, y), w, h, fc="none", ec=INK, lw=1.2, hatch="////" if shade else None))
        ax.text(x + 1.4, y + h - 2.2, title, fontsize=9.5, weight="bold", va="top",
                bbox=dict(facecolor="white", edgecolor="none", pad=0.5) if shade else None)
        ax.text(x + 1.4, y + h - 6.4, sub, fontsize=7.2, va="top", color=INK, linespacing=1.35,
                bbox=dict(facecolor="white", edgecolor="none", pad=0.5) if shade else None)

    def arrow(x0, y0, x1, y1):
        ax.annotate("", (x1, y1), (x0, y0), arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.0, mutation_scale=9))
    ax.text(0, 52.5, "OFFLINE, ONCE PER DESIGN", fontsize=8, color=MID)
    box(0, 37, 31, 14, "PROOF", "energy certificate and basin\ncondition on boxes of\nH x D x SCR x P0")
    box(34.5, 37, 31, 14, "GRID-CODE PROOFS", "sag + phase jump + ramp;\nvoltage loop; thermal limit;\nunbalanced faults")
    box(69, 37, 31, 14, "C TABLES", "proved times exported\nas C99 headers")
    arrow(31, 44, 34.5, 44); arrow(65.5, 44, 69, 44)
    ax.text(0, 33, "RUNTIME, INSIDE THE INVERTER", fontsize=8, color=MID)
    box(0, 16, 22, 15, "ESTIMATOR", "set-membership\nSCR interval from\nPCC v and i")
    box(26, 16, 22, 15, "TUNER", "rule or learned\npolicy proposes\n(H, D)")
    box(52, 16, 22, 15, "GUARD", "admit only if proved\nfor every SCR in the\ninterval; fleet rule")
    box(78, 16, 22, 15, "DERATE", "largest proved\npower when nothing\nis proved", shade=True)
    arrow(22, 23.5, 26, 23.5); arrow(48, 23.5, 52, 23.5); arrow(74, 23.5, 78, 23.5)
    arrow(84.5, 37, 63, 31)
    box(0, 0.5, 100, 11, "INNER CURRENT AND VOLTAGE CONTROL (UNCHANGED)",
        "OpenIBR firmware, droop + cascaded PI, or dVOC. The guard changes settings through the controller's own setters.")
    arrow(63, 16, 63, 11.5)
    save(fig, fig_name)


# ---------------------------------------------------------------- the published f1, f2, f4 to f7, in grayscale
def f1():
    fig_name = "f1_envelope"
    env = J("verify/envelope.json", fig_name)
    SCR, H, D = env["SCR"], env["H"], env["D"]
    envl = np.array(env["envelope"], float); k = D.index(20.0)
    v = envl[:, :, k] * 1000
    fig, ax = plt.subplots(figsize=(6.4, 3.2))
    im = ax.imshow(v, cmap="Greys", origin="lower", aspect="auto", vmin=0, vmax=v.max() * 1.15)
    for i in range(len(SCR)):
        for j in range(len(H)):
            ax.text(j, i, f"{v[i, j]:.0f}", ha="center", va="center", fontsize=8.5, color="white" if v[i, j] > v.max() * 0.55 else INK)
    ax.set_xticks(range(len(H)), [f"{h:g}" for h in H]); ax.set_yticks(range(len(SCR)), [f"{s:g}" for s in SCR])
    ax.set_xlabel("virtual inertia H [s]"); ax.set_ylabel("grid strength (SCR)")
    fig.colorbar(im, label="certified ride-through [ms]")
    save(fig, fig_name, old=True)


def f2():
    fig_name = "f2_certified_vs_true"
    env = J("verify/envelope.json", fig_name)
    c = np.array(env["cct"], float).ravel() * 1000; t = np.array(env["true_cct"], float).ravel() * 1000
    fig, ax = plt.subplots(figsize=(4.6, 4.0)); top = max(t) * 1.05
    ax.plot([0, top], [0, top], color=MID, lw=1, ls="--")
    ax.scatter(t, c, s=12, color=INK, alpha=0.7, edgecolor="none")
    ax.set_xlim(0, top); ax.set_ylim(0, top)
    ax.set_xlabel("simulated ride-through limit [ms]"); ax.set_ylabel("certified ride-through [ms]")
    ax.text(0.04, 0.95, f"{c.size} points, {env['soundness_violations']} violations\nat certified time minus 1 ms",
            transform=ax.transAxes, va="top", fontsize=9)
    save(fig, fig_name, old=True)


def f4():
    fig_name = "f4_cells"
    cl = J("verify/cells.json", fig_name)
    ec = np.array(cl["env_cell"], float) * 1000; co = np.array(cl["corner"], float) * 1000
    fig, ax = plt.subplots(figsize=(4.6, 4.0)); top = co.max() * 1.05
    ax.plot([0, top], [0, top], color=MID, lw=1, ls="--")
    ax.scatter(co.ravel(), ec.ravel(), s=16, color=INK, edgecolor="none")
    ax.set_xlim(0, top); ax.set_ylim(0, top)
    ax.set_xlabel("corner minimum (heuristic) [ms]"); ax.set_ylabel("proved for the whole cell [ms]")
    save(fig, fig_name, old=True)


def f5():
    fig_name = "f5_scr_cells"
    A = J("verify/cells3d.json", fig_name)
    ca = np.array(A["env_cell"], float) * 1000; xe = np.array(A["x_edges"], float); Hc = A["H"]
    fig, ax = plt.subplots(figsize=(6.8, 3.3))
    shades = ["-", "--", ":", "-."]
    ylab = [ca[-1, j, 0] for j in range(len(Hc) - 1)]
    for j in range(1, len(ylab)): ylab[j] = max(ylab[j], ylab[j - 1] + 3.4)
    for j in range(len(Hc) - 1):
        col = shades[min(j + (len(shades) - (len(Hc) - 1)), len(shades) - 1)]
        ax.stairs(ca[:, j, 0], xe, color=INK, lw=1.8, linestyle=col, baseline=None)
        ax.text(xe[-1] * 1.01, ylab[j], f"H {Hc[j]:g} to {Hc[j + 1]:g} s", va="center", fontsize=8)
    ax.set_xlim(0, xe[-1] * 1.25)
    ticks = [10, 5, 3, 2, 1.5]
    ax.set_xticks([1 / s for s in ticks], [f"{s:g}" for s in ticks])
    ax.set_xlabel(f"grid strength SCR (linear in 1/SCR; {ca.shape[0]} proved SCR cells)")
    ax.set_ylabel("proved ride-through [ms]")
    ax.set_title(f"D cell {A['D'][0]:g} to {A['D'][1]:g}, every SCR inside each cell, all sags", fontsize=10)
    save(fig, fig_name, old=True)


def f6():
    fig_name = "f6_estimator"
    est = J("adapters/openibr/sil/sil_summary.json", fig_name)["estimator"]
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    for i, x in enumerate(est):
        hi = x["hi_max"] if (x["hi_max"] is not None and x["hi_max"] > 0) else None
        ax.plot([i, i], [x["lo_min"], hi if hi else 40], color=LIGHT, lw=6, solid_capstyle="butt")
        if hi is None: ax.text(i, 38, "unbounded", ha="center", va="top", fontsize=7, color=INK, rotation=90)
        ax.plot([i - 0.25, i + 0.25], [x["exact"]] * 2, color=INK, lw=1.5)
        ax.plot([i, i], [x["hat_min"], x["hat_max"]], color=MID, lw=3, solid_capstyle="butt")
        ax.plot([i], [x["hat_min"]], "o", color=MID, ms=5, mec="white", mew=1)
    ax.set_yscale("log"); ax.set_ylim(0.5, 40)
    ax.set_yticks([0.5, 1, 2, 3, 5, 10, 20], ["0.5", "1", "2", "3", "5", "10", "20"]); ax.minorticks_off()
    ax.set_xticks(range(len(est)), [f"{x['scr']:g}" for x in est]); ax.set_xlabel("nominal harness SCR"); ax.set_ylabel("SCR")
    ax.plot([], [], color=LIGHT, lw=6, label="interval sent to the guard")
    ax.plot([], [], "o", color=MID, ms=5, label="point estimate")
    ax.plot([], [], color=INK, lw=1.5, label="exact harness SCR")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=3, fontsize=8)
    save(fig, fig_name, old=True)


def f7():
    fig_name = "f7_phasejump"
    pj = J("verify/phasejump.json", fig_name); req = J("verify/phasejump_ieee.json", fig_name)["requirement_deg"]
    fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.0), sharey=True)
    ramp = [LIGHT, MID, INK]
    for a, key, ttl in [(ax[0], "theta_pos_deg", "positive jump"), (ax[1], "theta_neg_deg", "negative jump")]:
        for i, p0 in enumerate(pj["P0"]):
            a.plot(pj["SCR"], pj[key][i], color=ramp[i % 3], marker="o", ms=4, lw=1.6)
            yl = pj[key][i][-1]
            if abs(yl - req) < 4: yl = req + 5
            a.text(pj["SCR"][-1] * 1.04, yl, f"P0 {p0:g}", va="center", fontsize=8)
        a.axhline(req, color=INK, lw=1, ls="--")
        if a is ax[0]: a.text(3.6, req - 9, f"IEEE 2800-2022: {req:g} deg", fontsize=8)
        a.set_xscale("log"); a.set_xticks(pj["SCR"], [f"{s:g}" for s in pj["SCR"]]); a.minorticks_off()
        a.set_xlim(pj["SCR"][0] * 0.9, pj["SCR"][-1] * 1.6); a.set_xlabel("SCR"); a.set_title(ttl, fontsize=10)
    ax[0].set_ylabel("certified max jump [deg]")
    save(fig, fig_name, old=True)


def energy():
    fig_name = "fig_energy"
    C = J("adapters/emt4/emt4_summary.json", fig_name)["closed"]
    arch = [("droop", "droop + PI"), ("dvoc", "dVOC")]
    pols = [("static", "static baseline", LIGHT), ("steadfast (t_req 40 ms)", "Steadfast, 40 ms", INK),
            ("tuner (t_req 40 ms)", "tuner, 40 ms", MID)]
    fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.1))
    x = np.arange(2); w = 0.24
    for i, (k, lab, col) in enumerate(pols):
        curt = [C[a]["policies"][k]["curtail_pu_h_per_year_all_sites"] / 1000 for a, _ in arch]
        ride = [C[a]["policies"][k]["ride_through"] for a, _ in arch]
        b0 = ax[0].bar(x + (i - 1) * w, curt, w, color=col, label=lab, lw=0.5)
        b1 = ax[1].bar(x + (i - 1) * w, ride, w, color=col, label=lab, lw=0.5)
        for b_, v in zip(b0, curt):
            ax[0].text(b_.get_x() + w / 2, v + 0.8, f"{v:.1f}", ha="center", va="bottom", fontsize=7.5)
        for b_, v in zip(b1, ride):
            ax[1].text(b_.get_x() + w / 2, v + 2, f"{v:.0f}", ha="center", va="bottom", fontsize=7.5)
    ax[0].set_xticks(x, [l for _, l in arch]); ax[0].set_ylabel("steady curtailment [1,000 pu-h/yr]")
    ax[0].set_title("energy held back to stay ready", fontsize=9.5); ax[0].set_ylim(0, 42)
    ax[1].set_xticks(x, [l for _, l in arch]); ax[1].set_ylabel("runs that ride through (of 136)")
    ax[1].set_title("faults ridden through", fontsize=9.5); ax[1].set_ylim(0, 132)
    ax[1].legend(fontsize=7.5, loc="upper right")
    save(fig, fig_name)


def main():
    only = sys.argv[1:]
    jobs = dict(decay_sil=decay_sil, decay_emt3=decay_emt3, hero=hero_gif, benchmark=benchmark, soundness=soundness, energy=energy,
                emt3=emt3_bars, emt4=emt4, siemens=siemens, fleet2=fleet2, omc=omc, vloop2=vloop2, pil=pil, stack=stack, f1=f1, f2=f2, f4=f4, f5=f5, f6=f6, f7=f7)
    for k, fn in jobs.items():
        if only and k not in only: continue
        if k == "pil" and not (ROOT / "adapters/pil/pil_result.json").exists():
            print("skip pil (no adapters/pil/pil_result.json yet)"); continue
        fn()
    old = json.loads((PNG / "sources.json").read_text()) if (PNG / "sources.json").exists() else {}
    old.update(SRC); (PNG / "sources.json").write_text(json.dumps(old, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
