"""Writes SITE6.md (repo root): what changed in the site6 pass, and the source file of every number on the sites,
in the papers and in every figure. Run after python site2/build.py and python site2/make_figures.py."""
import json, pathlib, re

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
CHANGES = """# SITE6: what changed

Branch `site6`. Not pushed. Every number below is read from a result file at build time; this file lists them.

## Figures
- One script, `site2/make_figures.py`, writes every figure from result JSON: PNG to `site2/figs/` (site), PDF to
  `site/whitepaper/figs/` (whitepaper and the four papers), and the published f1 to f7 PNG to `site/figs/` (older site).
  `site/make_figs.py` now just runs it.
- Style of the certified-interconnection site: grayscale only (#111111, #8a8a8a, #cfcfcf), TeX Gyre Heros (copied to
  `site2/assets/`), no top or right spines, 1 px #d6d6d6 border on each image in the page, a caption under each.
  The .otf fonts are converted to TrueType at build time (gitignored `site2/figs/.font/`) so the PDFs embed TrueType,
  not Type 3.
- New: `hero.gif` (OpenIBR firmware through a deep sag, tuner vs guard, animated), `fig_decay_sil`, `fig_decay_emt3`,
  `fig_soundness`, `fig_emt3`, `fig_fleet2`, `fig_vloop2`, `fig_omc`, `fig_pil`, `fig_stack` (replaces the ASCII and
  TikZ architecture diagrams). f1 to f7 redrawn without color.

## Disturbance traces
- `adapters/traces/run_traces.py` reruns five recorded runs (two from `adapters/openibr/sil/sil_closed.json`, three from
  `adapters/emt3/emt3_closed_droop.json`) with the hosts' own 1 kHz trace and saves them as JSON. Each rerun's summary
  (slip, ride-through, max swing) matches the recorded one exactly (`adapters/traces/index.json`).
- `adapters/emt3/build.sh`: the OpenIBR host is now compiled with `-DHF_GUARD_CORE_ONLY` (it failed to build after the
  physics and fleet extensions were added to the guard).

## Processor in the loop
- `adapters/pil/`: the guard and the set-membership estimator cross-compiled with arm-none-eabi-gcc for an emulated
  Cortex-M4F (QEMU mps2-an386) and Cortex-M7 (mps2-an500), replaying inputs recorded from the SIL (`SIL_PILLOG`, new in
  `adapters/openibr/sil/sil_host.c`, off by default) and from the EMT3 runs plus a seeded sweep. `RESULT_PIL.md`, a
  README section and a README limit. Emulated, not hardware; QEMU gives instruction counts, not cycles.
- Finding: the guard is byte-identical to x86 in every pair; the estimator is not, because newlib and the Windows C
  runtime round sin and cos differently in the last bit (checked directly, `libm_check.c`).

## Sites
- site2 framed as the full supervisory control stack; new pages `voltage-loop.html`, `openmodelica.html`, `emt.html`,
  `pil.html`; index has an IMPACT section (decay traces, benchmark, EMT3 against the static baseline, OpenModelica,
  fleet rule) and a HARDWARE section (emulated Cortex-M, hardware planned).
- Upstream contributions: only the HeronPower/OpenIBR items; power-grid-model items and the PGM sentence removed (both
  sites and both `upstream.json`).
- ASCII diagrams and the box rows removed; the stack is a grayscale figure. The raw EMT3 header and the doubled vloop2
  "Scripts:" paragraph are gone: pages render one named section of a result file (`{{S:FILE:Heading}}`) with a link to
  the full file.
- Kept: the Limits section (README), negative results (EMT3 static baseline matched or beat Steadfast; vloop2 stiff-grid
  finding; thermal gain about 4%; droop admitted-then-slipped trace), the affiliation line, the site2 design.
- steadfast main merged in (OpenModelica testbench); its numbers come from `adapters/openmodelica/*.json`.

## Papers
- Whitepaper and the four notes in grayscale (accent color set to #111111, figures grayscale), TikZ diagram replaced by
  `fig_stack.pdf`. Whitepaper adds the set-membership estimator, fast voltage loops, thermal and unbalanced faults, the
  fleet rule, OpenModelica, EMT3 and PIL, each with the Limits section of its result file. Numbers are still
  `make_numbers.py` macros.
"""


def main():
    used = json.loads((HERE / "numbers_used.json").read_text(encoding="utf-8"))
    figs = json.loads((HERE / "figs" / "sources.json").read_text(encoding="utf-8"))
    L = [CHANGES, "## Source of every number on site2 (from `site2/numbers_used.json`)\n",
         "| key | value | source |", "|---|---|---|"]
    for k, v in sorted(used.items()):
        L.append(f"| `{k}` | {v['value']} | `{v['source']}` |")
    L += ["", "Tables on the pages name their source file under each table; sections rendered from result files name the "
          "file and section. The papers use the same keys as LaTeX macros (`\\\\hf<key>`, `site/*/gen/numbers.tex`, each line "
          "commented with its source).", "", "## Source of every figure (from `site2/figs/sources.json`)\n",
          "| figure | reads |", "|---|---|"]
    for k, v in sorted(figs.items()):
        L.append(f"| `{k}` | " + ", ".join(f"`{x}`" for x in v) + " |")
    out = "\n".join(L) + "\n"
    assert "\u2014" not in out
    (ROOT / "SITE6.md").write_text(out, encoding="utf-8")
    print("wrote SITE6.md:", len(used), "numbers,", len(figs), "figures")


if __name__ == "__main__":
    main()
