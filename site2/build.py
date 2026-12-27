"""Build site2/: the Holdfast site in the Electric Adaptability page design (white background).

  python site2/build.py                     # write site2/*.html and site2/numbers_used.json
  python site2/build.py --refresh-upstream  # first refresh site2/data/upstream.json with `gh`

Page sources are in site2/src/*.html. A source is a list of sections; a line "@@ LABEL." starts a section.
Placeholders:
  {{key}}                   scalar from site/hfnumbers.py (load().N)
  {{T:name}}                table from hfnumbers (load().T)
  {{B:name}}                generated block (diagrams, verdict, upstream, README limits, ...)
  {{L:FILE:Heading}}        the bullets of a section of a repo result file, rendered at build time
  {{P:name}}                a pending result: rendered only if its result file exists, else nothing
  {{IF:name}}...{{/IF}}     kept only if pending part `name` exists;  {{IFNOT:name}}...{{/IFNOT}} the reverse
Every number comes from hfnumbers; after writing, the build lists digits typed into the sources so hand-typed
numbers are easy to spot (the allowlist is names, standards and section numbers, not results).
"""
import html, importlib.util, json, pathlib, re, subprocess, sys, datetime

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "site"))
import hfnumbers as hn

# reuse the markdown, table and verdict helpers of site/build.py (site/ itself is not touched)
_spec = importlib.util.spec_from_file_location("site_build", ROOT / "site" / "build.py")
sb = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(sb)

REPO = sb.REPO
BLOB = sb.BLOB
PAPER = {
    "white": ("../site/whitepaper/holdfast_whitepaper.pdf", "Holdfast engineering whitepaper (full paper)"),
    "p1": ("../site/papers/p1_continuous_scr/p1_continuous_scr.pdf", "Proofs over continuous grid strength: interval certificates and a compact C guard"),
    "p2": ("../site/papers/p2_open_firmware/p2_open_firmware.pdf", "The guard inside open firmware: virtual HIL in OpenIBR's EMT loop and a set-membership grid-strength estimator"),
    "p3": ("../site/papers/p3_joint_certificate/p3_joint_certificate.pdf", "One certificate for sags, phase jumps and frequency ramps"),
    "p4": ("../site/papers/p4_fleet/p4_fleet.pdf", "When safe inverters are unsafe together"),
}

# pending parts: hfnumbers' list plus the two still running elsewhere
PENDING = dict(hn.PENDING)
PENDING["vloop2"] = {"title": "Fast voltage loop", "files": ["RESULT_VLOOP2.md", "verify/RESULT_VLOOP2.md"]}
PENDING["emt3"] = {"title": "Multi-architecture EMT", "files": ["RESULT_EMT3.md", "adapters/openibr/RESULT_EMT3.md"]}


def pending(name):
    for rel in PENDING[name]["files"]:
        f = ROOT / rel
        if f.exists():
            return rel, f.read_text(encoding="utf-8")
    return None


PAGES = [  # file, nav label, one line for the parts list
    ("proof.html", "PROOF", "Energy certificate checked over whole boxes of settings, grid strengths and power."),
    ("guard.html", "GUARD", "The proofs compiled into C99 tables; admits, tries the next setting, or derates."),
    ("estimator.html", "ESTIMATOR", "Set-membership grid-strength estimator that hands the guard an SCR interval."),
    ("virtual-hil.html", "VIRTUAL HIL", "The compiled guard inside OpenIBR's own EMT loop, with ADC, noise and delay."),
    ("ai-guard.html", "AI + GUARD", "A rule or a learned policy proposes; the guard decides. Benchmark per site."),
    ("grid-codes.html", "GRID CODES", "Sags, phase jumps and frequency ramps in one certificate; IEEE 2800 phase jumps."),
    ("fleet.html", "FLEET", "Four inverters on one feeder: settings safe alone are not always safe together."),
    ("thermal-unbalanced.html", "THERMAL + UNBALANCED", "Device heating and unbalanced faults."),
]


# ---------------------------------------------------------------- upstream list (titles and states via gh)
def refresh_upstream():
    out = []
    for repo, kind, n in sb.UPSTREAM:
        r = subprocess.run(["gh", kind, "view", str(n), "-R", repo, "--json", "number,title,state,url"],
                           capture_output=True, text=True, check=True)
        d = json.loads(r.stdout); d.update(repo=repo, kind=kind); out.append(d)
    (HERE / "data").mkdir(exist_ok=True)
    (HERE / "data" / "upstream.json").write_text(
        json.dumps({"fetched": datetime.date.today().isoformat(), "items": out}, indent=1), encoding="utf-8")
    print("refreshed site2/data/upstream.json")


def upstream_block():
    d = json.loads((HERE / "data" / "upstream.json").read_text(encoding="utf-8"))
    rows = ""
    for it in d["items"]:
        kind = "PR" if it["kind"] == "pr" else "ISSUE"
        rows += (f'<li><span class="tag">{html.escape(it["repo"])} {kind} #{it["number"]}</span>'
                 f'<a href="{it["url"]}">{html.escape(it["title"])}</a><span class="state">{it["state"]}</span></li>')
    return f'<ul class="up">{rows}</ul><p class="note">Titles and states read with <code>gh</code> on {d["fetched"]}.</p>'


# ---------------------------------------------------------------- collapsible ASCII diagrams (template markup)
# box-drawing glyphs fall back to other fonts on many devices and break the alignment, so the diagrams
# are written with box characters here and rendered as plain ASCII, which lines up in any monospace font
ASCII = str.maketrans({"┌": "+", "┐": "+", "└": "+", "┘": "+", "├": "+", "┤": "+", "┬": "+", "┴": "+", "┼": "+",
                       "─": "-", "│": "|", "▶": ">", "▼": "v", "▲": "^", "◀": "<"})


def collapsible(title, body, note=""):
    body = body.translate(ASCII)
    assert all(ord(c) < 128 for c in body), "non-ASCII character in a diagram"
    n = f'<p class="dnote">{note}</p>' if note else ""
    return ('<div class="diag"><div class="diag-head" role="button" tabindex="0" onclick="hfToggle(this)" '
            'onkeydown="if(event.key===\'Enter\'||event.key===\' \'){event.preventDefault();hfToggle(this);}">'
            f'<span class="arrow">&rarr;</span><span>{title}</span></div>'
            f'<div class="diag-body"><div class="diag-inner"><pre>{html.escape(body)}</pre>{n}</div></div></div>')


def diagrams(N):
    stack = r"""
            OFFLINE, ONCE PER DESIGN
 ┌──────────────────────────────────────────────┐
 │ PROOF                                        │
 │ energy certificate + basin condition,        │
 │ interval branch and bound over boxes of      │
 │ H x D x SCR x P0                             │
 └──────────────────────┬───────────────────────┘
                        │ proved times exported as C tables
 ┌──────────────────────▼───────────────────────┐
 │ GUARD   holdfast_guard.c   C99, no heap      │
 └──────────────────────┬───────────────────────┘
                        │ compiled into the supervisory loop
            RUNTIME, INSIDE THE INVERTER
 ┌─────────────┐   ┌─────────────┐   ┌─────────────┐
 │ ESTIMATOR   │──▶│ TUNER       │──▶│ GUARD       │
 │ SCR         │   │ rule or     │   │ admit, next │
 │ interval    │──┐│ learned     │┌─▶│ or derate   │
 └─────────────┘  │└─────────────┘│  └──────┬──────┘
                  └───────────────┘         │ (H, D) or power ceiling
                                            ▼
                 ┌─────────────────────────────────────┐
                 │ INNER CURRENT AND VOLTAGE CONTROL   │
                 │ OpenIBR firmware, not replaced      │
                 └─────────────────────────────────────┘
"""
    loop = r"""
   PCC v, i ──▶ ADC MODEL ──▶ ESTIMATOR ──▶ SCR interval [lo, hi]
                bits, noise,                    │
                delay                           ▼
                              TUNER ──▶ proposal (H, D)
                                                │
                                                ▼
                     ┌───────────── GUARD ──────────────┐
                     │ proved time >= t_req for every   │
                     │ SCR in [lo, hi] ?                │
                     └────┬─────────────────────┬───────┘
                      yes │                     │ no
                          ▼                     ▼
                 apply (H, D) through    next setting in the table;
                 OpenIBR's own setters   if none: hf_guard_derate,
                                         largest proved P0 + (H, D)
"""
    proof = r"""
  CELL   H x D x Xg x P0, all intervals   (Xg = 1 / SCR)
                    │
                    ▼
  ┌───────────────────────────────┐
  │ PRE-FAULT ANGLE BRACKET       │  from rigorous bounds on P - P0
  └───────────────┬───────────────┘
                  ▼
  ┌───────────────────────────────┐
  │ FAULT-ON ENCLOSURE            │  validated interval integration,
  │ every listed sag depth        │  H, D, Xg, P0 as intervals
  └───────────────┬───────────────┘
                  ▼
  ┌───────────────────────────────┐
  │ POST-FAULT ENERGY CHECK       │  W = H w^2 + V(delta) below the
  │ + BASIN CONDITION             │  unstable-equilibrium barrier
  └───────┬───────────────┬───────┘
     pass │               │ fail
          ▼               ▼
   PROVED TIME T     split H and D (branch and bound),
          │          retry up to the depth limit
          ▼
   C TABLE ──▶ GUARD      check: simulate at T minus 1 ms
"""
    fleet = r"""
     INV 1         INV 2         INV 3         INV 4
    (H1, D1)      (H2, D2)      (H3, D3)      (H4, D4)
    own guard     own guard     own guard     own guard
       │             │             │             │
  ─────┴─────────────┴─────┬───────┴─────────────┴────
                           │      lossy radial feeder
                     GRID TIE  (base or weak)
                           │
                        ~ GRID ~

  each guard checks:  my (H, D) is proved at my planning SCR
  the screen checks:  do the four, together, ride the same sag?
"""
    return {
        "dStack": collapsible("HOLDFAST STACK: OFFLINE PROOF TO RUNTIME", stack,
                              "The guard sits above the inner loops. It picks settings; it never replaces current or voltage control."),
        "dLoop": collapsible("RUNTIME LOOP: ONE SUPERVISORY STEP", loop,
                             f"One step every {N['silStepUs']} us in the virtual HIL. OpenIBR's controller runs at {N['silCtrlKhz']} kHz, the EMT plant at {N['silPlantKhz']} kHz."),
        "dProof": collapsible("PROOF PIPELINE: ONE CELL", proof,
                              f"{N['scrCells']} SCR cells times {N['hdCells']} (H, D) cells; checked by {N['sndFaults']} faults at T minus 1 ms through the C guard, {N['sndSlips']} slips."),
        "dFleet": collapsible("FLEET: FOUR GUARDS, ONE FEEDER", fleet,
                              f"Weak tie: {N['flWeakFail']} of {N['flWeakN']} locally admitted combos fail a grid sag together while every member rides it alone. Base tie: {N['flBaseFail']} of {N['flBaseN']}."),
    }


# ---------------------------------------------------------------- box row in the style of the cluster-screen site
def pipe(cells):
    out = ""
    for k, (title, text, href, shade) in enumerate(cells, 1):
        t = f'<a href="{href}">{title}</a>' if href else title
        out += f'<div class="{"d" if shade else ""}"><b>{k}. {t}</b>{text}</div>'
    return f'<div class="pipe" style="--n:{len(cells)}">{out}</div>'


def pipes(N):
    return {
        "pipeOffline": pipe([
            ("Model", "Generic grid-forming inverter (virtual synchronous machine, current limiter) on a Thevenin grid of strength SCR.", "", False),
            ("Proof", "Energy certificate and basin condition on whole boxes of H, D, SCR and power.", "proof.html", False),
            ("Tables", "Proved ride-through times exported as C headers.", "guard.html", False),
            ("Check", "Faults simulated just short of every proved time; any slip would be a bug.", "#validation", True),
        ]),
        "pipeRuntime": pipe([
            ("Estimator", "SCR interval from PCC voltage and current.", "estimator.html", False),
            ("Tuner", "A rule or a learned policy proposes inertia H and damping D.", "ai-guard.html", False),
            ("Guard", "Admits only if the proved time covers the requirement for every SCR in the interval.", "guard.html", False),
            ("Derate", "Nothing proved: largest proved power and a setting, instead of a guess.", "guard.html", True),
            ("Inner control", "OpenIBR's current and voltage loops run as before.", "virtual-hil.html", False),
        ]),
    }


# ---------------------------------------------------------------- result-file sections
def section_md(rel, heading):
    t = (ROOT / rel).read_text(encoding="utf-8")
    m = re.search(r"^## " + re.escape(heading) + r"[^\n]*\n(.*?)(?=^## |\Z)", t, re.S | re.M)
    assert m, f"{rel}: no section {heading}"
    return m.group(1).strip()


def limits_from(rel, heading, skip=None):
    if any(rel in v["files"] for v in PENDING.values()) and not re.search(
            r"^## " + re.escape(heading), (ROOT / rel).read_text(encoding="utf-8"), re.M):
        return f'<p class="note">No "{html.escape(heading)}" section in <code>{rel}</code>; see the full result above.</p>'
    items = [x for x in hn._bullets(section_md(rel, heading)) if not (skip and skip in x)]
    return (f'<ul class="limits">' + "".join(f"<li>{sb.inline(x)}</li>" for x in items)
            + f'</ul><p class="src">From <a href="{BLOB + rel}"><code>{rel}</code></a>, section "{html.escape(heading)}", at build time.</p>')


def readme_limits(keys=None):
    items = hn.readme_limits()
    if keys: items = [x for x in items if any(k in x for k in keys)]
    assert items, keys
    return '<ul class="limits">' + "".join(f"<li>{sb.inline(x)}</li>" for x in items) + "</ul>"


def pending_block(name):
    got = pending(name)
    if not got:
        return f"<!-- pending: {name} (no result file yet: {', '.join(PENDING[name]['files'])}) -->"
    rel, md = got
    head = hn.headline(md)
    full = re.sub(r"^# .*\n", "", md, count=1)
    return (f'<div class="pend"><h3>{html.escape(PENDING[name]["title"]).upper()}.</h3>'
            f'<div class="md">{sb.md_to_html(head, top=4)}</div>'
            f'<p class="src">Rendered from <a href="{BLOB + rel}"><code>{rel}</code></a> at build time.</p>'
            f'<details><summary>Full result</summary><div class="md">{sb.md_to_html(full, top=4)}</div></details></div>')


def papers_block():
    return '<ul class="papers">' + "".join(
        f'<li><a href="{p}">{html.escape(t)}</a><span>{p.rsplit("/", 1)[1]}</span></li>' for p, t in PAPER.values()) + "</ul>"


def parts_block(current=None):
    rows = ""
    for f, lab, line in PAGES:
        if f == current: continue
        state = "" if (f != "thermal-unbalanced.html" or pending("phys")) else ' <span class="state">PENDING</span>'
        rows += f'<li><a href="{f}">{lab}</a>{state}<span>{html.escape(line)}</span></li>'
    return f'<ul class="parts">{rows}</ul>'


# ---------------------------------------------------------------- page shell (the template's head, CSS and three.js background)
SHELL = (HERE / "shell.html").read_text(encoding="utf-8")


def section(label, body):
    return (f'<section class="section"><div class="section-label">{label}</div>'
            f'<div class="section-content">{body}</div></section>')


def render(src_name, N, T, blocks, used, current):
    src = (HERE / "src" / src_name).read_text(encoding="utf-8")
    m = re.match(r"<!--\s*title:\s*(.*?)\s*-->\s*", src)
    title = m.group(1); src = src[m.end():]

    def cond(mm):
        neg, name, body = mm.group(1) == "IFNOT", mm.group(2), mm.group(3)
        return body if (pending(name) is not None) != neg else ""
    src = re.sub(r"\{\{(IF|IFNOT):(\w+)\}\}(.*?)\{\{/\1\}\}", cond, src, flags=re.S)

    def rep(mm):
        k = mm.group(1)
        if k.startswith("T:"):
            t = T[k[2:]]; return sb.table_html(t["head"], t["rows"], src=t["src"])
        if k.startswith("B:"):
            b = k[2:]
            if b == "parts": return parts_block(current)
            return blocks[b]
        if k.startswith("L:"):
            _, rel, head, *skip = k.split(":"); return limits_from(rel, head, skip[0] if skip else None)
        if k.startswith("P:"): return pending_block(k[2:])
        if k not in N: raise KeyError(f"{src_name}: unknown placeholder {k}")
        used.setdefault(k, {"value": N[k], "source": SRCMAP[k]})
        return html.escape(N[k])
    body = re.sub(r"\{\{([^{}]+)\}\}", rep, src)
    assert "{{" not in body, f"{src_name}: unresolved placeholder"

    head, *secs = re.split(r"^@@ ", body, flags=re.M)
    content = head
    for s in secs:
        label, rest = s.split("\n", 1)
        content += section(label.strip(), rest)
    sub = current is not None
    back = '<a class="back" href="index.html">&larr; HOLDFAST</a>' if sub else ""
    out = SHELL.replace("%%TITLE%%", html.escape(title)).replace("%%BACK%%", back).replace("%%CONTENT%%", content)
    return out, src


SRCMAP = {}

ALLOW = {"C99", "2800", "2022", "2800-2022", "1", "2", "3", "4", "5", "2026", "Cortex-M7", "-O2", "-Os", "x86",
         "p50", "w^2", "H1", "D1", "H2", "D2", "H3", "D3", "H4", "D4", "2.0", "2025"}


def lint_digits(name, src):
    text = re.sub(r"\{\{[^}]+\}\}", " ", src)
    text = re.sub(r"<[^>]+>", " ", text)
    text = re.sub(r"&#?\w+;", " ", text)
    return sorted({w for w in re.findall(r"[#\w.\-]*\d[\w.\-]*", text) if w.strip(".") not in ALLOW and not w[0].isalpha()})


def main():
    if "--refresh-upstream" in sys.argv: refresh_upstream()
    bk = hn.load(); N, T = bk.N, bk.T
    SRCMAP.update(bk.SRC)
    have = {k: pending(k) is not None for k in PENDING}
    blocks = {"upstream": upstream_block(), "verdict": sb.verdict_block(), "limits": readme_limits(),
              "papers": papers_block(), **diagrams(N), **pipes(N)}
    for nm, keys in {"limGuard": ["The C guard uses", "Timing on an x86"],
                     "limTuner": ["adaptive policy is a rule", "The guard takes an SCR interval"],
                     "limEst": ["The guard takes an SCR interval", "Estimator, 40"],
                     "limHil": ["Closed loop, 300", "Timing on an x86"]}.items():
        blocks[nm] = readme_limits(keys)
    used, flagged = {}, {}
    files = [("index.html", None)] + [(f, f) for f, _, _ in PAGES]
    for f, cur in files:
        out, src = render(f, N, T, blocks, used, cur)
        assert "\u2014" not in out and "&" + "mdash;" not in out, f"em dash in {f}"
        (HERE / f).write_text(out, encoding="utf-8")
        hits = lint_digits(f, src)
        if hits: flagged[f] = hits
    (HERE / "numbers_used.json").write_text(json.dumps(used, indent=1), encoding="utf-8")
    print(f"wrote {len(files)} pages, {len(used)} numbers from JSON; pending parts: "
          + ", ".join(f"{k} {'shown' if v else 'pending'}" for k, v in have.items()))
    for f, h in flagged.items():
        print(f"  digits typed in src/{f} (check each is a name, not a result):", h)


if __name__ == "__main__":
    main()
