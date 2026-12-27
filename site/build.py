"""Build site/index.html from site/template.html and the repo's result files.

  python site/build.py                     # write index.html (and numbers_used.json, the audit list)
  python site/build.py --refresh-upstream  # first refresh data/upstream.json with `gh` (titles and states)

Placeholders in the template:
  {{key}}            a scalar from hfnumbers.load().N
  {{T:name}}         a table from hfnumbers.load().T
  {{B:name}}         a generated block (diagram, limits, upstream, pending sections)
Unknown placeholders stop the build. After writing, the build lists every digit that appears in the template
outside placeholders, so hand-typed numbers are easy to spot (the allowlist below is names and standards, not results).
"""
import html, json, pathlib, re, subprocess, sys, datetime
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import hfnumbers as hn

SITE = pathlib.Path(__file__).resolve().parent
ROOT = SITE.parent
REPO = "https://github.com/sehajr-singhs/holdfast"
BLOB = REPO + "/blob/main/"

UPSTREAM = [("HeronPower/OpenIBR", "pr", 22), ("HeronPower/OpenIBR", "pr", 25), ("HeronPower/OpenIBR", "pr", 26),
            ("HeronPower/OpenIBR", "issue", 24),
            ("PowerGridModel/power-grid-model", "pr", 1780), ("PowerGridModel/power-grid-model", "pr", 1784),
            ("PowerGridModel/power-grid-model", "issue", 1782)]


def refresh_upstream():
    out = []
    for repo, kind, n in UPSTREAM:
        r = subprocess.run(["gh", kind, "view", str(n), "-R", repo, "--json", "number,title,state,url"],
                           capture_output=True, text=True, check=True)
        d = json.loads(r.stdout); d.update(repo=repo, kind=kind); out.append(d)
    data = {"fetched": datetime.date.today().isoformat(), "items": out}
    (SITE / "data").mkdir(exist_ok=True)
    (SITE / "data" / "upstream.json").write_text(json.dumps(data, indent=1), encoding="utf-8")
    print("refreshed data/upstream.json")


# ---------- small markdown to HTML (enough for the repo's result files)
def inline(s):
    s = html.escape(s, quote=False)
    s = re.sub(r"`([^`]+)`", r"<code>\1</code>", s)
    s = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", s)
    s = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", lambda m: f'<a href="{m.group(2) if m.group(2).startswith("http") else BLOB + m.group(2)}">{m.group(1)}</a>', s)
    return s


def md_to_html(md, top=3):
    out, para, lines = [], [], md.splitlines()
    i = 0
    def flush():
        if para: out.append("<p>" + inline(" ".join(para)) + "</p>"); para.clear()
    while i < len(lines):
        ln = lines[i]
        if ln.startswith("```"):
            flush(); j = i + 1; code = []
            while j < len(lines) and not lines[j].startswith("```"): code.append(lines[j]); j += 1
            out.append("<pre>" + html.escape("\n".join(code)) + "</pre>"); i = j + 1; continue
        m = re.match(r"^(#+)\s+(.*)", ln)
        if m:
            flush(); lvl = min(6, len(m.group(1)) - 1 + top - 1)
            out.append(f"<h{max(lvl, top)}>{inline(m.group(2))}</h{max(lvl, top)}>"); i += 1; continue
        if ln.startswith("|"):
            flush(); rows = []
            while i < len(lines) and lines[i].startswith("|"):
                cells = [c.strip() for c in lines[i].strip().strip("|").split("|")]
                if not all(re.fullmatch(r":?-+:?", c) for c in cells): rows.append(cells)
                i += 1
            out.append(table_html(rows[0], rows[1:], raw=True)); continue
        if ln.startswith("- "):
            flush(); items = []
            while i < len(lines) and (lines[i].startswith("- ") or (lines[i].startswith("  ") and lines[i].strip())):
                if lines[i].startswith("- "): items.append(lines[i][2:].strip())
                else: items[-1] += " " + lines[i].strip()
                i += 1
            out.append("<ul>" + "".join(f"<li>{inline(x)}</li>" for x in items) + "</ul>"); continue
        if not ln.strip() or ln.startswith("<!--"):
            flush(); i += 1; continue
        para.append(ln.strip()); i += 1
    flush()
    return "\n".join(out)


def table_html(head, rows, raw=False, src=None, num_from=1):
    f = inline if raw else html.escape
    h = "".join(f"<th>{f(c)}</th>" for c in head)
    body = ""
    for r in rows:
        cells = []
        for j, c in enumerate(r):
            cls = ' class="n"' if j >= num_from and re.match(r"^[+\-]?[0-9.,]+", str(c)) else ""
            cells.append(f"<td{cls}>{f(str(c))}</td>")
        body += "<tr>" + "".join(cells) + "</tr>"
    cap = f'<div class="src">source: <a href="{BLOB + src}"><code>{src}</code></a></div>' if src else ""
    return f'<div class="tw"><table><thead><tr>{h}</tr></thead><tbody>{body}</tbody></table></div>{cap}'


# ---------- generated blocks
def diagram(N, have):
    """Architecture: offline proof and code generation, runtime loop inside OpenIBR's EMT harness, scale, codes, physics."""
    def box(x, y, w, h, title, sub, cls="", num=""):
        s = f'<g class="node {cls}"><rect x="{x}" y="{y}" width="{w}" height="{h}" rx="3"/>'
        tx = x + 14
        if num: s += f'<text class="num" x="{tx}" y="{y + 24}">{num}</text>'; tx += 26
        s += f'<text class="t" x="{tx}" y="{y + 24}">{title}</text>'
        for k, line in enumerate(sub):
            s += f'<text class="s" x="{x + 14}" y="{y + 46 + 16 * k}">{line}</text>'
        return s + "</g>"
    def arrow(x1, y1, x2, y2, cls=""):
        return f'<line class="ar {cls}" x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" marker-end="url(#ah)"/>'
    pend = lambda k: "" if have[k] else "pending"
    g = []
    g.append('<text class="lane" x="0" y="20">OFFLINE, ONCE PER DESIGN</text>')
    g.append(box(0, 32, 430, 98, "Proof", ["energy (Lyapunov) certificate, basin condition", "interval branch and bound over SCR cells",
                                             "power ceiling, joint sag + jump + ramp"], num="01"))
    g.append(box(510, 32, 250, 98, "C99 guard", ["tables from the proofs", f"no heap, {N['fpRam']} bytes RAM", f"{N['fpCode']} bytes code (loop build)"], num="02"))
    g.append(arrow(430, 81, 504, 81))
    g.append(f'<text class="lane" x="0" y="182">RUNTIME, EVERY {N["silStepUs"]} US, INSIDE OPENIBR\'S EMT LOOP</text>')
    g.append('<rect class="frame" x="-8" y="192" width="1016" height="190" rx="6"/>')
    g.append(box(0, 212, 180, 92, "Estimator", ["set-membership", "SCR interval", f"{N['smStateBytes']} B state"], num="04"))
    g.append(box(225, 212, 190, 92, "Tuner", ["rule or learned", "proposes (H, D)"], num="03"))
    g.append(box(510, 212, 250, 92, "Guard", ["admit, try the next", "setting, or return", "a power ceiling"], cls="accent"))
    g.append(box(805, 212, 195, 92, "OpenIBR", [f"controller {N['silCtrlKhz']} kHz", f"EMT plant {N['silPlantKhz']} kHz"]))
    g.append(arrow(180, 258, 219, 258)); g.append(arrow(415, 258, 504, 258)); g.append(arrow(760, 258, 799, 258))
    g.append(arrow(635, 130, 635, 206))
    g.append('<text class="s" x="645" y="176">tables</text>')
    g.append('<polyline class="ar" points="902,304 902,340 90,340 90,310" marker-end="url(#ah)"/>')
    g.append(f'<text class="s" x="250" y="364">{N["silAdcBits"]}-bit ADC, sensor noise, {N["silDelay"]}-sample delay</text>')
    g.append('<text class="num" x="800" y="370">05</text>')
    g.append('<text class="s" x="826" y="370" font-weight="600">virtual HIL</text>')
    g.append('<text class="lane" x="0" y="420">SCALE, GRID CODES, PHYSICS</text>')
    g.append(box(0, 432, 300, 82, "Fleet", ["interaction screen: safe alone", "is not safe together" if have["fleet"] else "pending"], cls=pend("fleet"), num="06"))
    g.append(box(350, 432, 320, 82, "Grid codes", ["sag + phase jump + freq. ramp",
                                                  "one certificate" + ("" if have["joint"] else ": pending")], num="07"))
    g.append(box(720, 432, 280, 82, "Thermal, unbalanced", ["device limits, unbalanced", "faults" + ("" if have["phys"] else ": pending")], cls=pend("phys"), num="08"))
    return ('<svg class="arch" viewBox="-10 0 1020 520" role="img" aria-label="Holdfast architecture: offline proof, generated guard, '
            'runtime loop inside the OpenIBR EMT harness, fleet, grid codes and physics">'
            '<defs><marker id="ah" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">'
            '<path d="M0,0 L10,5 L0,10 z"/></marker></defs>' + "".join(g) + "</svg>")


def terminal_block():
    """The README's Run commands, as terminal lines. Every line is in the HTML; the page script types them out."""
    lines = []
    for c in hn.readme_run():
        m = re.match(r"^(.*?)(\s+#.*)?$", c)
        cmd, com = m.group(1), (m.group(2) or "")
        lines.append(f'<span class="tl"><span class="ps">$ </span><span class="cmd">{html.escape(cmd)}</span>'
                     + (f'<span class="com">{html.escape(com)}</span>' if com else "") + "</span>")
    return "".join(lines)


def verdict_block():
    """Per-site outcome of each tuning policy, from bench/benchmark.json and bench/benchmark_learned.json."""
    bm = json.loads((ROOT / "bench/benchmark.json").read_text(encoding="utf-8"))
    bl = json.loads((ROOT / "bench/benchmark_learned.json").read_text(encoding="utf-8"))
    scr = [r["SCR"] for r in bm["rows"]]
    assert scr == [r["SCR"] for r in bl["rows"]], "benchmarks use different sites"
    pol = [("one fixed setting", bm, "fixed", ""), ("rule tuned on a test list", bm, "adaptive", ""),
           ("learned MLP, unchecked", bl, "learned", ""),
           ("rule + Holdfast guard", bm, "guarded", "g"), ("learned MLP + Holdfast guard", bl, "learned_guarded", "g")]
    head = "".join(f"<th>SCR {hn.num(s)}</th>" for s in scr)
    body = ""
    for lab, src, key, cls in pol:
        cells, hs = "", []
        for r in src["rows"]:
            v = r[key]["rides_all"]
            if r[key]["H"] is not None: hs.append(r[key]["H"])
            if v is True: cells += '<td><span class="v ok" title="rides every required sag"><span class="lg">rides</span><span class="sh">ok</span></span></td>'
            elif v is False: cells += '<td><span class="v bad" title="fails a required sag"><span class="lg">fails</span><span class="sh">fail</span></span></td>'
            else: cells += '<td><span class="v none" title="no certified setting: derate or report"><span class="lg">no proved setting</span><span class="sh">none</span></span></td>'
        nf = sum(1 for r in src["rows"] if r[key]["rides_all"] is False)
        body += (f'<tr class="{cls}"><th scope="row">{html.escape(lab)}</th>{cells}'
                 f'<td class="n fc">{nf} of {len(scr)}</td><td class="n">{hn.f2(sum(hs) / len(hs))} s</td></tr>')
    return (f'<div class="tw"><table class="verdict"><thead><tr><th>policy</th>{head}<th class="fc">fails</th><th>mean H</th></tr></thead>'
            f'<tbody>{body}</tbody></table></div><div class="src">source: <a href="{BLOB}bench/benchmark.json"><code>bench/benchmark.json</code></a>, '
            f'<a href="{BLOB}bench/benchmark_learned.json"><code>bench/benchmark_learned.json</code></a></div>')


def limits_block():
    return "<ul class=\"limits\">" + "".join(f"<li>{inline(x)}</li>" for x in hn.readme_limits()) + "</ul>"


def upstream_block():
    d = json.loads((SITE / "data" / "upstream.json").read_text(encoding="utf-8"))
    rows = ""
    for it in d["items"]:
        kind = "PR" if it["kind"] == "pr" else "issue"
        rows += (f'<li><span class="tag">{html.escape(it["repo"])} {kind} #{it["number"]}</span>'
                 f'<a href="{it["url"]}">{html.escape(it["title"])}</a> <span class="state">{it["state"].lower()}</span></li>')
    return f'<ul class="up">{rows}</ul><p class="note">Titles and states read with <code>gh</code> on {d["fetched"]}.</p>'


INTRO = {
    "fleet": "Several inverters on one feeder. Each one's guard only knows its own grid strength, so the question is whether settings that are safe one at a time stay safe together.",
    "fleet2": "A second pass at the fleet question, rendered from its result file.",
    "est": "The set-membership estimator's result file, rendered at build time.",
    "joint": "The joint grid-code certificate, rendered from its result file.",
    "phys": "The proofs above assume balanced faults and ignore device heating. This part adds them, rendered from its result file.",
}


def pending_block(name, section=None):
    """Render a pending part from its result file. If the file is missing, render nothing (an HTML comment only).
    The headline of the result file is shown, the full file sits in a details element.
    section = (anchor, label) wraps it in a full page section."""
    got = hn.pending(name)
    if not got:
        return f"<!-- pending: {name} (no result file yet: {', '.join(hn.PENDING[name]['files'])}) -->"
    rel, md = got
    head = hn.headline(md)
    full = re.sub(r"^# .*\n", "", md, count=1)
    inner = (f'<p>{html.escape(INTRO[name])}</p>'
             f'<div class="md">{md_to_html(head, top=4)}</div>'
             f'<p class="note">Rendered from <a href="{BLOB + rel}"><code>{rel}</code></a> at build time.</p>'
             f'<details><summary>Full result</summary><div class="md">{md_to_html(full, top=4)}</div></details>')
    if section:
        a, lab = section
        return (f'<section class="section" id="{a}"><div class="section-label">{lab}</div>'
                f'<div class="section-content"><h2>{html.escape(hn.PENDING[name]["title"])}.</h2>{inner}</div></section>')
    return f'<div class="pend"><h3>{html.escape(hn.PENDING[name]["title"])}</h3>{inner}</div>'


ALLOW = {"C99", "2800", "2022", "2800-2022", "1", "2", "3", "4", "5", "6", "2-D", "3-D", "#22", "#25", "#26", "#24", "#1780",
         "#1784", "#1782", "2.0", "404", "01", "02", "03", "04", "05", "06", "07", "08", "06b", "2026", "Cortex-M7"}


def main():
    if "--refresh-upstream" in sys.argv: refresh_upstream()
    bk = hn.load(); N, T = bk.N, bk.T
    have = {k: hn.pending(k) is not None for k in hn.PENDING}
    blocks = {"diagram": diagram(N, have), "limits": limits_block(), "upstream": upstream_block(),
              "terminal": terminal_block(), "verdict": verdict_block(),
              "fleet": pending_block("fleet", ("fleet", "06 Fleet.")),
              "fleetTwo": pending_block("fleet2", ("fleet2", "06b Fleet.")),
              "phys": pending_block("phys", ("phys", "08 Physics.")),
              "est": pending_block("est"), "joint": pending_block("joint"),
              "stageFleet": ('<li><a href="#fleet"><i>06</i>Fleet</a>Several inverters on one feeder: do settings that are safe alone stay safe together?</li>'
                             if have["fleet"] else '<li><span class="pl"><i>06</i>Fleet</span>Several inverters on one feeder. Pending.</li>'),
              "stagePhys": ('<li><a href="#phys"><i>08</i>Thermal, unbalanced</a>Device heating and unbalanced faults.</li>'
                            if have["phys"] else '<li><span class="pl"><i>08</i>Thermal, unbalanced</span>Device heating and unbalanced faults. Pending.</li>')}
    tpl = (SITE / "template.html").read_text(encoding="utf-8")
    used = {}

    def rep(m):
        k = m.group(1)
        if k.startswith("T:"):
            t = T[k[2:]]; return table_html(t["head"], t["rows"], src=t["src"])
        if k.startswith("B:"): return blocks[k[2:]]
        if k not in N: raise KeyError(f"unknown placeholder {k}")
        used[k] = {"value": N[k], "source": bk.SRC[k]}
        return html.escape(N[k])
    out = re.sub(r"\{\{([A-Za-z:]+)\}\}", rep, tpl)
    assert "{{" not in out, "unresolved placeholder"
    (SITE / "index.html").write_text(out, encoding="utf-8")
    (SITE / "numbers_used.json").write_text(json.dumps(used, indent=1), encoding="utf-8")
    # lint: digits typed into the template itself
    text = re.sub(r"\{\{[^}]+\}\}", " ", tpl)
    text = re.sub(r"<(style|script)>.*?</\1>", " ", text, flags=re.S)
    text = re.sub(r"<[^>]+>", " ", text)
    text = re.sub(r"&#?\w+;", " ", text)
    hits = sorted({w for w in re.findall(r"[#\w.\-]*\d[\w.\-]*", text) if w.strip(".") not in ALLOW})
    print(f"wrote index.html: {len(used)} numbers from JSON, {len(T)} tables; result files: "
          + ", ".join(f"{k} {'shown' if v else 'pending'}" for k, v in have.items()))
    if hits: print("digits typed in template (check each is a name, not a result):", hits)
    # no em dashes
    assert "\u2014" not in out and "&" + "mdash;" not in out, "em dash in output"


if __name__ == "__main__":
    main()
