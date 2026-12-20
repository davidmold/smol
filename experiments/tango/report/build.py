#!/usr/bin/env python3
"""Build the Two to Tango results report (static HTML, no dependencies).

    python3 build.py        (from experiments/tango/report/)

Reads the repo's result files (paths below) and data/world_fates.tsv (from tools/world_fates.py,
run read-only on aida), writes the pages here and the CSV downloads to downloads/.
Every chart's data is embedded in its page as JSON, so the site works from file://.
"""
import collections
import csv
import datetime
import html
import json
import os
import statistics
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
TANGO = os.path.dirname(HERE)
DL = os.path.join(HERE, "downloads")

# ---------------------------------------------------------------- design facts
LAYOUTS = [("W1", "WORLD1 125×100"), ("W3", "WORLD3 250×50")]
LAYOUT_LABEL = dict(LAYOUTS)
LEVELS = ["same/act", "other/act", "other/pas", "same/pas"]
LEVEL_TEXT = {
    "same/act": "I and R on the active: the active's code copies the active",
    "other/act": "I on the active, R on the passive: the active's code copies the passive",
    "other/pas": "I on the passive, R on the active: the passive's code copies the active",
    "same/pas": "I and R on the passive: the passive's code copies the passive",
}
LEVEL_CODE = {"same/act": "SA", "other/act": "OA", "other/pas": "OP", "same/pas": "SP"}

FOUNDERS = [
    dict(key="orig", label="orig", name="original seed", irmap="orig",
         seq="WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$BLUBO^B>C$=?>$$BLUBO%}OYHOB",
         origin="The classic Stringmol seed replicator (designs/evolved.txt, “seed”).",
         t1="16 (I1/I2, R0/R2, W1/W2, F1/F2)", runs="batch 1; confirmatory"),
    dict(key="P16", label="P16", name="P16", irmap="P16",
         seq="WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$Z>B$BLUBO^B>C$=?UBO>?UBO>?UBO>$BLUBO===%}OYHOB",
         origin="Original seed with a minimal code change (edit distance 20): <code>$Z>B</code> puts R at "
                "position 0, and a <code>?UBO</code> stop test repeated three times, then <code>===</code>. "
                "Head unchanged.",
         t1="26 (+4 added after checking)", runs="batch 2; confirmatory"),
    dict(key="S16", label="S16", name="S16", irmap="S16",
         seq="WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$Z>B$BLUBO>C$=?UBO>?UBO>?UBO>$BLUBO===%}OYHOB",
         origin="P16 without its <code>^B</code> (edit distance 22 from the original).",
         t1="28 (+6 added after checking)", runs="batch 2; confirmatory"),
    dict(key="sr4", label="sr4", name="sr4", irmap="sr4",
         seq="$^$?$^$?$$$BLU>C$=?BLU>?BLU>?BLU>?BLU>$$BLU===%}OYH",
         origin="Self-replicator built from Simon's <code>$$$OX$BLUBO…</code> design: a <code>$^$?</code> prefix "
                "that binds front to front, and a <code>?BLU</code> stop test repeated four times.",
         t1="36", runs="batch 2; confirmatory"),
    dict(key="sr4pad", label="sr4pad", name="sr4pad (run name “padsr4”)", irmap="sr4pad",
         seq="$^$?$^$?$$$BLU>C$=?BLU>?BLU>?BLU>?BLU>$$BLU===%}KMDSDXCJDACRZCADTPWOYH",
         origin="sr4 with 19 random letters (positions 48–66) inside the copied part, so a copy takes "
                "about as many steps as the original seed's (230 vs 231).",
         t1="36 (= sr4)", runs="batch 2"),
    dict(key="pi1", label="pi1", name="pi1", irmap="pi1",
         seq="RAKEDQWGENXRQDJT$Z>B$BLU>C$=?BLU>?BLU>?BLU>?BLU>$$BLU===%}OYH",
         origin="sr4's copy program behind a 16-letter head and <code>$Z>B</code> (designs/selfrep.txt).",
         t1="28 (+8 added after checking)", runs="batch 2"),
    dict(key="simon3", label="simon3", name="simon3", irmap="simon3",
         seq="$$??$$OX$BLU>C$=?BLU>$$BLU===%}OYH",
         origin="Simon's 3-letter-tag original (designs/selfrep.txt).",
         t1="none by the 15/20 rule (9–13 of 20 seeds where it binds)", runs="batch 2, partial"),
]
FKEYS = [f["key"] for f in FOUNDERS]
MAIN = [f for f in FOUNDERS if f["key"] != "simon3"]  # simon3 is partial: kept out of the main tables
FLABEL = {f["key"]: f["label"] for f in FOUNDERS}

CONDS = [f"I{i}R{r}W{w}F{f}" for i in "012" for r in "012" for w in "012" for f in "012"]
# Conditions T1's self-copy screen failed but added to a founder's analysed set after checking that the arena
# worlds replicate (pi1 18 Dec: t2b2/pi1_nv; P16 and S16 20 Dec: t2b2/nv_P16S16).
ADDED = {
    "pi1": ["I0R0W1F2", "I0R0W2F2", "I0R1W0F0", "I0R1W1F2", "I0R1W2F0", "I0R1W2F2", "I0R2W1F2", "I0R2W2F2"],
    "P16": ["I0R0W0F2", "I0R0W2F2", "I0R2W0F0", "I0R2W2F0"],
    "S16": ["I0R0W1F2", "I0R0W2F2", "I0R1W2F2", "I0R2W0F2", "I0R2W1F2", "I0R2W2F2"],
}
# added conditions carried by a screen-passing ^ point mutant (not a self-made helper)
MUTANT = {("P16", "I0R0W0F2"), ("S16", "I0R2W0F2")}
PI1_ADDED = ADDED["pi1"]
ADDED_TEXT = "pi1 8, P16 4, S16 6 added after checking"


def is_added(f, c):
    return c in ADDED.get(f, ())


def digits_to_cond(d):
    return f"I{d[0]}R{d[1]}W{d[2]}F{d[3]}"


def viable_sets():
    v = {"orig": {c for c in CONDS if c[1] in "12" and c[3] in "02" and c[5] in "12" and c[7] in "12"}}
    for k, fn in [("sr4", "sr4"), ("sr4pad", "padsr4"), ("P16", "P16"), ("S16", "S16"), ("pi1", "pi1")]:
        with open(os.path.join(TANGO, "t2b2", f"viable_{fn}.txt")) as f:
            v[k] = {digits_to_cond(x.strip()) for x in f if x.strip()}
    v["simon3"] = set()
    # the viable_<f>.txt files hold the analysed sets (pi1 36 since 18 Dec, P16 30 and S16 34 since 20 Dec):
    # T1-viable plus ADDED; "viable" here stays T1's call
    for f, add in ADDED.items():
        assert set(add) <= v[f], (f, set(add) - v[f])
        v[f] -= set(add)
    assert len(v["orig"]) == 16 and len(v["pi1"]) == 28 and len(v["sr4"]) == 36
    assert len(v["P16"]) == 26 and len(v["S16"]) == 28
    return v


def irmaps():
    out = {}
    for f in FOUNDERS:
        with open(os.path.join(TANGO, "irmap", f"irmap_{f['irmap']}.tsv")) as fh:
            out[f["key"]] = {r["condition"]: r["level"] for r in csv.DictReader(fh, delimiter="\t")}
    return out


def fates():
    with open(os.path.join(HERE, "data", "world_fates.tsv")) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ---------------------------------------------------------------- page shell
# (file, nav title, page module in pages/ or None for the two built here). A page is linked in the nav
# once its module exists; each module defines build(B), B being this module (shared helpers below).
PAGES = [
    ("index.html", "Overview", None),
    ("survival.html", "Survival", None),
    ("deaths.html", "Deaths", "p3_deaths"),
    ("survivors.html", "Survivors", "p4_survivors"),
    ("sh2024.html", "S&H 2024 measures", "p5_sh2024"),
    ("tests.html", "Pre-registered tests", "p6_tests"),
    ("observations.html", "Observations", "p7_observations"),
    ("definitions.html", "Definitions", "p8_definitions"),
    ("open.html", "Open checks", "p9_open"),
]
PAGES = [(f, t, m is None or os.path.exists(os.path.join(HERE, "pages", m + ".py")), m) for f, t, m in PAGES]


def git_rev():
    try:
        return subprocess.check_output(["git", "-C", HERE, "rev-parse", "--short", "HEAD"], text=True).strip()
    except Exception:
        return "?"


def page(fname, title, body, data=None, script=""):
    nav = []
    for i, (fn, t, built, _m) in enumerate(PAGES, 1):
        inner = f'<span class="num">{i}</span>{html.escape(t)}'
        if built:
            cls = ' class="here"' if fn == fname else ""
            nav.append(f'<a href="{fn}"{cls}>{inner}</a>')
        else:
            nav.append(f'<span class="soon" title="not built yet">{inner}</span>')
    blobs = "".join(
        f'<script type="application/json" id="{k}">{json.dumps(v, separators=(",", ":"))}</script>\n'
        for k, v in (data or {}).items())
    stamp = datetime.date.today().isoformat()
    out = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{html.escape(title)} · Two to Tango results</title>
<link rel="stylesheet" href="assets/report.css">
<script src="assets/report.js"></script>
</head>
<body>
<header class="top"><div class="top-inner">
  <div class="brand"><h1>Two to Tango: results</h1><span class="sub">Stringmol pointer-side experiments (T2)</span>
  <span class="spacer"></span><button class="theme-btn" id="theme-btn" type="button">Dark</button></div>
  <nav class="pages" aria-label="Report pages">{''.join(nav)}</nav>
</div></header>
<main>
{body}
</main>
<footer>Built {stamp} from repo commit {git_rev()} by <code>experiments/tango/report/build.py</code>.</footer>
{blobs}<script>{script}</script>
</body>
</html>
"""
    with open(os.path.join(HERE, fname), "w") as f:
        f.write(out)


def write_csv(name, header, rows):
    os.makedirs(DL, exist_ok=True)
    with open(os.path.join(DL, name), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def scope(*parts):
    """Scope caption for a chart: scope("Exploratory", "Batches 1–2", "T1-viable conditions", "Survivors only",
    "1.5M–2M steps"). The first part is the kind (Exploratory / Pre-registered / Design); keep the order:
    kind · runs · conditions · worlds · window."""
    out = []
    for i, p in enumerate(parts):
        cls = ' class="kind-confirmatory"' if i == 0 and p.lower().startswith("pre-registered") else ""
        out.append(f"<span{cls}>{html.escape(p)}</span>")
    return f'<div class="scope" aria-label="scope">{"".join(out)}</div>'


def pend(text="pending"):
    return f'<span class="pending">{html.escape(text)}</span>'


# ---------------------------------------------------------------- survival data
def survival_data():
    V, IRM, F = viable_sets(), irmaps(), fates()
    cells = {}
    for x in F:
        if x["source"] == "t2c":
            continue
        k = (x["founder"], x["layout"], x["cond"])
        c = cells.setdefault(k, {"a": 0, "n": 0, "ext": [], "inc": 0})
        if x["status"] == "alive":
            c["a"] += 1
            c["n"] += 1
        elif x["status"] == "extinct":
            c["n"] += 1
            c["ext"].append(int(x["step"]))
        else:
            c["inc"] += 1
    grid = []
    for fk in FKEYS:
        for lay, _ in LAYOUTS:
            for cond in CONDS:
                c = cells.get((fk, lay, cond), {"a": 0, "n": 0, "ext": [], "inc": 0})
                grid.append({
                    "f": fk, "l": lay, "c": cond, "a": c["a"], "n": c["n"], "inc": c["inc"],
                    "med": int(statistics.median(c["ext"])) if c["ext"] else None,
                    "max": max(c["ext"]) if c["ext"] else None,
                    "lv": IRM[fk][cond], "v": 1 if cond in V[fk] else 0,
                    "add": 1 if is_added(fk, cond) else 0, "mut": 1 if (fk, cond) in MUTANT else 0,
                })
    conf = collections.defaultdict(lambda: {"a": 0, "n": 0, "ext": []})
    for x in F:
        if x["source"] != "t2c":
            continue
        c = conf[(x["founder"], x["layout"], x["cond"])]
        c["n"] += 1
        if x["status"] == "alive":
            c["a"] += 1
        else:
            c["ext"].append(int(x["step"]))
    confl = [{"f": f, "l": l, "c": c, "a": v["a"], "n": v["n"],
              "med": int(statistics.median(v["ext"])) if v["ext"] else None,
              "lv": IRM[f][c]} for (f, l, c), v in sorted(conf.items())]
    return grid, confl


# ---------------------------------------------------------------- pages
def overview(grid, confl):
    built = {fn for fn, _t, b, _m in PAGES if b}

    def plink(fn, text):
        return f'<a href="{fn}">{text}</a>' if fn in built else text

    V = viable_sets()
    IRM = irmaps()
    nworlds = collections.Counter()
    for g in grid:
        nworlds[g["f"]] += g["n"]
    frows = []
    for f in MAIN:
        lv = collections.Counter(IRM[f["key"]][c] for c in V[f["key"]])
        if f["key"] in ADDED:
            lv2 = collections.Counter(IRM[f["key"]][c] for c in ADDED[f["key"]])
            lvtxt = ", ".join(f"{l} {lv[l]}" for l in LEVELS if lv[l]) + \
                "; added: " + ", ".join(f"{l} {lv2[l]}" for l in LEVELS if lv2[l])
        else:
            lvtxt = ", ".join(f"{l} {lv[l]}" for l in LEVELS if lv[l]) or "–"
        frows.append(f"""<tr><td><b>{f['label']}</b>{'' if f['label'] == f['name'] else '<br><span class="muted small">' + html.escape(f['name']) + '</span>'}</td>
<td><div class="seq" data-seq="{html.escape(f['seq'])}">{html.escape(f['seq'])}</div>
<div class="muted small" style="margin-top:4px">{f['origin']}</div></td>
<td class="num">{len(f['seq'])}</td><td>{f['t1']}</td><td class="small">{lvtxt}</td><td class="small">{f['runs']}</td></tr>""")
    simon_done = sum(g["n"] for g in grid if g["f"] == "simon3")
    simon_seq = next(f["seq"] for f in FOUNDERS if f["key"] == "simon3")
    conf_n = collections.Counter()
    for c in confl:
        conf_n[c["f"]] += c["n"]
    conf_by = collections.defaultdict(list)
    for c in confl:
        if c["c"] not in conf_by[c["f"]]:
            conf_by[c["f"]].append(c["c"])

    body = f"""
<h2>Overview</h2>
<p class="lede">Every condition fixes each of Stringmol's four pointers (I, R, W, F) on one strand of a bound
pair or leaves it toggleable, and each founder replicator is run in every condition. This report lays out
what was run and what was measured.</p>

<section class="card">
<h3>Conditions: 81 pointer settings</h3>
<p class="note">A condition is named <code>I<i>i</i>R<i>r</i>W<i>w</i>F<i>f</i></code> (config key <code>POINTERS</code>),
one digit per pointer: <b>0</b> = fixed on the partner's strand, <b>1</b> = fixed on its own strand,
<b>2</b> = toggleable as in standard Stringmol. 3<sup>4</sup> = 81 conditions; <code>I2R2W2F2</code> is the
standard chemistry. A fixed pointer ignores <code>^</code> toggles; everything else in the chemistry is unchanged.</p>
<div class="cols">
<div>
<h4 style="margin:10px 0 4px">I–R levels</h4>
<p class="note" style="margin-top:0">Which strand's code runs the copy (I) and which strand is read (R), measured for each founder
in each condition from its reaction with a copy of itself (<code>irmap.py</code>: <code>smol-react --self --steptrace</code>,
RNG seeds 1–5, every executed <code>=</code>). Every founder executes <code>=</code> in all 81 conditions, so every condition has a
measured level, including those where the founder makes no viable copy; the I and R sides were the same at every <code>=</code> of all
5 seeds in every condition.</p>
<p class="note">The levels are measured on the <b>founder molecules</b>. Evolved populations can copy at a different level: P16's
survivors in <code>I2R2W2F2</code> copy same/act (measured from the executed-reaction log; page 7), while the founder measures other/act there.</p>
<table class="data"><thead><tr><th>level</th><th>at each <code>=</code></th></tr></thead><tbody>
{''.join(f'<tr><td><b>{l}</b></td><td>{html.escape(LEVEL_TEXT[l])}</td></tr>' for l in LEVELS)}
</tbody></table>
</div>
<div>
<h4 style="margin:10px 0 4px">T1 viability</h4>
<p class="note" style="margin-top:0">Before the arena runs, each founder's reaction with a copy of itself was screened in all 81
conditions (<code>smol-react --self</code>, seeds 1–20, no mutation). Viable = P(bind) &gt; 0 and an exact copy with net
gain in at least 15 of 20 seeds. Arena runs were batched by this list; every condition was run regardless.
The screen tests only the self-reaction (see Definitions, page 8). Conditions it called non-viable where the arena
worlds replicate were added to the founder's analysed set after checking: pi1 8 (18 Dec), P16 4 and S16 6 (20 Dec).
In two of them (P16 <code>I0R0W0F2</code>, S16 <code>I0R2W0F2</code>) the worlds are carried by a <code>^</code> point mutant of
the founder that passes the screen, not by a self-made helper.</p>
</div>
</div>
</section>

<section class="card">
<h3>Founders</h3>
<p class="note">Opcodes are <span class="seq"><span class="op">$ % ^ ? }} &gt; =</span></span>; letters complement by a shift of 13.</p>
<div class="tablewrap"><table class="data">
<thead><tr><th>founder</th><th>sequence</th><th class="num">length</th><th>T1-viable conditions</th><th>I–R level of the viable conditions</th><th>run in</th></tr></thead>
<tbody>{''.join(frows)}</tbody></table></div>
</section>

<section class="card">
<h3>Runs</h3>
<div class="tablewrap"><table class="data">
<thead><tr><th>set</th><th>founders</th><th>conditions</th><th>layouts</th><th>seeds</th><th class="num">worlds</th><th>status</th></tr></thead>
<tbody>
<tr><td><b>Batch 1</b><br><span class="small muted">14 Dec</span></td><td>orig</td><td>all 81</td><td>both</td>
<td>RND01–20: RANDSEED 18018 + 1001·(n−1)</td><td class="num">3,240</td><td>complete</td></tr>
<tr><td><b>Batch 2</b><br><span class="small muted">14–18 Dec</span></td><td>sr4, P16, S16, sr4pad, pi1</td><td>all 81</td><td>both</td>
<td>RND01–20, the same seeds as batch 1</td><td class="num">3,240 each</td><td>complete</td></tr>
<tr><td><b>Confirmatory</b><br><span class="small muted">16 Dec, pre-registered</span></td><td>orig, sr4, P16, S16</td>
<td class="small">{'; '.join(f"{FLABEL[f]}: {', '.join(conf_by[f])}" for f in ['orig', 'sr4', 'P16', 'S16'])}</td><td>both</td>
<td>fresh: B + 1001·k (B = 100003, 200003, 300003, 400003); orig 40 per layout, others 20</td>
<td class="num">{sum(conf_n.values()):,}</td><td>complete</td></tr>
</tbody></table></div>
<p class="note">Common to every run: 2,000,000 steps; a block of 121 copies of the founder at the start; plain start
(no start options); the GPU paper rules (COMPAT_PARTNER 1, COMPAT_DELETION 1, ENCOUNTER_TURN 1, DECAY 0.0005,
MUTATE 0.0002, PHASED 1); smol-gpu, build tag <code>tango-v1</code> for batches 1–2 and the EXECLOG build (adeec4b) for the
confirmatory runs, which also log every executed reaction. Runs are deterministic from RANDSEED.</p>
<p class="note"><span class="pending partial">partial</span> <b>simon3</b> (Simon's 3-letter-tag original,
<span class="seq" data-seq="{html.escape(simon_seq)}">{html.escape(simon_seq)}</span>; T1-viable nowhere by the 15/20 rule) was started in batch 2
(all 81 conditions, RND01–10) and stopped when aida's disk filled on 15 Dec: {simon_done:,} of 1,620 worlds finished; not rerun.
It is left out of the main tables; its survival is in a separate table on page 2.</p>
<p class="note"><b>Layouts</b> (same number of cells, 12,500): <b>{LAYOUT_LABEL['W1']}</b> and <b>{LAYOUT_LABEL['W3']}</b>.</p>
</section>

<section class="card">
<h3>Pages</h3>
<table class="data"><tbody>
<tr><td>1</td><td><a href="index.html">Overview</a></td><td>this page: design, founders, runs</td><td></td></tr>
<tr><td>2</td><td><a href="survival.html">Survival</a></td><td>survival at 2M by founder × I–R level; every founder × condition × layout (zoomable); confirmatory runs</td><td></td></tr>
<tr><td>3</td><td>{plink('deaths.html', 'Deaths')}</td><td>extinction timing per founder; the boom analysis per founder; the orig first-pass check on dead and surviving worlds</td><td></td></tr>
<tr><td>4</td><td>{plink('survivors.html', 'Survivors')}</td><td>parasitic share by family and by mechanism; same-species copying; reciprocal copying; regimes and copy networks per founder</td><td></td></tr>
<tr><td>5</td><td>{plink('sh2024.html', 'Stepney &amp; Hickinbotham (2024) measures')}</td><td>QNN, species counts, reaction classes, beside the published values (confirmatory founders)</td><td></td></tr>
<tr><td>6</td><td>{plink('tests.html', 'Pre-registered tests')}</td><td>the 18 confirmatory tests: intervals, decisions, post-hoc notes, sensitivity checks</td><td></td></tr>
<tr><td>7</td><td>{plink('observations.html', 'Observations')}</td><td>P16 strand use in the standard condition; orig strand traces and the first-pass survey; pi1's self-made helpers; the parasitism property card</td><td></td></tr>
<tr><td>8</td><td>{plink('definitions.html', 'Definitions')}</td><td>every measure and term in one place</td><td></td></tr>
<tr><td>9</td><td>{plink('open.html', 'Open checks &amp; downloads')}</td><td>what is still being checked; CSV for each page</td><td></td></tr>
</tbody></table>
</section>

"""
    page("index.html", "Overview", body)


def simon3_table(sg):
    by = collections.defaultdict(dict)
    for g in sg:
        by[g["c"]][g["l"]] = g
    rows, lv = [], collections.defaultdict(lambda: {"W1": [0, 0], "W3": [0, 0]})
    for c in CONDS:
        d = by[c]
        if not any(d[l]["n"] for l in ("W1", "W3")):
            continue
        for l in ("W1", "W3"):
            lv[d["W1"]["lv"]][l][0] += d[l]["a"]
            lv[d["W1"]["lv"]][l][1] += d[l]["n"]
        rows.append(f"<tr><td><code>{c}</code></td><td>{d['W1']['lv']}</td>" + "".join(
            f'<td class="num">{d[l]["a"]} / {d[l]["n"]}</td>' for l in ("W1", "W3")) + "</tr>")
    lvrows = "".join(f"<tr><td>{l}</td>" + "".join(f'<td class="num">{lv[l][x][0]} / {lv[l][x][1]}</td>' for x in ("W1", "W3"))
                     + "</tr>" for l in LEVELS if l in lv)
    head = f'<tr><th>{{}}</th><th>I–R level</th><th class="num">{LAYOUT_LABEL["W1"]}</th><th class="num">{LAYOUT_LABEL["W3"]}</th></tr>'
    return (f'<table class="data" style="max-width:560px"><thead><tr><th>I–R level</th><th class="num">{LAYOUT_LABEL["W1"]}</th>'
            f'<th class="num">{LAYOUT_LABEL["W3"]}</th></tr></thead><tbody>{lvrows}</tbody></table>'
            f'<details class="tableview"><summary>By condition ({len(rows)} conditions with finished worlds)</summary>'
            f'<table class="data" style="max-width:640px"><thead>{head.format("condition")}</thead><tbody>{"".join(rows)}</tbody></table></details>')


def survival(grid, confl):
    sgrid = [g for g in grid if g["f"] == "simon3"]
    grid = [g for g in grid if g["f"] != "simon3"]
    write_csv("survival_simon3_partial.csv",
              ["founder", "layout", "condition", "IR_level", "alive", "worlds_finished", "worlds_unfinished_or_not_run"],
              [["simon3", LAYOUT_LABEL[g["l"]], g["c"], g["lv"], g["a"], g["n"], g["inc"] + (10 - g["n"] - g["inc"])] for g in sgrid])
    write_csv("survival_by_condition.csv",
              ["founder", "layout", "condition", "IR_level", "T1_viable", "added_after_check", "mutant_carried", "alive", "worlds_finished",
               "worlds_unfinished", "median_extinction_step", "max_extinction_step"],
              [[FLABEL[g["f"]], LAYOUT_LABEL[g["l"]], g["c"], g["lv"], g["v"], g["add"], g["mut"], g["a"], g["n"], g["inc"],
                g["med"] if g["med"] is not None else "", g["max"] if g["max"] is not None else ""] for g in grid])
    write_csv("survival_confirmatory.csv",
              ["founder", "layout", "condition", "IR_level", "alive", "worlds", "median_extinction_step"],
              [[FLABEL[c["f"]], LAYOUT_LABEL[c["l"]], c["c"], c["lv"], c["a"], c["n"], c["med"] or ""] for c in confl])
    meta = {"founders": [{"k": f["key"], "label": f["label"]} for f in MAIN],
            "layouts": [{"k": k, "label": v} for k, v in LAYOUTS],
            "levels": LEVELS, "levelCode": LEVEL_CODE, "conds": CONDS}
    body = f"""
<h2>Survival</h2>
<p class="lede">A world survives if it holds at least one molecule at step 2,000,000. Batches 1–2: six founders in all 81
conditions, 20 seeds per layout. Then the confirmatory runs (fresh seeds), and simon3 ({pend('partial')}) on its own.</p>

<section class="card">
<h3>By founder and I–R level</h3>
<p class="note">Each condition takes the I–R level measured for that founder in that condition (Overview); every condition has
one. Default: the T1-viable conditions, with the conditions added after checking included (pi1 8, P16 4, S16 6; they can be left out).
“All 81” also counts the conditions where the founder cannot copy itself.</p>
<div class="scope" id="lv-scope"></div>
<div class="controls" id="lv-controls"></div>
<div class="chart" id="lv-chart"></div>
<div id="lv-legend"></div>
<div id="lv-table"></div>
</section>

<section class="card">
<h3>Every founder × condition × layout</h3>
{scope("Exploratory", "Batches 1–2 (20 seeds per layout)", "All 81 conditions", "All worlds: alive at 2M")}
<p class="note">One 9 × 9 panel per founder and layout: rows I and R, columns W and F. Cell colour = share of worlds alive at 2M;
the number is how many (of 20). A dot marks a T1-viable condition; a ring marks a condition added after checking
(pi1 8, P16 4, S16 6; the tooltip names the two carried by a screen-passing <code>^</code> point mutant). One layout at a time by default (or both). To zoom: Ctrl + scroll, or click the grid and then scroll; drag to pan, or pick a panel.</p>
<div class="controls" id="grid-controls"></div>
<div class="zoomwrap" id="grid-wrap"></div>
<div id="grid-legend"></div>
<div id="grid-table"></div>
</section>

<section class="card">
<h3>Confirmatory runs</h3>
{scope("Pre-registered runs", "Confirmatory (fresh seeds)", "12 conditions", "All 560 worlds: alive at 2M")}
<p class="note">Fresh seeds (Overview, Runs), 40 worlds per condition per layout for orig and 20 for the others. Conditions by role:
<code>I2R0W2F2</code> fixes R on the partner, <code>I2R1W2F2</code> fixes R on the own strand, <code>I0R1W2F2</code> fixes I on the
partner and R on the own strand, <code>I2R2W2F2</code> is standard.</p>
<div class="controls" id="cf-controls"></div>
<div class="chart" id="cf-chart"></div>
<div id="cf-table"></div>
</section>

<section class="card">
<h3>simon3 {pend('partial')}</h3>
{scope("Exploratory", "Batch 2, RND01–10, partial", "Conditions with a finished world", "Finished worlds: alive at 2M")}
<p class="note">RND01–10 only, stopped when the disk filled on 15 Dec and not rerun: finished worlds (alive or extinct) by
I–R level, alive / finished. Conditions with no finished world are left out.</p>
{simon3_table(sgrid)}
</section>

<section class="card">
<h3>Downloads</h3>
<p class="dl"><a href="downloads/survival_by_condition.csv">survival_by_condition.csv</a>
<a href="downloads/survival_confirmatory.csv">survival_confirmatory.csv</a>
<a href="downloads/survival_simon3_partial.csv">survival_simon3_partial.csv</a>
<a href="downloads/world_fates.csv">world_fates.csv</a> <span class="muted">(every world: fate and step)</span></p>
</section>
"""
    with open(os.path.join(HERE, "assets", "survival.js")) as f:
        script = f.read()
    page("survival.html", "Survival", body, {"grid": grid, "conf": confl, "meta": meta}, script)


def world_fates_csv():
    F = fates()
    write_csv("world_fates.csv", ["set", "founder", "condition", "layout", "seed", "status", "step", "molecules"],
              [[x["source"], FLABEL.get(x["founder"], x["founder"]), x["cond"], LAYOUT_LABEL[x["layout"]], x["seed"],
                x["status"], x["step"], x["molecules"]] for x in F])


def main():
    import importlib
    import sys
    grid, confl = survival_data()
    overview(grid, confl)
    survival(grid, confl)
    world_fates_csv()
    sys.path.insert(0, os.path.join(HERE, "pages"))
    for fn, _t, built, mod in PAGES:
        if mod and built:
            importlib.import_module(mod).build(sys.modules[__name__])
    print("built", ", ".join(p for p, _, b, _m in PAGES if b))


if __name__ == "__main__":
    sys_mod = __import__("sys")
    sys_mod.modules.setdefault("build", sys_mod.modules[__name__])
    main()
