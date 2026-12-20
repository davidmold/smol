"""Page 7: Observations (P16 strand use, orig strand traces and rmix survey, pi1's self-made helpers,
the parasitism property card). Sources are named on the page; numbers are read from the repo files
where they exist as tables, otherwise quoted from the source notes (cited)."""
import collections
import csv
import html
import os
import re
import shutil

import markdown

PI1_ADDED = ["I0R0W1F2", "I0R0W2F2", "I0R1W0F0", "I0R1W1F2", "I0R1W2F0", "I0R1W2F2", "I0R2W1F2", "I0R2W2F2"]

# docs/tango_confirmatory.md, post-hoc note: strand use of the I2R2W2F2 survivors' placed exact copies
# in the three C3 windows (exec.tsv), shares weighted by copies.
STRAND = [
    {"f": "P16", "worlds": 40, "copies": 2917399, "R": [0.999, 0.001, 0.000], "I": [0.999, 0.001, 0.000, 0.000],
     "main": "same/act 0.999", "founder": "other/act"},
    {"f": "orig", "worlds": 35, "copies": 2530742, "R": [0.054, 0.072, 0.846], "I": [0.855, 0.000, 0.117, 0.029],
     "main": "I a + R mixed 0.729; I and R mixed 0.116; other/act 0.072", "founder": "other/act"},
    {"f": "S16 (reference)", "worlds": 40, "copies": 2610980, "R": [0.999, 0.000, 0.001], "I": [0.999, 0.000, 0.001, 0.000],
     "main": "same/act 0.999", "founder": "same/act"},
]

# rmix/README.md, traced executors (window ending at 2M)
TRACED = [
    ("WORLD1 RND17", "?=?>K$O^BC=?F>$UQ%}HD", "8092/51069", "m", "once, at <code>^B</code> (step 66): act:21 → pas:0; never back", "passive 0–20 (all 21)"),
    ("WORLD3 RND19", "==?>$VBO^BR$=?>$BO%}OB", "4617/50296", "m", "once, at <code>^B</code> (step 67): act:22 → pas:0; never back", "passive 0–21 (all 22)"),
    ("WORLD3 RND32", "$=?>$=^BB$=?>$ZUO%}OXNH", "4623/37471", "m", "once, at <code>^B</code> (step 71): act:23 → pas:0; never back", "passive 0–22 (all 23)"),
    ("WORLD1 RND23", "$UL^W$B%>C$=?>ABLO$HYO$UL^W$B%>C$=?>ABLO", "301/15757", "a", "none", "active 0–39 (with <code>$HYO</code>)"),
    ("WORLD1 RND29", "?$^CBAT^$AB>CM$=C?D>D^D%O", "7343/53354", "a", "none", "active 0–24"),
]


def seqspan(s):
    return f'<span class="seq" data-seq="{html.escape(s)}">{html.escape(s)}</span>'


def survey_rows(B):
    rows = []
    with open(os.path.join(B.TANGO, "rmix", "summary_out.txt")) as f:
        for l in f:
            if not l.startswith("| WORLD"):
                continue
            c = [x.strip() for x in l.strip().strip("|").split("|")]
            p, a = c[7].split(" / ")
            rows.append({"w": c[0], "ex": int(c[1]), "cover": float(c[2]), "imix": float(c[3]), "pas": float(c[4]),
                         "act": float(c[5]), "cut": float(c[6]), "eqp": int(p), "eqa": int(a), "call": c[8]})
    assert len(rows) == 35
    return rows


def pi1_conditions(B):
    alive = collections.defaultdict(lambda: [0, 0])
    with open(os.path.join(B.HERE, "data", "world_fates.tsv")) as f:
        for x in csv.DictReader(f, delimiter="\t"):
            if x["source"] == "t2b2" and x["founder"] == "pi1" and x["cond"] in PI1_ADDED and x["status"] in ("alive", "extinct"):
                alive[(x["cond"], x["layout"])][1] += 1
                alive[(x["cond"], x["layout"])][0] += x["status"] == "alive"
    lv = {}
    with open(os.path.join(B.TANGO, "irmap", "irmap_pi1.tsv")) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            lv[r["condition"]] = r["level"]
    out = [{"c": c, "lv": lv[c], "w1": alive[(c, "W1")], "w3": alive[(c, "W3")],
            "helper": "dimer" if c.endswith("F2") else "53-symbol truncation"} for c in PI1_ADDED]
    tot = sum(o["w1"][0] + o["w3"][0] for o in out)
    assert tot == 308, tot  # TANGO_PLAN: 308/320 alive at 2M
    return out


def md_lists(md):
    """python-markdown needs a blank line before a list and 4-space nesting; the card uses neither."""
    out, prev, saw_blank = [], "", False
    for line in md.split("\n"):
        n = len(line) - len(line.lstrip(" "))
        if n:
            line = " " * (2 * n) + line.lstrip(" ")
        is_item = line.lstrip(" ").startswith("- ")
        prev_listy = prev.lstrip(" ").startswith("- ") or prev.startswith(" ")
        prev_item = prev.lstrip(" ").startswith("- ")
        if is_item and n == 0 and prev.strip() and (not prev_listy or (prev.startswith(" ") and not prev_item and saw_blank)):
            out.append("")
        if is_item and n == 0:
            saw_blank = False
        elif not line.strip():
            saw_blank = True
        out.append(line)
        prev = line
    return "\n".join(out)


def card_html(B):
    src = os.path.join(B.TANGO, "cards", "parasitism")
    dst = os.path.join(B.HERE, "img", "p7")
    os.makedirs(dst, exist_ok=True)
    for fn in ("fig_machinery.png", "fig_catalytic.png", "fig_dynamics.png", "fig_machinery.svg", "fig_catalytic.svg",
               "fig_machinery.tex", "fig_catalytic.tex", "trace_machinery.txt", "trace_catalytic.txt",
               "dynamics_late.tsv", "dynamics_series.tsv"):
        shutil.copyfile(os.path.join(src, fn), os.path.join(dst, fn))
    with open(os.path.join(B.TANGO, "cards", "parasitism.md")) as f:
        md = f.read()
    md = md.split("\n", 1)[1]  # drop the card's own title; the page gives one
    # the website omits the card's descriptive summary of the 12 runs (plots, tables, mechanisms, caveats kept)
    a = md.index("#### Summary of the 12 runs")
    md = md[:a] + md[md.index("### 3.2 Cross-check against the confirmatory extract"):]
    md = md.replace("The large intermediates (`invitro.tsv.gz`, the per-run extracts) are on aida in\n"
                    "`~/gpuruns/tango/cards/parasitism/`.",
                    "The large intermediates (`invitro.tsv.gz`, the per-run extracts) are kept on the run host, not in the repo.")
    assert "~/" not in md
    md = md_lists(md)
    md = md.replace("![dynamics](parasitism/", "![Share of exact copies by label per 100k-step window, one WORLD1 125×100 run per founder × condition (card section 3).](parasitism/")
    md = md.replace("](parasitism/", "](img/p7/")
    md = md.replace("`parasitism/dynamics_late.tsv`", "[dynamics_late.tsv](img/p7/dynamics_late.tsv)")
    md = md.replace("`parasitism/dynamics_series.tsv`", "[dynamics_series.tsv](img/p7/dynamics_series.tsv)")
    h = markdown.markdown(md, extensions=["tables"])
    # demote headings to sit under the page's h3
    for n in (4, 3, 2, 1):
        h = re.sub(rf"<(/?)h{n}>", rf"<\1h{n + 2}>", h)
    h = h.replace("<table>", '<div class="tablewrap"><table class="data">').replace("</table>", "</table></div>")
    h = re.sub(r'<p><img alt="([^"]*)" src="([^"]+)" ?/?></p>',
               r'<figure class="fig"><img alt="\1" src="\2" loading="lazy"><figcaption>\1</figcaption></figure>', h)
    return h


def load_p16switch(B):
    """rmix/p16switch: pooled same/act and other/act shares per window, per-world switch step, ^B replacements."""
    d = os.path.join(B.TANGO, "rmix", "p16switch")
    rows = list(csv.DictReader(open(os.path.join(d, "p16switch.tsv")), delimiter="\t"))
    byw = collections.defaultdict(list)
    for r in rows:
        byw[r["world"]].append(r)
    agg = collections.defaultdict(lambda: [0.0, 0.0, 0.0, 0, 0])
    for r in rows:
        n = int(r["exact_copies"]); t = int(r["window_end"]); g = agg[t]
        if n:
            g[0] += n * float(r["aa"]); g[1] += n * float(r["ap"]); g[2] += n * float(r["other"]) + n * (float(r["pp"]) + float(r["pa"])); g[3] += n; g[4] += 1
    pooled = [{"t": t, "aa": g[0] / g[3], "ap": g[1] / g[3], "rest": g[2] / g[3], "n": g[3], "worlds": g[4]} for t, g in sorted(agg.items())]
    top = {l.split("\t")[0]: l.rstrip("\n").split("\t")[2] for l in open(os.path.join(d, "top100k_seqs.tsv")) if l.strip()}
    sw = []
    for w, rs in sorted(byw.items()):
        rs.sort(key=lambda r: int(r["window_end"]))
        v = [(int(r["window_end"]), float(r["aa"]) if r["aa"] else None) for r in rs]
        st = next(t for i, (t, a) in enumerate(v) if a is not None and all(x is None or x >= 0.5 for _, x in v[i:]))
        m = re.search(r"\$BLUBO(.{0,3})>C\$=", top[w])
        sw.append({"w": w.replace("I2R2W2F2_", "").replace("_", " "), "t": st, "site": m.group(1) if m else "?",
                   "len": len(top[w])})
    assert len(sw) == 40 and all("^B" not in top[k] for k in top)
    return {"pooled": pooled, "switch": sw}


def build(B):
    S = survey_rows(B)
    P = pi1_conditions(B)
    card = card_html(B)
    FATE = {"pas": "partner-copiers", "act": "self-copiers", "cut": "cut releases"}

    B.write_csv("observations_strand_use.csv",
                ["founder", "survivors", "exact_copies", "R_a", "R_p", "R_m", "I_a", "I_p", "I_m", "I_none", "main_levels",
                 "founder_in_vitro_level"],
                [[r["f"], r["worlds"], r["copies"], *r["R"], *r["I"], r["main"], r["founder"]] for r in STRAND])
    B.write_csv("observations_orig_survey.csv",
                ["world", "executors", "cover", "I_mixed_or_none", "partner_copiers", "self_copiers", "cut_releases",
                 "arena_diff_partner_eq_passive", "arena_diff_partner_eq_active", "call"],
                [[r["w"], r["ex"], r["cover"], r["imix"], r["pas"], r["act"], r["cut"], r["eqp"], r["eqa"], r["call"]] for r in S])
    B.write_csv("observations_pi1_added.csv",
                ["condition", "IR_level_founder", "helper", "alive_WORLD1_125x100", "worlds_WORLD1", "alive_WORLD3_250x50",
                 "worlds_WORLD3"],
                [[p["c"], p["lv"], p["helper"], p["w1"][0], p["w1"][1], p["w3"][0], p["w3"][1]] for p in P])
    with open(os.path.join(B.TANGO, "cards", "parasitism", "dynamics_late.tsv")) as f:
        rows = list(csv.reader(f, delimiter="\t"))
    B.write_csv("observations_card_late.csv", rows[0], rows[1:])

    calls = collections.Counter(r["call"] for r in S)
    capped = [r for r in S if r["cover"] < 0.5]
    assert all(r["ex"] == 40 for r in capped)
    cs = [r["w"] for r in capped if r["call"] == "self-copying"]
    capped_self = (f"; {len(cs)} of the {calls['self-copying']} self-copying worlds ({', '.join(cs)}) are among them" if cs else "")
    traced = "".join(
        f"<tr><td>{w}</td><td>{seqspan(s)} <span class='muted small'>({len(s)})</span></td><td class='num'>{n}</td>"
        f"<td>{rc}</td><td class='small'>{sw}</td><td class='small'>{rd}</td></tr>" for w, s, n, rc, sw, rd in TRACED)
    pi1rows = "".join(
        f"<tr><td><code>{p['c']}</code></td><td>{p['lv']}</td><td>{p['helper']}</td>"
        f"<td class='num'>{p['w1'][0]} / {p['w1'][1]}</td><td class='num'>{p['w3'][0]} / {p['w3'][1]}</td></tr>" for p in P)
    L1, L3 = B.LAYOUT_LABEL["W1"], B.LAYOUT_LABEL["W3"]

    PS = load_p16switch(B)
    swv = sorted(x["t"] for x in PS["switch"])
    sw_min, sw_max = swv[0], swv[-1]
    sw_med = int((swv[19] + swv[20]) / 2)
    sc = collections.Counter(x["site"] for x in PS["switch"])
    SN = {"^C": "<code>^C</code> (toggles W instead)", "B": "<code>^</code> deleted", "HB": "<code>^</code> → <code>H</code>",
          "IB": "<code>^</code> → <code>I</code>", "GB": "<code>^</code> → <code>G</code>", "^A": "<code>^A</code> (toggles I instead)"}
    site_txt = "; ".join(f"{SN.get(k, html.escape(k))} in {v}" for k, v in sc.most_common())
    body = f"""
<style>
:root {{ --s4: #f2a600; }}
@media (prefers-color-scheme: dark) {{ :root:where(:not([data-theme="light"])) {{ --s4: #d28e05; }} }}
:root[data-theme="dark"] {{ --s4: #d28e05; }}
figure.fig {{ margin: 14px 0; background: #ffffff; border: 1px solid var(--ring); border-radius: 8px; padding: 10px; }}
figure.fig img {{ max-width: 100%; height: auto; display: block; margin: 0 auto; }}
figure.fig figcaption {{ color: #444; font-size: 12.5px; margin-top: 6px; }}
.card-md h5 {{ font-size: 15px; margin: 18px 0 6px; }}
.card-md h6 {{ font-size: 14px; margin: 14px 0 4px; }}
.card-md p, .card-md li {{ max-width: 900px; }}
.toc a {{ margin-right: 14px; }}
</style>
<h2>Observations</h2>
<p class="lede">Measurements made beside the main analyses, each with its source. All are exploratory (made after the runs,
not pre-registered) unless stated.</p>
<p class="small toc"><a href="#p16">P16 strand use</a><a href="#orig">orig strand traces and survey</a>
<a href="#pi1">pi1's self-made helpers</a><a href="card.html">Parasitism property card (own page)</a></p>

<section class="card" id="p16">
<h3>P16 strand use in the standard condition (I2R2W2F2)</h3>
{B.scope("Exploratory", "Confirmatory runs (t2c)", "I2R2W2F2", "Survivors only", "C3 windows: 10k ending 1.5M, 1.75M, 2M")}
<p class="note">Three different measurements appear on this page and should not be confused: (a) the <b>founder's I–R level in
vitro</b> (<code>irmap.py</code>: the founder reacting with a copy of itself); (b) <b>strand use in arena reactions</b>, from
<code>exec.tsv</code> (which strand I and R were on in each logged reaction); (c) <b>same-species copying</b> (the executor's
species is the copied species), which does not say which strand supplied the template.</p>
<p class="note">Founder in vitro (<code>irmap_P16</code>): I2R2W2F2 is <b>other/act</b> (I on the active, R on the passive at every
<code>=</code>, 5 seeds). In the arena, the confirmatory survivors' placed exact copies of abundant species, in the three C3 windows
(10k steps ending at 1.5M, 1.75M and 2M), from <code>exec.tsv</code>: R and I strand codes. Source: post-hoc note in
<code>docs/tango_confirmatory.md</code> (written after the confirmatory results; changes no test).</p>
<div class="cols">
<div><h4 style="margin:8px 0 2px">R's strand</h4><div class="chart" id="r-chart"></div></div>
<div><h4 style="margin:8px 0 2px">I's strand</h4><div class="chart" id="i-chart"></div></div>
</div>
<div id="strand-legend"></div>
<div id="strand-table"></div>
<p class="note">Codes: a = the active's strand, p = the passive's, m = visited both strands during the reaction (exec.tsv records
every strand R visited, not where the product was read), – = no copy instruction ran. Bars are drawn at the values in the source
table, not rescaled: orig's R shares (a, p, m) sum to 0.972, and the grey segment is the remaining 0.028, which the source table
does not allocate to a, p or m (orig's I row gives 0.029 with no copy instruction). Per world: all 40 P16 survivors ≥ 0.989
same/act; the largest departures are same/pas 0.011 (WORLD3 RND06) and no copy instruction 0.010 (WORLD3 RND15).</p>
<h4 style="margin:18px 0 4px" id="p16-switch">When the change happens (measured 18 Dec)</h4>
{B.scope("Exploratory", "Confirmatory runs (t2c) + in-vitro traces", "P16, I2R2W2F2", "All 40 worlds (all alive at 2M)", "10k windows to 2M")}
<p class="note">Exact copies of abundant species in 10k-step windows (ending every 10k to 200k, then every 50k to 2M), coded by I and R
from exec.tsv; shares pooled over the 40 worlds, weighted by copies. A world's <b>switch step</b> is the end of the first window from
which every later window has same/act ≥ 0.5. Every world switches between {sw_min:,} and {sw_max:,} steps (median {sw_med:,});
same/act is ≥ 0.997 of copies from 120k to 2M.</p>
<div class="chart" id="p16sw-chart"></div>
<div id="p16sw-legend"></div>
<div id="p16sw-table"></div>
<p class="note"><b>How.</b> The founder carries <code>$BLUBO^B&gt;C$=</code>: its <code>^B</code> moves R to the partner before the copy
loop. In every world, the most abundant species at 100k has lost it at that site: {site_txt}. None carries <code>^B</code> anywhere.
In vitro (each reacting with itself, POINTERS 2222, seeds 1–3), the founder's copy instructions all read with R on the partner, and
38 of the 40 species' all with R on their own strand; the other two (WORLD1 RND16, WORLD3 RND12, truncated at the front) make no copy
with themselves in vitro, though their worlds copy same/act in the arena. Whether <code>^B</code> is lost in one step was not traced.
Files: <code>experiments/tango/rmix/p16switch/</code>.</p>
</section>

<section class="card" id="orig">
<h3>orig in I2R2W2F2: strand traces and the executor survey</h3>
{B.scope("Exploratory", "Confirmatory runs (t2c) + in-vitro traces", "orig, I2R2W2F2", "Survivors only", "10k window ending at 2M")}
<p class="note">Confirmatory runs, read-only. In exec.tsv most of orig's standard survivors' copies have R coded mixed (0.846, table
above). The rmix probe traced dominant executors in vitro (local <code>smol-react --steptrace</code>, POINTERS 2222, mutation off,
seeds 1–3, identical traces on every seed). Source: <code>experiments/tango/rmix/README.md</code>.</p>
<h4 style="margin:12px 0 4px">Five traced executors (window ending at 2M)</h4>
<div class="tablewrap"><table class="data">
<thead><tr><th>world</th><th>executor (length)</th><th class="num">exact copies, window / world</th><th>R code</th><th>R strand changes (trace)</th><th>product read from</th></tr></thead>
<tbody>{traced}</tbody></table></div>
<p class="note">Founder for comparison: {seqspan("WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$BLUBO^B>C$=?>$$BLUBO%}OYHOB")}
(<code>^B</code> at 42, <code>>C</code> at 44).</p>
<p class="note"><b>Trace of the three R-mixed executors</b> (all three the same): W starts at the active's position 0 and no
instruction moves it. Loop 1 runs with R on the active: each <code>=</code> writes the active's own symbol back onto the same
position (21/22/23 writes, content unchanged), leaving R and W at the active's end. <code>?</code> exits the loop,
<code>^B</code> moves R to the passive's position 0, and loop 2 appends the passive's symbols to the active's tail.
<code>$</code> sets F to the old end and <code>%</code> cuts there: every product symbol was read from the passive. All three lost
the founder's <code>>C</code> after <code>^B</code> and have two copy loops (<code>=?></code> before and after <code>^B</code>).
WORLD1 RND29 and RND23 have no <code>^B</code>; W is sent to the passive's end and the active is copied onto it.
Arena check (<code>who.py</code>): the three R-mixed executors' copies with a different-species partner equal the passive 3547 /
1970 / 1792 times and the active 0 / 0 / 0.</p>

<h4 style="margin:16px 0 4px">All 35 survivors</h4>
{B.scope("Exploratory", "Confirmatory runs (t2c)", "orig, I2R2W2F2", "Survivors only (35)", "10k window ending at 2M")}
<p class="note">In each world, the executors that together made ≥ 50% of the exact copies in the window ending at 2M (at most 40),
each traced with itself (and with its most frequent partner when that is another species). Class from the exact copy:
<b>partner-copier</b> (every product symbol read from the passive), <b>self-copier</b> (from the active), <b>cut release</b>
(part or all of the product never written: a reactant piece cut loose). Bars: share of the listed executors' exact copies.
Deviation: copies with I mixed or no copy instruction are attributed to the active. World call: partner-copying if partner share
≥ 0.8 of partner + self, self-copying if ≤ 0.2. Calls: partner-copying {calls['partner-copying']}, self-copying
{calls['self-copying']}, no copiers {calls['no copiers']}.</p>
<p class="note"><b>Coverage below 50%:</b> {len(capped)} of the 35 worlds reach the 40-executor cap before the listed executors cover
50% of the window's exact copies: {', '.join(f"{r['w']} ({r['cover']:.3f})" for r in capped)}. Their calls rest on
the listed executors only{capped_self}.</p>
<div class="chart" id="survey-chart"></div>
<div id="survey-legend"></div>
<div id="survey-table"></div>
<div class="tablewrap" style="max-width:560px;margin-top:10px"><table class="data">
<thead><tr><th>in-vitro class</th><th class="num">arena: = passive</th><th class="num">arena: = active</th></tr></thead>
<tbody><tr><td>partner-copiers (298 executors)</td><td class="num">291,924</td><td class="num">235</td></tr>
<tr><td>self-copiers (36)</td><td class="num">0</td><td class="num">8,509</td></tr>
<tr><td>cut (96)</td><td class="num">0</td><td class="num">2,387</td></tr></tbody></table></div>
<p class="note">Arena check: copies with a different-species partner that equal the passive or the active, by the executor's in-vitro
class. <b>Unreconciled:</b> in the window ending at 2M, WORLD1 RND23's listed executors have R on the active (2,430 copies) or no
copy instruction (3,488), none on the passive, while the post-hoc note's per-world line (three C3 windows pooled) gives this world
0.88 with R on the passive. The same first-pass check on all 80 orig I2R2W2F2 worlds, survivors and extinct, is on
<a href="deaths.html">page 3 (Deaths)</a>.</p>
</section>

<section class="card" id="pi1">
<h3>pi1: self-made helpers in the 8 added I0 conditions</h3>
{B.scope("Exploratory", "Batch 2 (pi1 runs) + in-vitro probe", "8 I0 conditions added 18 Dec", "All worlds; two traced per condition", "0–2M")}
<p class="note">T1 called these 8 conditions non-viable (pi1's reaction with itself releases no exact copy); in the arena 308 of 320
worlds are alive at 2M. Probe of 18 Dec: <code>t2b2/pi1_nv/</code> and TANGO_PLAN (“pi1: the 8 T1-non-viable I0 conditions”).
Level = pi1's in-vitro level (<code>irmap_pi1</code>).</p>
<div class="tablewrap" style="max-width:820px"><table class="data">
<thead><tr><th>condition</th><th>I–R level</th><th>helper</th><th class="num">alive, {L1}</th><th class="num">alive, {L3}</th></tr></thead>
<tbody>{pi1rows}</tbody></table></div>
<div class="cols" style="margin-top:12px">
<div>
<h4 style="margin:6px 0 4px">F2 conditions: pi1 + dimer</h4>
<p class="note" style="margin-top:0"><b>Self-reaction</b> (trace for I0R0W1F2): I runs on the partner. The label-less <code>$</code>
sets F to I's position, so F moves to the partner strand. The copy loop reads the partner and writes onto the active's tail
(W 61..121); the final <code>%</code> cuts the partner at its own end (F = 61), so nothing is released. The active is left as a
122-symbol <b>dimer</b>: two pi1s joined end to end.</p>
<p class="note"><b>pi1 + dimer</b> (pi1 is string1): the dimer's code copies (I on the partner); one full pi1 is released, pi1
becomes the dimer and the old dimer is left as pi1. pi1 units: 3 → 4 per reaction.</p>
<p class="note">Arena, I0R0W1F2 {L1} RND01 (copies.tsv, placed, active × passive → product):</p>
<table class="data small"><thead><tr><th>window</th><th>reaction</th><th class="num">count</th></tr></thead><tbody>
<tr><td>(0, 1000]</td><td>pi1 (61) × dimer (122) → pi1</td><td class="num">28 of 35 placed</td></tr>
<tr><td>(1000, 10000]</td><td>pi1 (61) × dimer (122) → pi1</td><td class="num">685 of 900</td></tr>
<tr><td>(90000, 100000]</td><td>pi1 (61) × dimer (122) → pi1</td><td class="num">20,992 of 40,907</td></tr>
</tbody></table>
</div>
<div>
<h4 style="margin:6px 0 4px">F0 conditions: pi1 + its truncation</h4>
<p class="note" style="margin-top:0"><b>Self-reaction</b> (I0R1W0F0, I0R1W2F0): R is locked to the active and <code>>B</code>
cannot move it to F on the partner, so R stays at position 8, past the 8-letter site. The copy written on the partner's tail is
pi1 without <code>RAKEDQWG</code>; <code>%</code> cuts it off as a 53-symbol truncation:</p>
<p>{seqspan("ENXRQDJT$Z>B$BLU>C$=?BLU>?BLU>?BLU>?BLU>$$BLU===%}OYH")}</p>
<p class="note"><b>pi1 + truncation</b> copy each other: pi1 × truncation gives pi1 (205 steps), truncation × pi1 gives the
truncation (190 steps); in both the passive's code copies the active (other/pas). The truncation does not copy itself (runs to
the 1001-step cap).</p>
<p class="note">Arena, I0R1W0F0 {L1} RND01:</p>
<table class="data small"><thead><tr><th>window</th><th>reaction</th><th class="num">count</th></tr></thead><tbody>
<tr><td>(1000, 10000]</td><td>pi1 × pi1 → truncation</td><td class="num">358</td></tr>
<tr><td>(1000, 10000]</td><td>truncation × pi1 → truncation</td><td class="num">312</td></tr>
<tr><td>(1000, 10000]</td><td>pi1 × truncation → pi1</td><td class="num">244</td></tr>
</tbody></table>
</div>
</div>
<p class="note">Arena over two worlds per condition: exact copies (product = a reactant) are 65–85% of placed products by 10k steps
in every F2 world and 26–61% in the F0 worlds; 33–98% at 2M. Late in the run the dominant reactions are exact self-pairs of
evolved pi1 relatives (lengths 47–66) or monomer × dimer pairs. T1's rule (a released exact copy from the self-reaction) does not
detect this route; P16 (80 worlds) and S16 (33) also have survivors outside their T1-viable sets, not checked this way.</p>
</section>

<section class="card" id="card">
<h3>Parasitism property card (pilot)</h3>
{B.scope("Exploratory", "Confirmatory runs (t2c)", "12 selected runs, one per founder × condition", "Survivors only", "0–2M, 100k windows")}
<p class="note">Machinery parasitism vs catalytic self-copying: the 2021 definitions, an executor-aware version, two traced
reactions and the dynamics in 12 runs. It has its own page: <a href="card.html"><b>open the parasitism property card →</b></a></p>
</section>

<section class="card">
<h3>Downloads</h3>
<p class="dl"><a href="downloads/observations_strand_use.csv">observations_strand_use.csv</a>
<a href="downloads/observations_orig_survey.csv">observations_orig_survey.csv</a>
<a href="downloads/observations_pi1_added.csv">observations_pi1_added.csv</a>
<a href="downloads/observations_card_late.csv">observations_card_late.csv</a>
<a href="img/p7/dynamics_series.tsv">card dynamics_series.tsv</a></p>
</section>
"""
    data = {"strand": STRAND, "survey": S, "fate": FATE, "p16switch": PS}
    with open(os.path.join(B.HERE, "assets", "p7.js")) as f:
        script = f.read()
    B.page("observations.html", "Observations", body, data, script)
    style = body[body.index("<style>"):body.index("</style>") + 8]
    cbody = style + f"""
<p class="small"><a href="observations.html">← 7 Observations</a></p>
<h2>Parasitism property card (pilot)</h2>
{B.scope("Exploratory", "Confirmatory runs (t2c)", "12 selected runs, one per founder × condition", "Survivors only", "0–2M, 100k windows")}
<p class="lede">Machinery parasitism vs catalytic self-copying. Pilot card (17 Dec), reproduced from
<code>experiments/tango/cards/parasitism.md</code> without its summary subsection. The executor-aware definitions and the dynamics
labelling are our own construction (exploratory); one run per cell.</p>
<section class="card"><div class="card-md">{card}</div></section>
<section class="card"><h3>Downloads</h3><p class="dl"><a href="downloads/observations_card_late.csv">observations_card_late.csv</a>
<a href="img/p7/dynamics_series.tsv">dynamics_series.tsv</a></p></section>
"""
    B.page("card.html", "Parasitism property card", cbody)
