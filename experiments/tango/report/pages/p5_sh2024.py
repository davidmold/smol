"""Page 5: Stepney & Hickinbotham (2024) generic OE measures on the 560 confirmatory worlds.

Sources (read-only, all in the repo):
  oe_generic/out/out_t2c/worlds.tsv   per-world popdy measures (popdy_oe.py)
  oe_generic/out/out_pub/worlds.tsv   the same for the 8 published runs (2021 archive); runs 1-4 and 7-8
                                      used (PUB_RUNS; 5-6 have a different founder layout)
  oe_generic/out/classes.tsv          per-checkpoint reaction-class counts (classes.py)
  experiments/published/scan_pub.tsv  published runs' classes (oe_scan.py), 100k points used
  oe_generic/shadow/sh_*_{20k,1k}.tsv QNN neutral shadow (exploratory, our own construction)
Aggregation follows oe_generic/summarise.py and shadow/summarise_shadow.py exactly (class shares
pooled over a world's checkpoints; shadow = median of a world's 10 replicates; medians over worlds),
and build() checks the numbers against those scripts' tables before writing the page.
"""
import collections
import csv
import os
import statistics

FOUND = ["orig", "sr4", "P16", "S16"]
# published runs compared (as oe_generic/summarise.py): 5-6 (box-rand) have a different founder layout
PUB_RUNS = ("run1", "run2", "run3", "run4", "run7", "run8")
PUB_LABEL = "published runs 1–4, 7–8"
CONDS = ["I2R2W2F2", "I2R1W2F2", "I2R0W2F2", "I0R1W2F2"]
COND_ROLE = {"I2R2W2F2": "standard", "I2R1W2F2": "R on own strand", "I2R0W2F2": "R on partner",
             "I0R1W2F2": "I on partner, R own"}
POP = ["qnn_total", "qnn_h1", "qnn_h2", "pop_min2", "pop_max2", "sp_min2", "sp_max2", "unique", "new_mean",
       "top1_peak", "ll_n", "ll_life_med", "ll_rho"]


def _f(x):
    return None if x in ("", None) else float(x)


def _q(v):
    """median [q1, q3] as summarise.py (statistics.quantiles, n=4; IQR only for n >= 4)."""
    v = sorted(x for x in v if x is not None)
    if not v:
        return None
    m = statistics.median(v)
    if len(v) < 4:
        return [m, None, None]
    qs = statistics.quantiles(v, n=4)
    return [m, qs[0], qs[2]]


def _g3(x):
    return f"{x:.3g}"


def load(B):
    oe = os.path.join(B.TANGO, "oe_generic")
    W = list(csv.DictReader(open(os.path.join(oe, "out", "out_t2c", "worlds.tsv")), delimiter="\t"))
    PW = list(csv.DictReader(open(os.path.join(oe, "out", "out_pub", "worlds.tsv")), delimiter="\t"))
    assert len(W) == 560 and len(PW) == 8
    PW = [r for r in PW if r["world"] in PUB_RUNS]
    assert len(PW) == 6
    CW = collections.defaultdict(collections.Counter)
    for r in csv.DictReader(open(os.path.join(oe, "out", "classes.tsv")), delimiter="\t"):
        for k in ("nobs", "repl", "parasitic", "mutual", "hypercycle", "conversion", "togg_obs", "togg_obs_n"):
            CW[r["world"] + "|" + r["founder"]][k] += int(r[k])
    PC = collections.defaultdict(collections.Counter)
    for r in csv.DictReader(open(os.path.join(os.path.dirname(B.TANGO), "published", "scan_pub.tsv")), delimiter="\t"):
        if int(r["step"]) % 100000 == 0:
            for k in ("nobs", "repl", "parasitic", "mutual", "hypercycle"):
                PC[r["source"]][k] += int(r[k])

    def shadow(path):
        S = collections.defaultdict(list)
        for r in csv.DictReader(open(path), delimiter="\t"):
            S[r["founder"] + "|" + r["world"]].append(float(r["sh_total"]))
        return {k: statistics.median(v) for k, v in S.items()}
    sh20 = shadow(os.path.join(oe, "shadow", "sh_t2c_20k.tsv"))
    sh1 = shadow(os.path.join(oe, "shadow", "sh_t2c_1k.tsv"))
    psh20 = shadow(os.path.join(oe, "shadow", "sh_pub_20k.tsv"))

    def cls(c):
        n = c["nobs"]
        if not n:
            return dict(repl=None, par=None, mut=None, hyp=None, tog=None, nobs=0)
        return dict(repl=c["repl"] / n, par=c["parasitic"] / n, mut=c["mutual"] / n, hyp=c["hypercycle"] / n,
                    tog=c["togg_obs"] / c["togg_obs_n"] if c["togg_obs_n"] else None, nobs=n)

    worlds = []
    for r in W:
        d = {"f": r["founder"], "w": r["world"], "c": r["cond"], "l": "W" + r["layout"][-1], "alive": int(r["alive"])}
        for k in POP:
            d[k] = _f(r[k])
        d.update(cls(CW[r["world"] + "|" + r["founder"]]))
        key = r["founder"] + "|" + r["world"]
        d["sh20"], d["sh1"] = sh20[key], sh1[key]
        d["d20"] = d["qnn_total"] - d["sh20"]
        d["d1"] = d["qnn_total"] - d["sh1"]
        worlds.append(d)
    pub = []
    for r in PW:
        d = {"f": "pub", "w": r["world"], "c": "-", "l": "-", "alive": 1}
        for k in POP:
            d[k] = _f(r[k])
        d.update(cls(PC["pub/" + r["world"]]))
        d["tog"] = None
        d["sh20"] = psh20["pub|" + r["world"]]
        d["sh1"] = None
        d["d20"] = d["qnn_total"] - d["sh20"]
        d["d1"] = None
        pub.append(d)
    return worlds, pub


def check(B, worlds, pub):
    """Recompute rows of oe_generic/report/summary.md and shadow/qnn_shadow.md and compare."""
    oe = os.path.join(B.TANGO, "oe_generic")
    md = open(os.path.join(oe, "report", "summary.md")).read().split("\n")
    sec, n_checked = None, 0
    for line in md:
        if line.startswith("## "):
            sec = line
            continue
        if not line.startswith("| ") or line.startswith("| founder") or line.startswith("|---"):
            continue
        cells = [c.strip() for c in line.strip("|").split("|")]
        surv = "survivors" in sec
        if cells[0].startswith("published"):
            g = pub
        else:
            lay = "W" + cells[2][-1]
            g = [w for w in worlds if w["f"] == cells[0] and w["c"] == cells[1] and w["l"] == lay
                 and (w["alive"] or not surv)]
        if "popdy" in sec:
            assert int(cells[3]) == len(g), line
            q = _q([w["qnn_total"] for w in g])
            assert cells[4].split(" ")[0] == _g3(q[0]), (line, q)
            q = _q([w["unique"] for w in g])
            assert cells[9].split(" ")[0] == _g3(q[0]), (line, q)
        else:
            g = [w for w in g if w["nobs"]]
            assert int(cells[3]) == len(g), line
            for i, k in ((4, "repl"), (5, "par"), (6, "mut"), (7, "hyp")):
                assert cells[i].split(" ")[0] == _g3(_q([w[k] for w in g])[0]), (line, k)
        n_checked += 1
    sh = open(os.path.join(oe, "shadow", "qnn_shadow.md")).read().split("## Sensitivity")[0].split("\n")
    for line in sh:
        if not line.startswith("| ") or line.startswith("| founder") or line.startswith("|---"):
            continue
        cells = [c.strip() for c in line.strip("|").split("|")]
        g = pub if cells[0].startswith("published") else \
            [w for w in worlds if w["f"] == cells[0] and w["c"] == cells[1] and w["alive"]]
        assert int(cells[2]) == len(g), line
        assert cells[4] == f"{statistics.median(w['sh20'] for w in g):.3f}", line
        n_checked += 1
    return n_checked


def build(B):
    worlds, pub = load(B)
    n_checked = check(B, worlds, pub)
    LL = B.LAYOUT_LABEL
    # ---- downloads
    cols = ["founder", "world", "condition", "layout", "alive"] + POP + \
        ["class_nobs", "replicating", "parasitic", "mutual", "hypercycle", "toggles_per_reaction",
         "qnn_shadow_20k", "qnn_shadow_1k", "qnn_minus_shadow_20k", "qnn_minus_shadow_1k"]

    def row(w, src):
        return [w["f"] if src == "t2c" else "published", w["w"], w["c"], LL.get(w["l"], "-"), w["alive"]] + \
            [w[k] for k in POP] + [w["nobs"], w["repl"], w["par"], w["mut"], w["hyp"], w["tog"],
                                   w["sh20"], w["sh1"], w["d20"], w["d1"]]
    B.write_csv("sh2024_worlds.csv", cols, [row(w, "t2c") for w in worlds] + [row(w, "pub") for w in pub])

    # ---- sanity table: orig I2R2W2F2 survivors vs published runs
    og = [w for w in worlds if w["f"] == "orig" and w["c"] == "I2R2W2F2" and w["alive"]]

    def mq(g, k, fmt="{:.3g}"):
        q = _q([w[k] for w in g])
        if q is None:
            return "–"
        s = fmt.format(q[0])
        return s + (f" [{fmt.format(q[1])}–{fmt.format(q[2])}]" if q[1] is not None else "")
    num = lambda g, k: mq(g, k, "{:,.0f}")  # noqa: E731
    sanity = [
        ("QNN total", mq(og, "qnn_total"), mq(pub, "qnn_total")),
        ("QNN 1st half", mq(og, "qnn_h1"), mq(pub, "qnn_h1")),
        ("QNN 2nd half", mq(og, "qnn_h2"), mq(pub, "qnn_h2")),
        ("population min, 2nd half", num(og, "pop_min2"), num(pub, "pop_min2")),
        ("population max, 2nd half", num(og, "pop_max2"), num(pub, "pop_max2")),
        ("species max, 2nd half", num(og, "sp_max2"), num(pub, "sp_max2")),
        ("total unique species", num(og, "unique"), num(pub, "unique")),
        ("top-1 peak abundance", num(og, "top1_peak"), num(pub, "top1_peak")),
        ("long-lived species: median lifespan (record points)", mq(og, "ll_life_med"), mq(pub, "ll_life_med")),
        ("rho(length, lifespan)", mq(og, "ll_rho"), mq(pub, "ll_rho")),
        ("replicating share", mq([w for w in og if w["nobs"]], "repl"), mq(pub, "repl")),
        ("parasitic share", mq([w for w in og if w["nobs"]], "par"), mq(pub, "par")),
        ("mutual share", mq([w for w in og if w["nobs"]], "mut"), mq(pub, "mut")),
        ("hypercycle share", mq([w for w in og if w["nobs"]], "hyp"), mq(pub, "hyp")),
    ]
    sanity_html = "".join(f"<tr><td>{a}</td><td class=\"num\">{b}</td><td class=\"num\">{c}</td></tr>" for a, b, c in sanity)

    # ---- shadow table (survivors, layouts pooled), exploratory
    shrows = []
    for f in FOUND:
        for c in ["I2R2W2F2", "I2R1W2F2", "I2R0W2F2", "I0R1W2F2"]:
            g = [w for w in worlds if w["f"] == f and w["c"] == c and w["alive"]]
            if not g:
                continue
            shrows.append([B.FLABEL[f], c, len(g)] + [f"{statistics.median(w[k] for w in g):.3f}"
                                                       for k in ("qnn_total", "sh20", "d20", "sh1", "d1")])
    shrows.append([PUB_LABEL, "(2021)", len(pub)] + [f"{statistics.median(w[k] for w in pub):.3f}"
                                                               for k in ("qnn_total", "sh20", "d20")] + ["–", "–"])
    B.write_csv("sh2024_qnn_shadow_summary.csv",
                ["founder", "condition", "survivors", "QNN_obs", "shadow_20k", "obs_minus_shadow_20k", "shadow_1k",
                 "obs_minus_shadow_1k"], shrows)
    sh_html = "".join("<tr>" + "".join(f'<td class="{"num" if i >= 2 else ""}">{x}</td>' for i, x in enumerate(r)) + "</tr>"
                      for r in shrows)

    meta = {"founders": [{"k": f, "label": B.FLABEL[f]} for f in FOUND], "conds": CONDS, "role": COND_ROLE,
            "layouts": [{"k": "W1", "label": LL["W1"]}, {"k": "W3", "label": LL["W3"]}]}
    exp = B.pend("exploratory")
    body = f"""
<style>
.p5-legend {{ display:flex; gap:16px; flex-wrap:wrap; font-size:12.5px; color:var(--ink-2); margin:6px 0; }}
.p5-legend svg {{ vertical-align:middle; }}
select.btn {{ max-width: 320px; }}
ol.dev li {{ margin-bottom: 4px; }}
</style>
<h2>Stepney &amp; Hickinbotham (2024) measures</h2>
<p class="lede">The generic open-endedness measures of Stepney &amp; Hickinbotham, “On the Open-endedness of Detecting
Open-endedness” (Artificial Life 30(3):390–416, 2024), computed on the 560 confirmatory worlds (founders orig, sr4, P16, S16; pi1
and sr4pad were not in the confirmatory runs, so they are not on this page) and, with the same code, on 6 of their 8 published runs (2021 archive: runs 1–4 and 7–8; see the note below). {exp} Not part of the pre-registered analysis; no tests. Code and tables:
<code>experiments/tango/oe_generic/</code>; the measure-by-measure mapping: <code>oe_inventory.md</code>.</p>

<section class="card">
<h3>What was computed</h3>
{B.scope("Exploratory", "Confirmatory runs + published runs 1–4, 7–8", "orig, sr4, P16, S16", "0–2M steps")}
<div class="tablewrap"><table class="data"><thead><tr><th>measure</th><th>as computed here</th><th>their figure / table</th></tr></thead><tbody>
<tr><td><b>QNN</b> evolutionary activity</td><td>Record points every 20k steps (101 points, 0–2M). p(i,t) = species i's share of molecules;
per point, the sum over species whose share rose of (p(i,t) − p(i,t−1))². Total over the run, 1st half (points 1–50), 2nd half (51–100).</td><td>Figs 1–2</td></tr>
<tr><td>Population size</td><td>Molecules per record point; min and max over points 2–50 (40k–1M) and 51–100 (1.02M–2M).</td><td>Fig 3, Table 2</td></tr>
<tr><td><b>Species counts</b></td><td>Species present per record point (min/max per half); new species = first record point at which a species is seen
(mean per point); total unique species over the run.</td><td>Fig 4, Table 3</td></tr>
<tr><td>Top-1 peak</td><td>Highest count reached by any one species.</td><td>Figs 5–6, Tables A2–A9</td></tr>
<tr><td>Length vs lifespan</td><td>Species with lifespan &gt; 1 record point and length 3–150: number, median lifespan (record points),
Spearman ρ(length, lifespan).</td><td>Fig 7</td></tr>
<tr><td><b>Reaction classes</b></td><td>Every bound (active, passive) pair in each 100k checkpoint, weighted by how many times it is bound (nobs). Each pair is
reacted once in vitro (mutation off, ≤ 1001 steps), with the flip reaction and the two self-reactions; the first product only.
Repl1/Repl2: copies of the active/passive among {{active out, passive out, product}} exceed the inputs. Replicating = Repl1 or Repl2.
Parasitic = one molecule is copied and the other is copied neither in this reaction nor in the flip reaction. Mutual = each side is copied in the reaction or its flip.
Hypercycle = mutual, with neither molecule a self-replicator. Shares of observed reactions, pooled over a world's checkpoints.</td><td>Figs 10–11</td></tr>
<tr><td>Toggles</td><td><code>^</code> executions per observed reaction (reactions ending in &lt; 1001 steps), nobs-weighted.</td><td>Fig 12</td></tr>
</tbody></table></div>
<h4 style="margin:14px 0 4px">Differences from their method</h4>
<ol class="note dev" style="margin-top:0">
<li><b>Reaction classes at 20 points per run, not 100.</b> Tango keeps bound pairs only in its 100k checkpoints. The published runs
are sampled at the same 100k points for the comparison row.</li>
<li><b>Engine.</b> Their engine has the classic chemistry only (POINTERS 2222). Every Tango reaction, I2R2W2F2 included, was run with
<code>smol-react --compat --pointers</code> under the world's condition; the published row uses their engine. Cross-check on the orig
I2R2W2F2 checkpoints (2,091,864 directed reactions): same class in 99.92% of observed (checkpoint, pair) entries; 0 binding disagreements.</li>
<li><b>Step 0.</b> Tango's population file has no step-0 sample; step 0 is taken as the founder alone (QNN at t = 0 is 0 either way).</li>
<li><b>Dead worlds</b> count 0 molecules and 0 species after extinction; they appear only under “all worlds”. A world that dies before
100k has no checkpoint and no reaction classes.</li>
<li>Their rule, one in-vitro run per pair and the first product only, is used here, not the Tango pipeline's 5 seeds and all products.</li>
</ol>
<p class="note"><b>Published runs used: 1–4 and 7–8 (n = 6).</b> Runs 5–6 (box-rand: 100×125, 51 founders in random pairs) are left out of every
comparison on this page because their founder layout differs (runs 1–4: 125×100 and 7–8: 250×50, both 121 founders in a block,
as Tango's two layouts). They are kept only for the QNN reproduction check: this code gives QNN 2.875 and 0.975 on published
runs 5 and 6, against the paper's 2.874 and 0.972. (Changed 20 Dec; earlier versions of this page used all 8 runs.)</p>
</section>

<section class="card">
<h3>Published comparison: orig I2R2W2F2 survivors and the published runs</h3>
{B.scope("Exploratory", "Confirmatory runs + published runs 1–4, 7–8", "orig I2R2W2F2", f"survivors only: {len(og)} worlds, both layouts", "0–2M steps")}
<p class="note">The orig founder under the standard condition is the setup closest to theirs. Median [IQR] over worlds; Tango survivors
n = {len(og)} (both layouts), published runs n = {len(pub)}.</p>
<div class="tablewrap"><table class="data" style="max-width:820px"><thead><tr><th>measure</th><th class="num">Tango orig I2R2W2F2 survivors</th>
<th class="num">{PUB_LABEL}</th></tr></thead><tbody>{sanity_html}</tbody></table></div>
</section>

<section class="card">
<h3>QNN by founder and condition</h3>
{B.scope("Exploratory", "Confirmatory runs + published runs 1–4, 7–8", "12 founder × condition cells", "survivors (367) or all 560 worlds: see the control", "0–2M steps")}
<p class="note">One dot per world; colour = layout. Bar = median of the row (both layouts). The bottom row is published runs 1–4 and 7–8.
Hover a dot for the world, a row label for median [IQR] per layout.</p>
<div class="controls" id="q-controls"></div>
<div class="chart" id="q-chart"></div>
<div id="q-legend"></div>
<div id="q-table"></div>
</section>

<section class="card">
<h3>Species counts and population</h3>
{B.scope("Exploratory", "Confirmatory runs + published runs 1–4, 7–8", "12 founder × condition cells", "survivors (367) or all 560 worlds: see the control", "0–2M steps")}
<p class="note">As above, one dot per world. Measures per half run use record points 2–50 (1st half) and 51–100 (2nd half).</p>
<div class="controls" id="s-controls"></div>
<div class="chart" id="s-chart"></div>
<div id="s-legend"></div>
<div id="s-table"></div>
</section>

<section class="card">
<h3>Reaction classes</h3>
{B.scope("Exploratory", "Confirmatory runs + published runs 1–4, 7–8", "12 founder × condition cells", "survivors or all worlds alive at a checkpoint: see the control", "100k checkpoints, 0–2M")}
<p class="note">Median over worlds of each world's share of observed reactions (100k checkpoints). Colour = share (0–100%).
A reaction can count in more than one class (replicating overlaps parasitic and mutual), so a row does not sum to 100%.
Toggles per reaction is a count, not a share.</p>
<div class="controls" id="c-controls"></div>
<div class="chart" id="c-chart"></div>
<div id="c-legend"></div>
<div id="c-table"></div>
</section>

<section class="card">
<h3>QNN against a neutral shadow {exp}</h3>
{B.scope("Exploratory", "Confirmatory runs", "12 founder × condition cells", "survivors only, layouts pooled", "0–2M steps")}
<p class="note"><b>Our own construction</b>, not part of Stepney &amp; Hickinbotham's method (they use QNN because no neutral shadow is
available). Bedau-style: the shadow keeps each world's population, new species (entering at their real count) and net births and deaths
per grid interval, but who dies and who reproduces is independent of species. 10 replicates per world; shadow = their median. Primary grid
20k (the resolution common to all published runs); 1k is Tango's own resolution (no published equivalent). Survivors, layouts pooled,
medians over worlds. Limits stated in <code>oe_generic/shadow/README.md</code>: the shadow is mostly the entry term, depends strongly on
grid resolution, counts net rather than real turnover, and is well mixed.</p>
<div class="tablewrap"><table class="data" style="max-width:900px"><thead><tr><th>founder</th><th>condition</th><th class="num">survivors</th>
<th class="num">QNN observed</th><th class="num">shadow 20k</th><th class="num">observed − shadow 20k</th><th class="num">shadow 1k</th>
<th class="num">observed − shadow 1k</th></tr></thead><tbody>{sh_html}</tbody></table></div>
<p class="note">Per world, the QNN − shadow values are also in the dot charts above (measure menu).</p>
</section>

<section class="card">
<h3>Downloads</h3>
<p class="dl"><a href="downloads/sh2024_worlds.csv">sh2024_worlds.csv</a> <span class="muted">(every confirmatory world and published runs 1–4, 7–8: all
measures above)</span> <a href="downloads/sh2024_qnn_shadow_summary.csv">sh2024_qnn_shadow_summary.csv</a></p>
<p class="note">Page data checked at build time against <code>oe_generic/report/summary.md</code> and
<code>oe_generic/shadow/qnn_shadow.md</code> ({n_checked} rows).</p>
</section>
"""
    with open(os.path.join(B.HERE, "assets", "p5.js")) as f:
        script = f.read()
    B.page("sh2024.html", "Stepney & Hickinbotham (2024) measures", body,
           {"p5worlds": worlds, "p5pub": pub, "p5meta": meta}, script)
