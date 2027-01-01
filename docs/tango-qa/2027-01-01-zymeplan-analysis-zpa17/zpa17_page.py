#!/usr/bin/env python3
"""ZPA Step 17 (Susan Stepney, 1 Jan 2027; exploratory): builds zpa17/index.html from data/zpa17_metrics.json.
Usage: zpa17_page.py  (ends with "done")"""
import html, json, os, shutil

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "zpa17")
R = json.load(open(os.path.join(HERE, "data", "zpa17_metrics.json")))
esc = html.escape
LVS = ["L2", "L3", "L4", "L5", "L6", "P", "F"]
PROMPT = """ZPA 17 -- metrics

Some complexity measures need a metric: the distance between two data points.

1. Consider a data point to be a **reaction** A .> B, as possibly represented by a ZymeSpec, a ZymePlan, a signature, a reaction trace, ...
2. design 5 different metrics on reactions, and evaluate their suitability
    1. there should be a wide range of distances; they shouldn't all cluster around the same value
    2. there shouldn't be large discretisation effects; if each distance is Nat, there should be many different possible values
    3. reactions in the same class should tend to have smaller distances between them than reactions in different classes (this doesn't have to be exact, just a trend) -- at all levels
    4. any other suitability criterion you think is useful
3. summarise the results; plot a 2d projection of the classes in each metric, at each level, that respects as much as possible the distances
4. repeat the above where a data point is now a 4-tuple of reactions: A .> B, B .> A, A .> A, B .>B"""
DESC = {
    "D1 structure": "Gower distance on the signature's structural features: M3's copy or release, fates of A and B and scan "
                    "extent (0/1 each), Jaccard distance on the set of product kinds, and range-scaled log counts (products, "
                    "deepest copy generation, schemas, subunits of A and of B, copies, cleaves, execution steps). "
                    "Representation: the signature, summarised.",
    "D2 signature": "Normalised edit distance between the full signatures as token sequences (each subunit with its index "
                    "and copy path, plus strand and schema separators). Representation: the full signature.",
    "D3 plan": "Normalised edit distance between the ZymePlan action stages as atomic actions, with places abstracted to "
               "strand, copy generation and edge (W->A0.end, R->B0.start, copy->B0.end, F->B1.start, cleave). "
               "Representation: the ZymePlan.",
    "D4 trace": "Normalised edit distance between the opcode sequences that smol-react executed (at most 3,000 steps). "
                "Representation: the reaction trace.",
    "D5 strings": "Normalised compression distance (zlib) between the reactions written out as strings: strand 1, strand 2, "
                  "then both after, then the products. Representation: the molecules (what ZymeSpec's value semantics sees, "
                  "with real sequences)."}


def table(kind):
    M = R[kind]["metrics"]
    o = ["<table class='r'><tr><th>metric</th><th>mean</th><th>5–95%</th><th>IQR</th><th>CV</th><th>pairs ±0.05 of median</th>"
         "<th>distinct values</th><th>commonest value (share)</th><th>entropy (bits)</th><th>triangle violations</th>"
         "<th>different full signatures at 0</th></tr>"]
    for m, r in M.items():
        o.append(f"<tr><td>{m}</td><td>{r['mean']:.2f}</td><td>{r['q'][0]:.2f}–{r['q'][4]:.2f}</td><td>{r['iqr']:.2f}</td>"
                 f"<td>{r['cv']:.2f}</td><td>{r['near_median'] * 100:.0f}%</td><td>{r['distinct']:,}</td>"
                 f"<td>{r['top_value']:.3f} ({r['top_share'] * 100:.1f}%)</td><td>{r['entropy_bits']:.1f}</td>"
                 f"<td>{r['triangle_violations'] * 100:.3f}%</td><td>{r['zero_distinct'] * 100:.2f}%</td></tr>")
    o.append("</table>")
    o.append("<p><b>Class structure</b>, as the AUC: the chance that a random pair from the same class is closer than a random "
             "pair from different classes (0.5 = no trend, 1 = always). The ratio of the mean between-class distance to the "
             "mean within-class distance is in brackets. The last row gives the number of within-class pairs.</p>")
    o.append("<table class='r'><tr><th>metric</th>" + "".join(f"<th>{lv}</th>" for lv in LVS) + "</tr>")
    for m, r in M.items():
        cells = []
        for lv in LVS:
            c = r["classes"][lv]
            cells.append(f"<td>{c['auc']:.2f} ({c['ratio']:.2f})</td>" if c.get("auc") is not None and c.get("ratio")
                         else f"<td>{c.get('auc', float('nan')):.2f}</td>")
        o.append(f"<tr><td>{m}</td>{''.join(cells)}</tr>")
    first = next(iter(M.values()))
    o.append("<tr><td><i>within-class pairs</i></td>" + "".join(f"<td>{first['classes'][lv]['within']:,}</td>" for lv in LVS)
             + "</tr></table>")
    o.append("<p><b>Spearman correlation between metrics</b> (200,000 random pairs): "
             + "; ".join(f"{a.replace(' ~ ', ' vs ')} {v:.2f}" for a, v in R[kind]["correlation"].items()) + ".</p>")
    o.append("<p><b>Projection stress-1</b> (SMACOF MDS of the class-mean distances; 0 = exact, above 0.2 = poor): "
             + "; ".join(f"{m} {min(v for k, v in s.items() if k != 'L2'):.2f}–{max(v for k, v in s.items() if k != 'L2'):.2f}"
                         f" (L3–F; L2 {s['L2']:.2f})" for m, s in R[kind]["stress"].items())
             + (". With only 3 classes, L2 is exact." if kind == "reactions" else ".") + "</p>")
    return "\n".join(o)


o = [f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>ZPA Step 17: metrics on reactions</title>
<link rel="stylesheet" href="../../tango-report/assets/report.css">
<style> section p, section li {{ max-width: 66rem; }} blockquote {{ white-space: pre-wrap; }}
 img {{ max-width: 100%; border: 1px solid #8885; border-radius: 4px; margin: 0.3rem 0; }}
 table.r td, table.r th {{ border-top: 1px solid #8884; padding: 3px 10px 3px 0; text-align: left; font-size: 0.82rem; vertical-align: top; }}
</style></head><body><main>
<p><a href="../">tango-qa</a> · <a href="../2026-12-27-susan-thread-toc/">Susan's analysis thread: contents</a></p>
<h1>Topic 6, Using ZymePlan for analysis, Step ZPA 17: metrics on reactions and on 4-tuples of reactions</h1>
<p><b>Asked by</b> Susan Stepney in Susan's analysis thread (Discord), 1 Jan 2027, 09:19 UTC. <b>Status: exploratory.</b>
This is design work with descriptive statistics on the orig 2222 runs (t2b1). No confirmatory contrast (C1–C4) is involved.</p>
<h2>Prompt</h2><blockquote>Susan Stepney: {esc(PROMPT)}</blockquote>
<h2>Data</h2><ul>
<li><b>Reactions ({R['reactions']['n']:,}).</b> For every one of ZPA 14's 853 joint class keys I took up to 2 of its
(strand 1, strand 2) pairs, those with the most in vivo products. Each was re-run in vitro with the initiation that makes the
product, and traced. 1 pair failed, which leaves 1,436 reactions. Every class at every M3 level is represented. The sample is
<i>stratified by class</i>, not weighted by products. A reaction's class at each level is its key's (joined) class.</li>
<li><b>4-tuples ({R['tuples']['n']:,}).</b> For every sampled pair with A ≠ B, I ran the four reactions A ⋗ B, B ⋗ A, A ⋗ A and
B ⋗ B in vitro. X ⋗ Y means X executes on Y: initiated by X if that happens, else by Y. If X never executes on Y, the element is
"none". A ⋗ B happens in every tuple by construction, B ⋗ A in 753, A ⋗ A in 1,291 and B ⋗ B in 1,130. A tuple's class at
a level is the 4-tuple of its elements' own classes at that level. 9 of 4,464 reactions failed, and their tuples were dropped.</li>
<li><b>Caps.</b> Looping reactions have up to 2,104 schemas, so a stored full signature keeps its first 60 schemas and the last
one (this affects D2, and the full-signature class of tuple elements). A trace keeps at most 3,000 steps.</li>
<li>Scripts: <a href="zpa17_data.py">zpa17_data.py</a> (sample and representations), <a href="zpa17_metrics.py">zpa17_metrics.py</a>
(metrics, evaluation and figures) and <a href="zpa17_page.py">zpa17_page.py</a>. Results: <a href="zpa17_metrics.json">zpa17_metrics.json</a>.</li></ul>
<h2>The five metrics</h2><p>All five are scaled to [0, 1]. For 4-tuples, the distance is the mean of the four component distances,
with none–none = 0 and none–anything = 1.</p><ul>"""]
o += [f"<li><b>{m}</b>: {esc(d)}</li>" for m, d in DESC.items()]
o.append("""</ul><h2>Summary</h2><ul>
<li><b>Every metric is, in practice, a metric.</b> Triangle-inequality violations are at most 0.03% of 200,000 random triples
(normalised edit distance and NCD are not guaranteed to be metrics). Distinct reactions are almost never at distance 0. The
exception is D3 plan: 0.9% of pairs with different full signatures are at 0, because the abstract plan forgets subunit indices.</li>
<li><b>Spread.</b> D1–D4 spread well: the interquartile range is 0.15–0.38 and the coefficient of variation about 0.3.
<b>D5 strings clusters</b>: 65% of pairs lie within ±0.05 of its median (0.78), and its CV is 0.10. D2 and D3 pile up at
1.0, where two reactions have nothing in common.</li>
<li><b>Discretisation.</b> D1 (712,637 distinct values) and D4 (47,447) are effectively continuous. <b>D3 plan is the most
discrete</b>: 2,650 values, 11% of pairs at exactly 0.5, and spikes at simple fractions, because plans are short. D2 is in
between, with 4.5% of pairs at 0.5.</li>
<li><b>Class structure.</b>
 <ul>
 <li><b>D1</b> separates classes at every level (AUC 0.80 at L2, 0.99–1.00 from L4 on), but this is circular: it is built from
 the very features that define the M3 classes.</li>
 <li><b>D2 and D3</b> score about 1.0 at the property and full levels, but that is by construction, since the same signature
 gives (nearly) distance 0. Between L2 and L6 they are weak (AUC 0.51–0.74).</li>
 <li><b>D4 trace</b> is the fairest test, because nothing in it refers to the classes: AUC 0.57–0.68 at L2–L6 and 0.87 at
 property and full. The trend is real but modest.</li>
 <li><b>D5</b> is weakest at the coarse levels (0.54–0.68) and reaches 0.79–0.80 at P and F, where a within-class pair is mostly
 two related pairs of one key.</li>
 </ul></li>
<li><b>The metrics measure different things.</b> For single reactions their correlations are low (ρ 0.11–0.59; D4 and D5 are
nearly independent of the rest).</li>
<li><b>Projections.</b> At L3 and beyond, SMACOF stress is 0.25–0.38 in every metric, so a 2-D map keeps only the coarse
layout. The class-mean distances are nearly uniform, which is why the maps look like rings. The biggest classes, though, sit
apart in a consistent way.</li>
<li><b>4-tuples.</b>
 <ul>
 <li>Averaging four components gives more distinct values (D3: 32,063) and similar spread.</li>
 <li>The class trend is much stronger at every level: AUC at L3 is 0.81–0.98, and at L4–L6 it is 0.81 for D5 and 0.95–1.00 for
 D1–D4.</li>
 <li>This is partly because the pattern of which of the four reactions happen (the "none" elements, at distance 1) is shared by
 the metric and the class. Correlations between metrics rise to 0.57–0.81 for the same reason.</li>
 <li>At fine levels, within-class tuples are few (403 pairs at F), and many of them are identical tuples.</li>
 </ul></li>
<li><b>Recommendation (exploratory).</b>
 <ul>
 <li><b>D4 trace</b> for a general-purpose reaction metric: wide range, fine-grained, independent of the classes, and it still
 follows them.</li>
 <li><b>D1 structure</b> when the metric should agree with the signature classes. Its spread is narrower, and it never exceeds
 0.83.</li>
 <li>Avoid D5 for fine distinctions (it clusters), and D3 if ties matter.</li>
 </ul></li>
</ul>""")
for kind, title in (("reactions", "Reactions"), ("tuples", "4-tuples of reactions (A ⋗ B, B ⋗ A, A ⋗ A, B ⋗ B)")):
    o.append(f"<section><h2>{title}: {R[kind]['n']:,} data points</h2>")
    o.append(table(kind))
    o.append(f"<p><a href='{kind}_hist.png'><img src='{kind}_hist.png' alt='distance distributions'></a></p>")
    o.append(f"<p><a href='{kind}_auc.png'><img src='{kind}_auc.png' alt='AUC by level' style='max-width:46rem'></a></p>")
    o.append("<h3>2-D projections of the classes, one figure per metric</h3>")
    for m in DESC:
        f = f"{kind}_{m.split()[0]}.png"
        o.append(f"<p><b>{m}</b><br><a href='{f}'><img src='{f}' alt='{kind} {m} projection'></a></p>")
    o.append("</section>")
o.append("</main></body></html>")
open(os.path.join(OUT, "index.html"), "w", encoding="utf-8").write("\n".join(o))
for f in ("zpa17_data.py", "zpa17_metrics.py", "zpa17_page.py"):
    shutil.copy(os.path.join(HERE, f), OUT)
shutil.copy(os.path.join(HERE, "data", "zpa17_metrics.json"), OUT)
print("done")
