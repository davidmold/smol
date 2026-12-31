#!/usr/bin/env python3
"""ZPA Step 13 (Susan Stepney, 31 Dec 2026; exploratory): builds zpa13/index.html from data/zpa13_warning.json and
data/zpa13_followup.json.  Usage: zpa13_page.py  (ends with "done")"""
import html, json, os

HERE = os.path.dirname(os.path.abspath(__file__))
W = json.load(open(os.path.join(HERE, "data", "zpa13_warning.json")))
F = json.load(open(os.path.join(HERE, "data", "zpa13_followup.json")))
esc = html.escape
PROMPT = """ZPA step 13 -- signatures for early warning of extinction.

Recall ZPA step 5, looking for early warnings of extinction.  We now have more powerful ZymePlan language, and reaction signatures.
Redo the analysis using these new tools rather than specially constructed reactions, and again, look at all reactions.

Do you find the same patterns as before?  If you find fewer warning markers, what features of the previous analysis made it more discriminating?  If you find more, what makes this approach more discriminating?"""
GN = {"fam5": "ZPA 5 design family", "prop": "property signature", "full": "full signature",
      "imark": "where Î goes", "population": "population (ZPA 5)", "unsigned": "unclassified share"}
o = []
w = o.append
w("""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>ZPA Step 13: signatures for early warning of extinction</title>
<link rel="stylesheet" href="../../tango-report/assets/report.css">
<style> section p, section li { max-width: 64rem; } blockquote { white-space: pre-wrap; }
 table.r td, table.r th { border-top: 1px solid #8884; padding: 3px 12px 3px 0; text-align: left; font-size: 0.9rem; vertical-align: top; }
 img { max-width: 100%; border: 1px solid #8885; border-radius: 4px; }
</style></head><body><main>
<p><a href="../">tango-qa</a> · <a href="../2026-12-27-susan-thread-toc/">Susan's analysis thread: contents</a></p>
<h1>Topic 6, Using ZymePlan for analysis, Step ZPA 13: signatures for early warning of extinction</h1>
<p><b>Asked by</b> Susan Stepney in Susan's analysis thread (Discord), 31 Dec 2026, 18:19 UTC. <b>Status: exploratory.</b>
No confirmatory contrast (C1–C4) is involved. About 1,000 tests were run without correction, so single p-values below are
descriptive; the permutation counts say whether there are more markers than chance.</p><h2>Prompt</h2>""")
w(f"<blockquote>Susan Stepney: {esc(PROMPT)}</blockquote>")
w("""<h2>Files</h2><ul>
<li>Results: <a href="zpa13_warning.json">zpa13_warning.json</a> (checkpoint tests, marker counts and permutation nulls,
top 60 features per checkpoint, event shares) and <a href="zpa13_followup.json">zpa13_followup.json</a> (event percentile
tests, copy-off variants, Î and regrow/retail presence).</li>
<li>Scripts: <a href="zpa13_warning.py">zpa13_warning.py</a> (classification of every reaction and the ZPA 5 tests),
<a href="zpa13_followup.py">zpa13_followup.py</a> (post-hoc follow-up), <a href="zpa13_fig.py">zpa13_fig.py</a> (figure),
<a href="zpa13_page.py">zpa13_page.py</a> (this page). Inputs in <code>analyses/</code> of the tango-claude project:
<code>data/zpa9_invitro.pkl</code> (ZPA 9's in vitro re-run of every pair, 715 MB, not published) and <code>data/zpa5/orig_*.tsv</code>.</li>
<li>Previous analysis: <a href="../2026-12-27-zymeplan-analysis-zpa5/">ZPA Step 5</a> (scripts <code>zpa5_predict.py</code>,
<code>zpa5_designs_dist.py</code>); signatures: <a href="../2026-12-31-zymeplan-analysis-zpa9/">ZPA Step 9</a>;
the 668 property signatures: <a href="../2026-12-31-zymeplan-analysis-zpa11/property_signatures_short.tsv">property_signatures_short.tsv</a>.</li>
</ul>""")
w(f"""<section><h2>What was done</h2>
<ul>
<li><b>Data:</b> the same as ZPA 5, the orig founder's 40 POINTERS 2222 runs (t2b1). 28 of them are extinct by 2M steps.</li>
<li><b>Reactions:</b> every (run, strand 1 species, strand 2 species, product) triple with an in vivo product, 1.17M triples.
Each is classified by ZPA 9's in vitro re-run of its pair, with both initiations. Only {W['unsigned_share']:.2%} of products
stay unclassified. ZPA 5 classified only pairs with ≥ 100 products, 89.6% of products.</li>
<li><b>Four classifications of the same reactions:</b>
 <ul>
 <li>ZPA 5's design family (recomputed for all reactions), {W['classes']['fam5']} classes;</li>
 <li>property signature, {W['classes']['prop']} classes;</li>
 <li>full signature, {W['classes']['full']} classes;</li>
 <li>where Î goes, {W['classes']['imark']} classes: it stays on strand 1, ends on strand 2, or goes out and back, plus joins
 of these where the two initiations differ.</li>
 </ul></li>
<li><b>Checkpoint tests (as ZPA 5):</b>
 <ul>
 <li>Checkpoints T = 50k, 100k, 200k, 300k and 500k. The 50k product bin ending at T is used, for the runs alive at T; the outcome
 is extinct by 2M.</li>
 <li>Features per classification: the number of classes in the bin and seen so far, the Shannon diversity of the class mix,
 the top class share, the share of each class, and whether each class has been seen by T. ZPA 5's population features
 are included for comparison.</li>
 <li>Statistics: AUC and two-sided Mann–Whitney p for each feature. A <b>warning marker</b> is a feature with p &lt; 0.05.</li>
 <li>The number of markers is compared with a permutation null: the survived/doomed labels of the runs alive at T are
 shuffled 1000 times, and the markers counted each time.</li>
 </ul></li>
<li><b>Events:</b> ZPA 5's bloom, die-off, takeover and extinction windows. Two tests:
 <ul>
 <li>ZPA 5's measure: the class share minus the pooled share of all runs in the same bins.</li>
 <li>A fairer test: the percentile of the event run's share among all runs in the same bins.</li>
 </ul></li>
</ul></section>""")
w("<section><h2>Warning markers at each checkpoint, against chance</h2><table class=r><tr><th>T</th><th>alive (doomed)</th>")
groups = ["fam5", "prop", "full", "imark", "population"]
for g in groups:
    w(f"<th>{GN[g]}</th>")
w("</tr>")
for c in W["checkpoints"]:
    w(f"<tr><td>{c['T'] // 1000}k</td><td>{c['alive']} ({c['doomed']})</td>")
    for g in groups:
        m = c["marks"].get(g)
        w(f"<td>{m['markers']} of {m['features']}<br><small>chance {m['null_mean']:.1f}; P {m['p_count']:.2f}</small></td>" if m else "<td></td>")
    w("</tr>")
w("""</table><p>Each cell: markers (p &lt; 0.05) of features tested; <i>chance</i> = mean count under shuffled labels;
<i>P</i> = share of shuffles with at least as many markers.</p></section>""")
fu = F["other"]
w(f"""<section><h2>Do we find the same patterns as ZPA 5?</h2><ul>
<li><b>Yes: population diversity is still the best early warning.</b> At 50k, a high dominant share (AUC 0.16, p 0.0005) and
low Shannon diversity (AUC 0.77, p 0.007) mark doomed runs. These are not reaction features. No classification of reactions
does better at any checkpoint.</li>
<li><b>Yes: release A marks survivors at 200k.</b> In ZPA 5's family the AUC is 0.80 (p 0.025); the matching property
signature A₁+A₂ , B ; A₁ , B , A₂ also gives 0.80 (p 0.031). ZPA 5 had 0.76 at 200k.</li>
<li><b>Yes: release B rises in extinction windows,</b> +4.8 points over the pooled baseline, as in ZPA 5. It comes from 3 of the 28
runs.</li>
<li><b>No: “regrow only in survivors” does not hold once all reactions are included.</b> Regrow is made in
{fu['regrow']['survivors']}/12 survivors and {fu['regrow']['doomed']}/28 doomed runs. ZPA 5 found it in 5/12 and 0/28, because its
≥ 100-product cut hid the rare regrow pairs. Retail is still only in survivors ({fu['retail']['survivors']}/12 against
{fu['retail']['doomed']}/28). But it first appears at 350k–950k in four of those five runs, after most doomed runs have died,
so it reflects lifetime.</li>
<li><b>Not for most of ZPA 5's event contrasts.</b> ZPA 5's measure (difference from the pooled share) counted a rare class as
“below baseline” in almost every event, because the pool of 40 runs nearly always has some. With the percentile test, a few
event contrasts remain:
 <ul>
 <li>regrow is lower in die-offs (mean percentile 0.45, p 3×10⁻⁵);</li>
 <li>reactions in which Î leaves strand 1 are lower in die-offs (0.41, p 3×10⁻⁵);</li>
 <li>reactions in which Î stays on strand 1 are higher in extinction windows (0.62, p 0.0003).</li>
 </ul></li>
</ul></section>""")
io = fu["i_out_by_50k"]
w(f"""<section><h2>Fewer or more markers?</h2>
<p><b>About the same number, and no more than chance.</b> At every checkpoint the property and full signatures give 2–3 markers
out of 53–85 features. The permutation null gives 1.9–4.0 (P 0.29–0.81). ZPA 5's families, recomputed on all reactions, give
0–2 markers, also at chance level.</p>
<ul>
<li><b>Property and full signatures give identical markers.</b> The 668 property signatures and 679 full signatures split the
products almost identically, so the extra schemas of a full signature add nothing here.</li>
<li><b>Why the coarse families are not worse per test:</b> with 12 survivors, each test has little power. A family pools many rare
signatures into one class with more products, so it gives fewer tests and steadier shares. Signatures split the same products
into hundreds of small classes. Each class is rarer, and there are more tests to pass. That pooling is what made ZPA 5's analysis
as discriminating as it was, per test.</li>
<li><b>Where signatures are more discriminating: the scan.</b> A signature keeps identity copies, so it separates
the copy-off that first scans the executing strand in place (A , B ; A¹ , B , B¹, 48.6% of all products) from the plain copy-off
(A , B ; A , B , B¹, 21.2%). ZPA 5's action signature drops identity copies and puts both in “copyoff”.
 <ul>
 <li>In the last bin before extinction, the two move in opposite directions (figure). Every scanning variant is
 depleted: scanning all of A 0.36 (p 2×10⁻⁵), the front 0.30, the back 0.26. Plain copy-off is enriched (0.67, p 0.009).</li>
 <li>Taken together, ZPA 5's copyoff family is just “higher” (0.66).</li>
 <li>At 300k the median share of scan-all copy-off is 58% in survivors and 2% in doomed runs (AUC 0.77, p 0.055).</li>
 </ul>
 This is a late sign, not an early warning, and it is post hoc.</li>
<li><b>Where Î goes gives the only early reaction-level marker above chance.</b> Î leaves strand 1 in some product by 50k
in {io['survivors']} survivors and {io['doomed']} doomed runs (Fisher p {io['fisher_p']:.3f}). Its 7 features are
7 markers against a chance level of 0.2 (P 0.028), but they all restate this one fact about 3 runs.</li>
</ul>
<img src="last_bin.png" alt="Dot plot: mean percentile of copy-off class shares in the last bin before extinction">
</section>""")
w("<section><h2>Event windows (percentile test)</h2><table class=r><tr><th>classification</th><th>event</th><th>classes p &lt; 0.05 / tested</th><th>strongest</th></tr>")
for L in ("fam5", "prop", "imark"):
    for kind, q in F["events"][L].items():
        top = "; ".join(f"{esc(r['cls'])} ({r['mean_pct']:.2f}, p {r['p']:.2g})" for r in q["top"][:2])
        w(f"<tr><td>{GN[L]}</td><td>{kind}</td><td>{q['signif']}/{q['tested']}</td><td>{top}</td></tr>")
w("""</table><p>Mean percentile of the event run's class share among all runs with products in the same bins: above 0.5 means
the class is enriched in the event window. Only classes made in ≥ 5 windows of that kind are tested. With 5% expected by
chance, die-offs stand out (15/53 property signatures); the other kinds are near chance.</p></section>""")
w("</main></body></html>")
open(os.path.join(HERE, "zpa13", "index.html"), "w").write("\n".join(o))
print("done")
