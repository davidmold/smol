#!/usr/bin/env python3
"""ZPA Step 14 (Susan Stepney, 31 Dec 2026; exploratory): builds zpa14/index.html.  Usage: zpa14_page.py (ends "done")"""
import html, json, os

HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, "data", "zpa14_pool.json")))
esc = html.escape
PROMPT = """ZPA step 14 -- pooling

full signatures are coarser than proerty signatures, but there is little difference. My original hope was that they would provide sufficiently finer grain distinctions to be useful.

You note that ZPA 5 has coarser pooling ("pools many rare signatures into one class with more products"), which may help discrimination

Devise a method for combining property reaction signatures, based just on properties of the signature structure (so don't just copy the ZPA 5 classes -- but you can be inspired by them, if you generalise them to simple pooling categories of signatures).
This approach should be hierarchical, in that at the top there are 2 classes (binds, does not bind) and then branches get subclasses.
The near final level is property signatures; the final level is full signatures.
(Does adding I ptr movements into the mix help at any point?)
Test your design on the same data -- is there a preferred level of pooling?  If so, examine the pooling and extract what distinctions it is making.

Try up to three times with different pooling methods."""
o = []
w = o.append
w("""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>ZPA Step 14: pooling signatures</title>
<link rel="stylesheet" href="../../tango-report/assets/report.css">
<style> section p, section li { max-width: 66rem; } blockquote { white-space: pre-wrap; }
 table.r td, table.r th { border-top: 1px solid #8884; padding: 3px 10px 3px 0; text-align: left; font-size: 0.86rem; vertical-align: top; }
 img { max-width: 100%; border: 1px solid #8885; border-radius: 4px; }
</style></head><body><main>
<p><a href="../">tango-qa</a> · <a href="../2026-12-27-susan-thread-toc/">Susan's analysis thread: contents</a></p>
<h1>Topic 6, Using ZymePlan for analysis, Step ZPA 14: pooling signatures by their structure</h1>
<p><b>Asked by</b> Susan Stepney in Susan's analysis thread (Discord), 31 Dec 2026, 18:40 UTC. <b>Status: exploratory.</b>
No confirmatory contrast (C1–C4) is involved. There are many tests and no correction, and the method was chosen after
seeing ZPA 13, so every p-value here is descriptive.</p><h2>Prompt</h2>""")
w(f"<blockquote>Susan Stepney: {esc(PROMPT)}</blockquote>")
w("""<h2>Files</h2><ul>
<li>Results: <a href="zpa14_pool.json">zpa14_pool.json</a> (every level of every method, scores at each checkpoint, its largest
classes) and <a href="zpa14_examine.json">zpa14_examine.json</a> (the classes behind the separating levels).</li>
<li>Scripts: <a href="zpa14_counts.py">zpa14_counts.py</a> (the joint property, full and Î class of every triple),
<a href="zpa14_pool.py">zpa14_pool.py</a> (the three pooling methods and the scoring), <a href="zpa14_examine.py">zpa14_examine.py</a>,
<a href="zpa14_fig.py">zpa14_fig.py</a>, <a href="zpa14_page.py">zpa14_page.py</a>. They need <code>data/zpa9_invitro.pkl</code> and
<code>data/zpa5/orig_*.tsv</code> in <code>analyses/</code> of the tango-claude project (not published: 715 MB).</li>
<li>Previous step: <a href="../2026-12-31-zymeplan-analysis-zpa13/">ZPA Step 13</a>.</li></ul>""")
w("""<section><h2>Two notes first</h2><ul>
<li><b>Full signatures are finer, not coarser.</b> Each full signature lies in one property signature, which is its first and
last schema. Here 668 property signatures split into 679 full ones, so only 11 property signatures have more than one full
form. That is why the two levels behave the same.</li>
<li><b>“Does not bind” is empty in these data.</b> The extracted runs record reactions that made a product, so every reaction
here bound. The top split is therefore one class. Filling the other branch would need encounter records, which the extraction
(zpa5_aida.py) did not keep.</li></ul></section>""")
w("""<section><h2>The structure a pooling can use</h2>
<p>Everything is read from a property signature's first schema (A , B) and last schema (A′ , B′ , products):</p>
<ul>
<li><b>Product kind:</b> copied material or original material only; source A, B, or both (a chimera); a whole strand or part of one.</li>
<li><b>Fate of A and of B:</b>
 <ul>
 <li><i>unchanged</i>;</li>
 <li><i>scanned</i>: the same subunits, some of them identity copies;</li>
 <li><i>cut</i>: subunits lost;</li>
 <li><i>grown</i>: subunits gained;</li>
 <li><i>rearranged</i>: both lost and gained;</li>
 <li><i>destroyed</i> (⊥).</li>
 </ul></li>
<li>A joined class, where the two initiations make the product differently, takes the joined keys of its members.</li>
</ul>
<p>The three methods (the three tries):</p>
<ol>
<li><b>M1, what is made:</b> binds › copy or release › + product sources › + product kinds › + kind counts › + fates of A and B ›
property signature › full signature. Classes per level: 1, 3, 13, 33, 63, 167, 668, 679.</li>
<li><b>M2, what happens to the reactants:</b> binds › fate of A › + fate of B › + copy or release › + sources › + kind counts ›
property › full. Classes per level: 1, 9, 40, 62, 115, 167, 668, 679.</li>
<li><b>M3, structural clusters:</b> the same features as tokens, plus the number of products and the deepest copy generation.
The 668 property signatures are clustered by Jaccard distance with average linkage, and the tree is cut at 2, 4, …, 256
clusters (nested). Then property, then full.</li>
</ol>
<p>Every level was also tried split by where Î goes (stays on strand 1, ends on strand 2, or goes out and back).</p>
<p><b>Score:</b> how well a level's product mix separates the runs that will die from those that survive (same 40 orig 2222
runs, all reactions):</p>
<ul>
<li>a PERMANOVA on Hellinger-transformed class shares at each checkpoint, with 999 label shuffles;</li>
<li>ZPA 13's marker count against shuffled labels;</li>
<li>a late test: each extinct run's last bin, compared with the survivors in the same bin.</li>
</ul></section>""")
w("""<section><h2>Is there a preferred level?</h2>
<img src="separation.png" alt="Separation against number of classes for each pooling method">
<p><b>No intermediate level is preferred.</b> No level of any method between the top and the property signatures separates doomed
from surviving runs (all p (all p ≥ 0.07)gt; 0.06). Where there is separation, it is at the two ends:</p>
<ul>
<li><b>At 50k, the coarsest split is best: where Î goes alone</b> (6 classes, p 0.02). Adding Î to any other level doesn't
help: the extra classes dilute it. This is ZPA 13's finding in another form: Î leaves strand 1 by 50k in 3 of 12 survivors and
in none of 26 doomed runs.</li>
<li><b>At 300k and late, the finest levels are best:</b> property and full signatures both give p 0.04 at 300k and p 0.024 in the
last bin. Every pooled level loses this.</li>
<li><b>Copy or release</b> (3 classes) is the only pooled level with markers above chance: 2 against 0.1 at 300k. Doomed runs
have more release (6.4% of products against 0.45%; AUC 0.79, p 0.047), but the PERMANOVA does not confirm it (p 0.53).</li>
</ul></section>""")
w("""<section><h2>What distinction the pooling misses</h2>
<p>At 300k, 85% of the property-level separation comes from two signatures that move in opposite directions:</p>
<table class=r><tr><th>property signature</th><th>survivors (12)</th><th>doomed (7)</th></tr>
<tr><td>A , B ; A¹ , B , B¹: scan <i>all</i> of A in place, then copy B</td><td>52% of products</td><td>20%</td></tr>
<tr><td>A₁+A₂+A₃ , B ; A₁+A₂¹+A₃ , B , B¹: scan a <i>middle part</i> of A, then copy B</td><td>2%</td><td>27%</td></tr></table>
<p>Every structural level puts both in the same class: copy, from B, whole B, one product, A scanned, B unchanged. Their
difference cancels as soon as they are pooled. What tells them apart is <b>how much of A the scan covers</b>: all of it, or a
middle stretch that stops short of A's end. None of the three methods encodes that. It is visible only in the subunit
indices, which is exactly what the property signature keeps and the pooling throws away.</p>
<p>The same holds before extinction (ZPA 13): the scan variants are depleted and plain copy-off is enriched. Pooled into
“A scanned”, the effect shrinks (last-bin percentile 0.35, p 0.045). Split by extent, it is clearer (scan all 0.36, p 2×10⁻⁵).</p>
</section>""")
w("""<section><h2>Does Î help?</h2><ul>
<li><b>Yes, on its own and early.</b> At 50k, where Î goes is the only partition that separates the runs (p 0.02).</li>
<li><b>No, as an extra split.</b> Splitting any structural level by Î never improves it, at any checkpoint.</li>
<li><b>Late, Î says the opposite of what one might expect.</b> In the last bin before extinction, almost every product comes
from a reaction in which Î stays on strand 1. That makes the dying runs <i>more uniform</i> than the survivors (t −2.86): they
have lost the reactions that move Î.</li>
</ul></section>""")
w("""<section><h2>What this suggests (not tried: you asked for at most three)</h2>
<p>A pooling that helps has to keep together reactions that change together in the runs. A purely structural pooling
groups by what a reaction does, but the two copy-offs above do the same thing to different extents, and the runs treat them
differently. A fourth method would add <b>scan extent</b> (none / all of A / front / back / middle) as its first split under
“copy”. A data-driven pooling, merging signatures whose shares correlate across runs, would find such splits by itself, but it
is no longer based on structure alone. Either way, with 12 survivors any early-warning claim needs a new set of runs to test.</p>
</section></main></body></html>""")
open(os.path.join(HERE, "zpa14", "index.html"), "w").write("\n".join(o))
print("done")
