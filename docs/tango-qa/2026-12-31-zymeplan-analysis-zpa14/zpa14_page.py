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
<a href="zpa14_pool.py">zpa14_pool.py</a> (M1, M2, the withdrawn clusters, and the scoring), <a href="zpa14_m3.py">zpa14_m3.py</a> (M3, copy and scan), <a href="zpa14_examine.py">zpa14_examine.py</a>,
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
<li><b>M3, copy and scan:</b> binds › copy or release › + what is copied or released (product kinds) › + how A is changed:
unchanged, cut, grown, rearranged, destroyed, or <i>scanned in place</i>, split by extent (all of A, its front, its back, or a
middle stretch, read from which of A's subunits carry identity copies) › + fate of B › + number of products › property › full.
Classes per level: 1, 3, 33, 105, 171, 199, 668, 679.</li>
</ol>
<p><b>Withdrawn:</b> my first M3 clustered the signatures by Jaccard distance over these features. Its classes had no readable
meaning, so it did not meet your condition that partitions should make sense from the signature structure
(18:44 UTC). It is kept in <a href="zpa14_pool.json">zpa14_pool.json</a> under “withdrawn” and not shown. Its replacement adds
scan extent, which ZPA 14's own first results pointed to, <b>so M3 is post hoc</b>.</p>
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
<ul>
<li><b>M1 and M2: no.</b> No level between the top and the property signatures separates doomed from surviving runs (all
p &gt; 0.06).</li>
<li><b>M3, copy and scan: yes, level 4</b> (copy or release › what is copied › how A is changed). With 105 classes it keeps all
the separation of the 668 property signatures: p 0.031 at 300k, and p 0.024 just before extinction. Every coarser level loses
it, and finer levels add nothing.</li>
<li><b>At 50k, the coarsest is best for every method: where Î goes alone</b> (6 classes, p 0.01–0.03). This is ZPA 13's
finding: Î leaves strand 1 by 50k in 3 of 12 survivors and in none of 26 doomed runs.</li>
<li><b>Copy or release</b> (3 classes) has markers above chance at 300k (2 against 0.1): doomed runs make more releases, 6.4% of
products against 0.45%. The PERMANOVA does not confirm it (p 0.53).</li>
</ul></section>
<section><h2>What M3's level 4 distinguishes</h2>
<p>Its biggest classes, with their share of all products: copy B whole after scanning all of A (48.6%), copy B whole with A
unchanged (21.2%), release part of B (5.7%), chimera copies with A rearranged (4.8%), and copy B whole after scanning the front
(3.9%), the middle (3.3%) or the back (1.7%) of A. At 300k, 85% of its separation comes from two of them:</p>
<table class=r><tr><th>class</th><th>survivors (12)</th><th>doomed (7)</th><th>last bin before extinction</th></tr>
<tr><td>copy B whole; A scanned: <i>all</i></td><td>52% of products</td><td>20%</td><td>depleted (percentile 0.36, p 2×10⁻⁵)</td></tr>
<tr><td>copy B whole; A scanned: <i>middle</i></td><td>2%</td><td>27%</td><td>no difference (0.47)</td></tr>
<tr><td>copy B whole; A unchanged (plain copy-off)</td><td>37%</td><td>40%</td><td>enriched (0.67, p 0.009)</td></tr>
<tr><td>copy B whole; A scanned: front</td><td>0.2%</td><td>3.6%</td><td>depleted (0.30, p 0.003)</td></tr></table>
<p>So the useful distinction is <b>how much of itself the copier scans before copying its partner</b>.</p>
<ul>
<li>Survivors at 300k are dominated by copiers that scan all of themselves.</li>
<li>Runs heading for extinction carry copiers that scan only a middle stretch.</li>
<li>In the final bin before extinction, the scanning copiers fade and plain copy-off takes over.</li>
</ul>
<p>M1 and M2 put all the scan variants in one class (A scanned), so the opposite movements cancel.</p></section>
<section><h2>Does Î help?</h2><ul>
<li><b>Yes, on its own and early.</b> At 50k, where Î goes is the only partition that separates the runs (p 0.02).</li>
<li><b>No, as an extra split.</b> Splitting any structural level by Î never improves it, at any checkpoint.</li>
<li><b>Late, Î says the opposite of what one might expect.</b> In the last bin before extinction, almost every product comes
from a reaction in which Î stays on strand 1. That makes the dying runs <i>more uniform</i> than the survivors (t −2.86): they
have lost the reactions that move Î.</li>
</ul></section>""")
w("""<section><h2>Caveats</h2><ul>
<li>M3 was designed after seeing which property signatures separate the runs, so its success is partly built in. It needs a fresh
set of runs to test.</li>
<li>Only 12 runs survive, and 7 doomed runs are left at 300k. The separation is modest (p ≈ 0.03) among many levels tried.</li>
<li>Still to read: <i>why</i> a copier scans a middle stretch only. Probably the copier binds part-way along itself and its scan stops at a subunit edge
before its end, so the stretch would be set by where its binding site and code lie. The next step would be to look at
those species.</li></ul></section>
</main></body></html>""")
open(os.path.join(HERE, "zpa14", "index.html"), "w").write("\n".join(o))
print("done")
