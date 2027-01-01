#!/usr/bin/env python3
"""ZPA Step 16 (Susan Stepney, 1 Jan 2027; exploratory): builds zpa16/index.html.  Usage: zpa16_page.py (ends "done")"""
import html, json, os, shutil

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "zpa16")
H = json.load(open(os.path.join(HERE, "data", "zpa16_hist.json")))
P = json.load(open(os.path.join(HERE, "data", "zpa14_pool.json")))["methods"]["M3 copy and scan"]
c = {int(k): v for k, v in H["counts"].items()}
w = {int(k): v for k, v in H["product_share"].items()}
PROMPT = """ZPA step 16 -- histogram

remind me -- which level was the best extinction discriminator?

plot a histogram of the number of schemas in a full signature for all the full signature classes"""
rows = []
for r in P:
    if r["with_I"]:
        continue
    t = {x["T"]: x["p"] for x in r["score"]["T"]}
    rows.append(f"<tr><td>{html.escape(r['level'])}</td><td>{r['classes']}</td><td>{t[50000]:.3f}</td><td>{t[300000]:.3f}</td>"
                f"<td>{r['score']['late']['p']:.3f}</td></tr>")
s35 = sum(c[k] for k in (3, 4, 5))
w35 = sum(w[k] for k in (3, 4, 5)) * 100
tail = sum(v for k, v in c.items() if k > 6)
wtail = sum(v for k, v in w.items() if k > 6) * 100
o = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>ZPA Step 16: schemas per full signature</title>
<link rel="stylesheet" href="../../tango-report/assets/report.css">
<style> section p, section li {{ max-width: 66rem; }} blockquote {{ white-space: pre-wrap; }}
 img {{ max-width: 100%; border: 1px solid #8885; border-radius: 4px; }}
 table.r td, table.r th {{ border-top: 1px solid #8884; padding: 3px 12px 3px 0; text-align: left; font-size: 0.86rem; }}
</style></head><body><main>
<p><a href="../">tango-qa</a> · <a href="../2026-12-27-susan-thread-toc/">Susan's analysis thread: contents</a></p>
<h1>Topic 6, Using ZymePlan for analysis, Step ZPA 16: the best discriminating level, and schemas per full signature</h1>
<p><b>Asked by</b> Susan Stepney in Susan's analysis thread (Discord), 1 Jan 2027, 09:08 UTC. <b>Status: exploratory.</b>
No confirmatory contrast (C1–C4) is involved, and the p-values are descriptive: there are many tests, no correction, and M3 was
designed after seeing the data.</p><h2>Prompt</h2>
<blockquote>Susan Stepney: {html.escape(PROMPT)}</blockquote>
<section><h2>1. The best extinction discriminator</h2>
<p>The best was <b>M3 level 4</b> ("+ how A is changed", with the scan extent; 105 classes), from
<a href="../2026-12-31-zymeplan-analysis-zpa14/">ZPA Step 14</a>. It is the coarsest level that keeps the full separation of
the runs that survived from those that went extinct:</p><ul>
<li>At 300k steps, the PERMANOVA on class shares gives p 0.031.</li>
<li>For each extinct run's last bin against the survivors, p is 0.024.</li>
<li>Finer levels (L5, L6, property and full signatures) give the same result, and coarser levels lose it.</li>
<li>85% of the separation comes from two classes: "copy B whole; A scanned: all" (52% of products in survivors against 20% in
doomed runs) and "copy B whole; A scanned: middle" (2% against 27%).</li>
<li>At 50k steps no signature level separates the runs. Where Î goes, on its own, does better (p 0.014).</li></ul>
<table class="r"><tr><th>M3 level (without Î)</th><th>classes</th><th>p at 50k</th><th>p at 300k</th><th>p, last bin before extinction</th></tr>
{''.join(rows)}</table>
<p>Source: <a href="../2026-12-31-zymeplan-analysis-zpa14/zpa14_pool.json">zpa14_pool.json</a> (method "M3 copy and scan").</p></section>
<section><h2>2. Schemas per full signature</h2>
<p><a href="schemas_hist.png"><img src="schemas_hist.png" alt="histogram of schemas per full signature"></a></p><ul>
<li>A full signature has one schema for the initial state and one after each copy or cleave, so n schemas means n − 1 steps.</li>
<li>All {H['classes']} full-signature classes are counted. The {H['joined']} joined classes (the two initiations make the product
differently) are counted once, by their longer form.</li>
<li>{s35} classes ({s35 / H['classes'] * 100:.0f}%) have 3–5 schemas, and they make {w35:.1f}% of products. The median is
{H['median']:g} schemas; weighted by products, the mean is {H['mean_weighted']:.2f}.</li>
<li>There is a long thin tail. {tail} classes have more than 6 schemas, up to {H['max']:,}. They are repeated copy-and-cleave loops. The six longest (715 to 2,104 schemas) each release hundreds of products
in one reaction, up to 1,052, with one copy and one cleave per product. Together they make {wtail:.4f}% of products.</li>
<li>Files: <a href="zpa16_hist.py">zpa16_hist.py</a>, <a href="zpa16_hist.json">zpa16_hist.json</a> (the count per number of
schemas).</li></ul></section></main></body></html>"""
open(os.path.join(OUT, "index.html"), "w", encoding="utf-8").write(o)
for f in ("zpa16_hist.py", "zpa16_page.py"):
    shutil.copy(os.path.join(HERE, f), OUT)
shutil.copy(os.path.join(HERE, "data", "zpa16_hist.json"), OUT)
print("done")
