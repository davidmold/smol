#!/usr/bin/env python3
"""ZPA Step 15, more plots (Susan Stepney, 31 Dec 2026, 21:02 UTC; exploratory): builds zpa15p/index.html from
data/zpa15_plots.json and the images of zpa15_plots.py.  Usage: zpa15p_page.py  (ends with "done")"""
import html, json, os, shutil

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "zpa15p")
S = json.load(open(os.path.join(HERE, "data", "zpa15_plots.json")))
esc = html.escape
PROMPT = """ZPA step 15 -- more plots

Call the categories in pool level N the "level N signatures"

Repeat the ZPA step 10 plots, one for each pooling level N:

1. one plot with number of unique level N signatures, against timestep, with one line for each of the 40 runs
2. 40 mini plots -- each a stacked plot of number of instances of each level N signature against time"""

o = []
w = o.append
w("""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>ZPA Step 15, more plots: level N signatures over time</title>
<link rel="stylesheet" href="../../tango-report/assets/report.css">
<style> section p, section li { max-width: 66rem; } blockquote { white-space: pre-wrap; }
 img { max-width: 100%; border: 1px solid #8885; border-radius: 4px; margin: 0.4rem 0; }
 table.r td, table.r th { border-top: 1px solid #8884; padding: 3px 12px 3px 0; text-align: left; font-size: 0.86rem; }
</style></head><body><main>
<p><a href="../">tango-qa</a> · <a href="../2026-12-27-susan-thread-toc/">Susan's analysis thread: contents</a></p>
<h1>Topic 6, Using ZymePlan for analysis, Step ZPA 15, more plots: level N signatures over time</h1>
<p><b>Asked by</b> Susan Stepney in Susan's analysis thread (Discord), 31 Dec 2026, 21:02 UTC. <b>Status: exploratory.</b>
These are descriptive plots of the orig 2222 runs (t2b1). No confirmatory contrast (C1–C4) is involved.</p><h2>Prompt</h2>""")
w(f"<blockquote>Susan Stepney: {esc(PROMPT)}</blockquote>")
w("""<h2>What is plotted</h2><ul>
<li>The plots are those of <a href="../2026-12-31-zymeplan-analysis-zpa10/">ZPA Step 10</a>, redone for each level of the M3
(copy-and-scan) pooling of <a href="../2026-12-31-zymeplan-analysis-zpa14/">ZPA Step 14</a>. Its classes are described level by
level in <a href="../2026-12-31-zymeplan-analysis-zpa15/">ZPA Step 15</a>.</li>
<li>A <b>level N signature</b> is a class at pooling level N: L1 binds, L2 copy or release, L3 + what is copied or released,
L4 + how A is changed (scan extent), L5 + fate of B, L6 + number of products. Then come the property signature and the full
signature.</li>
<li>The data are every orig 2222 triple with an in vivo product (1,170,934), counted per 50k-step bin. As before, a class joins
the initiations that make the product. The data are the same as ZPA 14's (<code>data/zpa14_joint.pkl</code>).</li>
<li>Plot 1: the number of distinct level N signatures that made a product in each bin, with one line per run. Each line ends at
the run's last bin, and a dot marks a run that went extinct.</li>
<li>Plot 2: 40 panels, one per run. Each is stacked by the products made in each bin by each level N signature. The 8 commonest
signatures overall are coloured, and the rest are thin grey bands (one per signature). The y-scales differ between panels.</li>
<li>Script: <a href="zpa15_plots.py">zpa15_plots.py</a>. Summary numbers: <a href="zpa15_plots.json">zpa15_plots.json</a>.</li>
</ul>""")
w("<section><h2>Summary</h2><table class='r'><tr><th>level</th><th>classes</th><th>mean unique per bin (alive runs)</th>"
  "<th>max in a bin</th><th>survivors, last bin (median)</th><th>per run, all time (median / max)</th></tr>")
for lv, d in S.items():
    al = [u for r in d["runs"].values() for u in r["unique"][:r["last_bin"] + 1]]
    surv = [r["unique"][39] for r in d["runs"].values() if r["last_bin"] == 39]
    tot = [r["total"] for r in d["runs"].values()]
    w(f"<tr><td>{lv} {esc(d['name'])}</td><td>{d['classes']}</td><td>{np.mean(al):.1f}</td><td>{max(al)}</td>"
      f"<td>{np.median(surv):g}</td><td>{np.median(tot):g} / {max(tot)}</td></tr>")
w("</table></section>")
for lv, d in S.items():
    nm = f"Level {lv[1]} signatures ({d['name']})" if lv.startswith("L") else d["name"].capitalize() + "s"
    w(f"<section><h2>{esc(nm)}: {d['classes']} classes</h2>")
    w(f"<p><a href='unique_{lv}.png'><img src='unique_{lv}.png' alt='unique {esc(nm)} per run'></a></p>")
    w(f"<p><a href='stacked_{lv}.png'><img src='stacked_{lv}.png' alt='stacked products by {esc(nm)}, one panel per run'></a></p>")
    w("</section>")
w("</main></body></html>")
open(os.path.join(OUT, "index.html"), "w", encoding="utf-8").write("\n".join(o))
shutil.copy(os.path.join(HERE, "zpa15_plots.py"), OUT)
shutil.copy(os.path.join(HERE, "zpa15p_page.py"), OUT)
shutil.copy(os.path.join(HERE, "data", "zpa15_plots.json"), OUT)
print("done")
