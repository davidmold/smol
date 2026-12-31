#!/usr/bin/env python3
"""ZPA Step 11 (Susan Stepney, 31 Dec 2026; exploratory): builds analyses/zpa11/index.html from data/zpa11_t3.json.
Usage: zpa11_page.py   (ends with "done")"""
import html, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from zpa9_page import zp_html  # noqa: E402

T = json.load(open(os.path.join(HERE, "data", "zpa11_t3.json")))
esc = html.escape
BASE = "https://davidmold.github.io/smol/tango-qa/2026-12-31-zymeplan-analysis-zpa11/"
PROMPT = """ZPA step 11. t3 again

1. Design the set of t3 strings without the self-scan, but with the RT (toggle) and RI (no toggle) options. Give the strings, the plans of each replicator reacting with itself and with the parasite (6 reactions), and the ZymeTrak diagrams.
2. Give me a link to the 668 property/full signature data file (always provide links to files when mentioned, so I don't have to search though documents and directories to find them)"""

o = []
w = o.append
w("""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>ZPA Step 11: t3 without the self-scan</title>
<link rel="stylesheet" href="../../tango-report/assets/report.css">
<style> section p, section li { max-width: 64rem; } blockquote { white-space: pre-wrap; }
 pre.zp, pre.seq { font: 0.84rem/1.45 ui-monospace, monospace; padding: 0.6rem 0.9rem; border: 1px solid #8885;
          border-radius: 6px; overflow-x: auto; max-width: 64rem; }
 pre.seq { white-space: pre-wrap; word-break: break-all; }
 .ptr { font-family: ui-monospace, monospace; }
 .rx { display: flex; flex-wrap: wrap; gap: 16px; align-items: flex-start; margin-bottom: 1.6rem; }
 .rx pre { flex: 1 1 300px; margin: 0; } .rx figure { flex: 1 1 460px; max-width: 640px; margin: 0; }
 .rx img { width: 100%; border: 1px solid #8885; border-radius: 4px; }
 table.r td, table.r th { border-top: 1px solid #8884; padding: 3px 12px 3px 0; text-align: left; font-size: 0.9rem; }
</style></head><body><main>
<p><a href="../">tango-qa</a> · <a href="../2026-12-27-susan-thread-toc/">Susan's analysis thread: contents</a></p>
<h1>Topic 6, Using ZymePlan for analysis, Step ZPA 11: t3 without the self-scan</h1>
<p><b>Asked by</b> Susan Stepney in Susan's analysis thread (Discord), 31 Dec 2026, 17:04 UTC. <b>Status: exploratory</b>
design work; no confirmatory contrast (C1–C4) is involved.</p><h2>Prompt</h2>""")
w(f"<blockquote>Susan Stepney: {esc(PROMPT)}</blockquote>")
w(f"""<h2>Files</h2><ul>
<li>The 668 property signatures and the full signatures each captures (ZPA Step 9, all orig 2222 reactions), tab-separated,
Book text form: <a href="property_signatures_short.tsv">property_signatures_short.tsv</a> (436 KB; full signatures over 12
schemas cut to the first 6 and last 2) and <a href="property_signatures.tsv.gz">property_signatures.tsv.gz</a> (260 KB
gzipped, 27 MB unpacked; every schema). Columns: property_no, property_products, property_signature, full_no,
full_products, families, zpa5_signatures, schemas, full_signature. Script <a href="zpa11_sigfile.py">zpa11_sigfile.py</a>.</li>
<li>This step's data: <a href="zpa11_t3.json">zpa11_t3.json</a> (strands, all 16 ordered pairs in the port and smol-react,
1000-seed tallies, the 9 plans and signatures). Scripts: <a href="zpa11_t3.py">zpa11_t3.py</a>, <a href="zpa11_page.py">zpa11_page.py</a>;
they use <code>zpa9_plans.py</code>, <code>zpa9_text.py</code> and <code>zpa8_defence.py</code> in <code>analyses/</code> of the tango-claude project.</li>
</ul>
<section><h2>1. The strands</h2>
<p>As in ZPA Step 8 (binding region L = the founder ORIG's first 36 letters, ORIG's copy-off code, tag OYHOB), with the
self-scan <code>$=?&gt;$</code> removed. R0 is then ORIG itself. In RT the toggle comes first: Î goes to the partner at its
alignment start, runs along its letters to the partner's own <code>^A</code> and comes back (no <code>$</code> is needed after it
now, because no partner code moves F̂ on the way). P has no code at all but the end.</p><pre class=seq>""")
for k, v in T["mols"].items():
    w(f"{k:3s} ({v['length']}): {esc(v['seq'])}")
w("</pre><p>For smol-react (a PAIRS file):</p><pre class=seq>")
for k, v in T["mols"].items():
    w(f"R {k} {esc(v['seq'])}")
w(f"""</pre>
<p>The Python port and smol-react (<code>--exact-p1 --final</code>) agree on {T['agree']}/16 ordered pairs (steps, final strands,
products). X ⋗ Y means X executes; with equal binding, smol makes the non-initiator execute, so “RT ⋗ P” is smol-react's
“P initiates with RT”. Over 1000 seeds (mutation off, as on the grid otherwise):</p>
<table class=r><tr><th>reaction</th><th>smol-react</th><th>products in 1000 seeds</th><th>steps</th><th>final strands</th></tr>""")
for r in T["reactions"]:
    w(f"<tr><td>{r['x']} ⋗ {r['y']}</td><td>{esc(r['smol'])}</td><td>{esc(', '.join(f'{k}: {v}' for k, v in (r['seeds'] or {}).items()))}</td>"
      f"<td>{r['steps']}</td><td>{esc(' , '.join(r['final']))}</td></tr>")
w("""</table>
<ul>
<li>R0, RT and RI each copy themselves every time. R0 copies the parasite every time; RT never does.</li>
<li>RI's template gate leaks: P is copied in 38 of 1000 seeds, against an exact chance of 0.0327 for the test (s/n)ⁿ.</li>
<li>P executing does nothing (it has no code).</li>
<li>As in step 8, RT is hijacked by an untoggled replicator: RT executing with R0 or RI as partner leaves Î in the partner's
copy code, which writes onto RT (final RT of 130 and 138 symbols, no product). RI and R0 copy RT normally.</li>
</ul></section>
<section><h2>2. The 9 reactions: plans, signatures, ZymeTrack</h2>
<p>Each replicator with itself and with the parasite, in both directions (the three P ⋗ X reactions are the other
initiation). Each plan is the traced reaction's: specification ⊑ full signature ⊑ action stage ⊑ the final stage the
checker lowers from it; all 9 check with no issues. Where nothing happens the plan is the specification and a
<code>skip</code>. The signature line adds the Î markers suggested at ZPA Step 9. Diagrams: x-axis position along each
strand, y-axis reaction step (compressed); the black line is Î. Notice that RT ⋗ RT and RT ⋗ P differ only after Î
reaches the partner, and that RI ⋗ P and P ⋗ X have the same (empty) signature, told apart only by where execution ran.</p>""")
for r in T["reactions"]:
    w(f"<h3>{r['x']} ⋗ {r['y']} <span style='font-weight:normal;font-size:0.9rem'>(smol-react: {esc(r['smol'])})</span></h3>")
    w(f"<p>Full signature with Î markers: {' ; '.join(r['with_i_html'])}</p>")
    w(f"<div class=rx><pre class=zp>{zp_html(r['lowered'] or r['plan'])}</pre>"
      f"<figure><img loading=lazy src=\"{r['zt']}\" alt=\"ZymeTrack {r['x']} with {r['y']}\"><figcaption>{r['steps']} steps; "
      f"products: {esc(', '.join(r['products']) or 'none')}.</figcaption></figure></div>")
w("</section></main></body></html>")
open(os.path.join(HERE, "zpa11", "index.html"), "w").write("\n".join(o))
print("done")
