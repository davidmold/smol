#!/usr/bin/env python3
"""ZPA Step 12 (Susan Stepney, 31 Dec 2026; exploratory): builds analyses/zpa12/index.html from data/zpa12_t3.json
and data/zpa12_plan.json.
Usage: zpa11_page.py   (ends with "done")"""
import html, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from zpa9_page import zp_html  # noqa: E402

T = json.load(open(os.path.join(HERE, "data", "zpa12_t3.json")))
PL = json.load(open(os.path.join(HERE, "data", "zpa12_plan.json")))
esc = html.escape
BASE = "https://davidmold.github.io/smol/tango-qa/2026-12-31-zymeplan-analysis-zpa12/"
PROMPT = """ZPA step 12. t3 again

1. Parasites usually evolve from replicators by dropping the copy code.  So the parasite should have the same binding sites as the replicators. 
2. How can this requirement be specificed in a ZymePlan?
3. Design a new set of t3 strings (still without the self-scan),  with the RT (toggle) and RI (no toggle) options, where the parasite has the same binding sites. Give the strings, the plans of each replicator reacting with itself and with the parasite, and the parasite wit the replicator, as before (9 reactions), and the ZymeTrack diagrams."""
o = []
w = o.append
w("""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>ZPA Step 12: t3 with a same-site parasite</title>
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
<h1>Topic 6, Using ZymePlan for analysis, Step ZPA 12: t3 with a parasite that has the replicators' binding site</h1>
<p><b>Asked by</b> Susan Stepney in Susan's analysis thread (Discord), 31 Dec 2026, 17:31 UTC. <b>Status: exploratory</b>
design work; no confirmatory contrast (C1–C4) is involved.</p><h2>Prompt</h2>""")
w(f"<blockquote>Susan Stepney: {esc(PROMPT)}</blockquote>")
w("""<h2>Files</h2><ul>
<li>Data: <a href="zpa12_t3.json">zpa12_t3.json</a> (strands, all 16 ordered pairs in the port and smol-react, 1000-seed
tallies, the 9 traced plans and signatures) and <a href="zpa12_plan.json">zpa12_plan.json</a> (the hand-written plans and
their check results).</li>
<li>Scripts: <a href="zpa12_t3.py">zpa12_t3.py</a> (strands, reactions, traced plans, diagrams), <a href="zpa12_plan.py">zpa12_plan.py</a>
(hand-written plans, checked as frozen and with the proposed F rule), <a href="zpa12_page.py">zpa12_page.py</a> (this page).
They use <code>zpa9_plans.py</code>, <code>zpa9_text.py</code>, <code>zpa8_defence.py</code> and <code>zymeplan_zp15.py</code> in <code>analyses/</code>
of the tango-claude project.</li>
<li>Previous step: <a href="../2026-12-31-zymeplan-analysis-zpa11/">ZPA Step 11</a>.</li>
</ul>
<section><h2>Item 1: why ZPA 11's RI fails against a same-site parasite</h2>
<p>ZPA 11's parasite had two letters of the binding region changed (at places that do not affect binding), and RI's gate
<code>^B?JJTRJY}</code> tested exactly those letters, the partner's first six (WWGEWL). A parasite made by dropping the copy code
keeps them. With P = L <code>}</code> OYHOB, ZPA 11's RI copies P every time (port: 166 steps, product P). Anything in the binding
site is shared by the parasite, so <b>a defence must test the partner's code</b>: it is the only thing the parasite lacks.
RT already does that, implicitly: Î runs the partner's code and only a partner with <code>^A</code> sends it back.</p></section>
<section><h2>Item 3: the strands</h2>
<p>R0 = ORIG and RT are as in ZPA 11. P is now L <code>}</code> OYHOB: the replicators' binding region exactly. RI is new:</p>
<pre class=seq>""")
for k, v in T["mols"].items():
    w(f"{k:3s} ({v['length']}): {esc(v['seq'])}")
w("""</pre><p>RI's code, after L (Î stays on strand 1 throughout; only R̂, Ŵ and F̂ visit the partner):</p>
<pre class=zp>^B^C              R̂ and Ŵ to the partner, both at its start (B.bind = B.start)
FIM Q             marker M1 (letters F, I, M occur nowhere else), and a filler the jump steps over
LOOP: =           copy one symbol in place (Ŵ is at R̂, so the partner is rewritten with itself)
      $ZVS        F̂ to the end of marker M2 (a jump target, Y)
      ?SVZ >A     R̂ sees M1 (complement of SVZ)?  no: go to Y.  yes: fall through
^D>B^D            R̂ back to the partner's start: F̂'s remembered position there is still B.bind
$BLUBO>C$=?>$$BLUBO%}    ORIG's copy-off, without its ^B (R̂ is already on the partner)
MIF Q             marker M2 and a filler
Y:    $SVZ ?>A }  F̂ to M1's end;  R̂ not at the partner's end: go to LOOP;  at the end: stop</pre>
<p>So RI rewrites the partner in place, a symbol at a time, until R̂ sees the marker M1 at the start of the partner's code
(a replicator of its own kind) or reaches the partner's end (anything else). Then it copies the partner, or stops.
The letters F, I, M, S, V, Z appear nowhere else in any strand, so the template test has chance 0 everywhere except on and
just before M1. Every pair binds the same way: score 9.30 at the same positions in all 16 ordered pairs (P(bind) = 0.723).</p>
<p>For smol-react (a PAIRS file):</p><pre class=seq>""")
for k, v in T["mols"].items():
    w(f"R {k} {esc(v['seq'])}")
w(f"""</pre>
<p>The Python port and smol-react (<code>--exact-p1 --final</code>) agree on {T['agree']}/16 ordered pairs (steps, final strands,
products). X ⋗ Y means X executes; with equal binding, smol makes the non-initiator execute, so “RI ⋗ P” is smol-react's
“P initiates with RI”. Over 1000 seeds (mutation off):</p>
<table class=r><tr><th>reaction</th><th>smol-react</th><th>products in 1000 seeds</th><th>steps</th><th>final strands</th></tr>""")
for r in T["reactions"]:
    w(f"<tr><td>{r['x']} ⋗ {r['y']}</td><td>{esc(r['smol'])}</td><td>{esc(', '.join(f'{k}: {v}' for k, v in (r['seeds'] or {}).items()))}</td>"
      f"<td>{r['steps']}</td><td>{esc(' , '.join(r['final']))}</td></tr>")
w("""</table>
<ul>
<li>RT and RI each copy themselves every time and never copy the parasite. RI's gate does not leak: P has none of the
marker's letters, so every test on it has chance exactly 0 (ZPA 11's gate leaked 38/1000).</li>
<li>R0 copies P every time. P executing does nothing.</li>
<li>RI's scan stops at the marker, or one or two symbols before it, where the test sees part of M1. The chances are 0.678,
0.285 and 0.037 (exact chances of the tests, from the port; the copy happens in every case). So in about a third of seeds the
in-place copy ends just short of the code, and the subunit edge B₁ | B₂ moves by one or two symbols. The product is the same.</li>
<li><b>Costs.</b> RI ⋗ RI takes 862 steps against 275 for RT ⋗ RT, and RI ⋗ P takes 575 steps (RT ⋗ P: 21). With mutation on (as on
the grid), the in-place scan is a real <code>=</code> copy, so it can mutate the partner's binding site (about 40 symbols per scan,
all 42 of a parasite).</li>
<li>Other pairs (not among the 9): RI copies only partners that carry M1, so it copies neither R0 nor RT (no product, 1000/1000).
R0 and RT copy RI. As in ZPA 11, RT executing with R0 or RI as partner is hijacked (no product, junk on RT).</li>
</ul></section>
<section><h2>Item 2: saying “same binding site” in ZymePlan</h2>
<p><b>What the current language can say.</b> A plan's strands are parameters, and the only binding facts are per reaction:
<code>req: Y.bind = Y_1.start</code>. Each table entry divides its strands afresh. Nothing ties REP's Y₁ in one entry to PAR's Y₁ in another,
so “P has R's binding site” cannot be stated. (ZymeSpec can already state it with strand structure, as
<code>R_1+R_2 ⋗ P_1+P_2 → … where P_1 = R_1</code>, IDE Step 6 / S8.)</p>
<p><b>Proposal (not adopted; for you to rule on).</b> Let a table declare each molecule's structure, with shared subunit names:</p>
<pre class=zp>table t3
  mol REP = S + C          %-- S: binding site, C: copy code
  mol PAR = S + E          %-- the same S; E is just the end and tag
  req: REP.bind = S.start ; PAR.bind = S.start
  REP ⋗ REP ≜ scan-copy(REP, REP)
  REP ⋗ PAR ≜ scan(REP, PAR)
  PAR ⋗ REP ≜ nothing(PAR, REP)
end</pre>
<ul>
<li>A use instantiates the definition's subunits with the molecule's (Y₁ := S, Y₂ := C or E), so one name S carries one binding site
in every entry. ZymeCode must then emit the same text for S in both molecules.</li>
<li>That gives a check ZymePlan can make: <b>an executing molecule cannot tell two partners apart before it reads where they
differ.</b> The entries REP ⋗ REP and REP ⋗ PAR must take the same steps until R̂ reads past S. Here both start
<code>toggle R ; toggle W ; copy</code> (in place) over S, and they part only where R̂ reaches C or E. A table whose REP ⋗ PAR entry stopped
before reading past S would be unimplementable, and the checker could say so.</li>
</ul>
<p><b>The plans that follow RI's code</b> (<a href="zpa12_plan.py">zpa12_plan.py</a>):</p>""")
w(f"<pre class=zp>{zp_html(PL['plan'])}</pre>")
fz = "; ".join(PL["frozen"]) or "no issues"
am = "; ".join(PL["amended"]) or "no issues"
w(f"""<ul>
<li>ZP15 as frozen: {esc(fz)}. ZymePlan says F̂'s position is unknown on <i>both</i> strands after a copy, so the reset
<code>toggle F ; R -&gt; F</code>, which RI relies on, is rejected.</li>
<li>With the proposed rule, <b>{esc(am)}</b>. The rule: after a copy, F̂ is on strand A at an unknown place (smol's loop
<code>$=?&gt;</code> puts F̂ at Î), and its remembered position on B is kept, remapped if the copy wrote on B. That is what smol does.</li>
<li>The traced plans below check under the frozen rules too, because their final stage reaches B₁.start by searches
(<code>toggle F ; F -&gt; B_1.start ; R -&gt; F</code>). ZymePlan allows that, but a real search cannot end at a strand's first symbol (it sets
F̂ to the end of a match). So the hand-written form is the faithful one.</li>
</ul></section>
<section><h2>Item 3: the 9 reactions: traced plans, signatures, ZymeTrack</h2>
<p>As in ZPA 11: specification ⊑ full signature ⊑ action stage ⊑ the checker's lowered final stage; all 9 check with no issues
(nothing happens: specification ⊑ <code>skip</code>). The signature line adds the Î markers. The in-place scan shows as identity copies:
RI ⋗ RI gives B₁ → B₁¹, so the product's binding site is B₁^{{1,1}}, a second-generation copy. RI ⋗ P gives B → B¹ with no product.
Diagrams: x-axis position along each strand, y-axis reaction step (compressed); the black line is Î.</p>""")
for r in T["reactions"]:
    w(f"<h3>{r['x']} ⋗ {r['y']} <span style='font-weight:normal;font-size:0.9rem'>(smol-react: {esc(r['smol'])})</span></h3>")
    w(f"<p>Full signature with Î markers: {' ; '.join(r['with_i_html'])}</p>")
    w(f"<div class=rx><pre class=zp>{zp_html(r['lowered'] or r['plan'])}</pre>"
      f"<figure><img loading=lazy src=\"{r['zt']}\" alt=\"ZymeTrack {r['x']} with {r['y']}\"><figcaption>{r['steps']} steps; "
      f"products: {esc(', '.join(r['products']) or 'none')}.</figcaption></figure></div>")
w("</section></main></body></html>")
open(os.path.join(HERE, "zpa12", "index.html"), "w").write("\n".join(o))
print("done")
