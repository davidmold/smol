"""Page 10: how the experiment was structured (exploratory batches, frozen contrasts, confirmatory runs).

Counts come from the data: worlds from data/world_fates.tsv, decisions from t2c/results/tests.tsv.
Dates and design facts: TANGO_PLAN.md (T2 batch 1, batch 2 launch log), docs/tango_confirmatory.md and its
git history (freeze 3ba4560, amendments 0d8a3cd and 36d552c), t2c/results/launch.txt, docs/tango_long.md.
"""
import collections
import csv
import os

CONTRASTS = [
    ("C1", "Does copying the partner cost survival?",
     "R fixed on the partner (<code>I2R0W2F2</code>) against R fixed on its own strand (<code>I2R1W2F2</code>); "
     "for sr4 also against I fixed on the partner (<code>I0R1W2F2</code>)", "sr4 (2), P16, S16"),
    ("C2", "Do the survivors of those same conditions differ in how much parasitism they carry?",
     "the same four comparisons, survivors only", "sr4 (2), P16, S16"),
    ("C3", "Does fixing copying onto the other strand change who copies whom?",
     "other-strand conditions against the founder's own standard <code>I2R2W2F2</code>: share of self-copying, and "
     "share of copying in mutual (hypercycle) pairs", "orig, sr4, P16, S16 (2 each)"),
    ("C4", "Do founders differ in survival under the same conditions?",
     "orig against sr4, and P16 against S16", "2 founder pairs"),
]


def build(B):
    with open(os.path.join(B.TANGO, "t2c", "results", "tests.tsv")) as fh:
        tests = list(csv.DictReader(fh, delimiter="\t"))
    tally = collections.defaultdict(collections.Counter)
    for t in tests:
        kind = "nt" if "not testable" in t["note"] else "yes" if t["confirmed"] == "yes" else "no"
        tally[t["id"].split("-")[0]][kind] += 1
    tot = sum(tally.values(), collections.Counter())
    assert len(tests) == 18 and (tot["yes"], tot["no"], tot["nt"]) == (11, 4, 3), tot

    n = collections.Counter()
    for x in B.fates():
        n[x["source"], x["founder"]] += 1
    n_conf = sum(v for (s, _f), v in n.items() if s == "t2c")
    n_expl = sum(v for (s, f), v in n.items() if s != "t2c" and f != "simon3")
    assert n_conf == 560 and n_expl == 19440 and n["t2c", "orig"] == 160, (n_conf, n_expl)

    crows = "".join(
        f'<tr><td><b>{k}</b></td><td><b>{q}</b><br><span class="small muted">{how}</span></td><td class="small">{who}</td>'
        f'<td class="num">{sum(tally[k].values())}</td><td class="num">{tally[k]["yes"]}</td>'
        f'<td class="num">{tally[k]["no"]}</td><td class="num">{tally[k]["nt"]}</td></tr>' for k, q, how, who in CONTRASTS)

    body = f"""
<style>
.steps {{ list-style: none; margin: 0 0 18px; padding: 0; display: grid; gap: 12px;
  grid-template-columns: repeat(auto-fit, minmax(240px, 1fr)); }}
.steps li {{ border: 1px solid var(--ring); border-top: 3px solid var(--ring); border-radius: 8px; padding: 12px 14px;
  background: var(--surface); font-size: 14px; }}
.steps li.conf {{ border-top-color: var(--accent); }}
.steps h3 {{ margin: 2px 0 6px; font-size: 15px; }}
.steps p {{ margin: 0 0 6px; }}
.steps .when {{ font-size: 12.5px; color: var(--ink-2); }}
</style>
<h2>Experiment design</h2>
<p class="lede">The experiment has two complementary parts. A broad <b>exploratory</b> part ran every condition to find patterns.
A narrow <b>confirmatory</b> part then tested a short list of comparisons, fixed in writing beforehand, on new worlds.</p>

<ol class="steps">
<li><span class="when">Step 1 · from 14 Dec 2026</span><h3>Explore</h3>
<p>Batches 1 and 2: six founders, all 81 conditions, 20 seeds per layout. {n_expl:,} worlds.</p>
<p>We looked at the results freely and noted patterns.</p></li>
<li class="conf"><span class="when">Step 2 · 16 Dec, before any confirmatory run</span><h3>Write down and freeze</h3>
<p>18 tests went into <code>docs/tango_confirmatory.md</code>: the conditions each compares, the statistic, and what counts as
confirmed.</p></li>
<li class="conf"><span class="when">Step 3 · 16 Dec</span><h3>Run new worlds</h3>
<p>{n_conf} worlds, with seeds the exploratory runs never used: per condition, 40 per layout for orig and 20 for
sr4, P16 and S16.</p></li>
<li class="conf"><span class="when">Step 4 · 16 Dec, after all {n_conf} finished</span><h3>Score</h3>
<p>The frozen analysis ran unchanged: <b>{tot['yes']} confirmed, {tot['no']} not confirmed, {tot['nt']} not testable</b>
(<a href="tests.html">page 6</a>).</p></li>
</ol>

<section class="card">
<h3>Why two parts</h3>
<p class="note">With 81 conditions, several founders and many measures, some differences will look striking by chance. A pattern
can't be tested fairly on the data that suggested it. New worlds give it a chance to fail, and fixing the tests first means we
can't choose the comparison or the statistic after seeing the answer.</p>
<div class="tablewrap"><table class="data">
<thead><tr><th></th><th>Exploratory (batches 1 and 2)</th><th>Confirmatory</th></tr></thead><tbody>
<tr><td><b>Purpose</b></td><td>find patterns; choose what to test</td><td>check a fixed list of comparisons</td></tr>
<tr><td><b>Founders</b></td><td>orig (batch 1); sr4, P16, S16, sr4pad, pi1 (batch 2)</td><td>orig, sr4, P16, S16</td></tr>
<tr><td><b>Conditions</b></td><td>all 81 for every founder</td><td>2 for orig, 4 for sr4, 3 each for P16 and S16</td></tr>
<tr><td><b>Seeds per layout</b></td><td>20, the same 20 for every founder and condition</td>
<td>40 for orig, 20 for the others; new, and different for each founder</td></tr>
<tr><td><b>Worlds</b></td><td>{n_expl:,}</td><td>{n_conf}</td></tr>
<tr><td><b>Analysis chosen</b></td><td>before and after seeing results</td><td>before the runs started</td></tr>
<tr><td><b>What it supports</b></td><td>a description, or an idea to test</td><td>a yes or no on each of the 18 tests</td></tr>
</tbody></table></div>
<p class="note">Everything else was held the same: the two layouts, 2 million steps, the starting block of 121 copies and the
chemistry settings (<a href="index.html">Overview, Runs</a>). orig got more seeds because its worlds often die early, and some
tests need survivors. The partial simon3 set is not counted here.</p>
</section>

<section class="card">
<h3>What was tested</h3>
{B.scope("Pre-registered", "Confirmatory runs", f"{n_conf} worlds, new seeds")}
<div class="tablewrap"><table class="data">
<thead><tr><th></th><th>question and comparison</th><th>founders</th><th class="num">tests</th><th class="num">confirmed</th>
<th class="num">not confirmed</th><th class="num">not testable</th></tr></thead>
<tbody>{crows}
<tr><td></td><td><b>All</b></td><td></td><td class="num"><b>{len(tests)}</b></td><td class="num"><b>{tot['yes']}</b></td>
<td class="num"><b>{tot['no']}</b></td><td class="num"><b>{tot['nt']}</b></td></tr></tbody></table></div>
<ul class="note">
<li><b>Confirmed</b>: the p-value is below 0.05 after correcting for all 18 tests together (Holm). The tests are two-sided, so a
difference in either direction could count.</li>
<li><b>Not confirmed</b>: the test did not reach that threshold. This does not show that there is no difference.</li>
<li><b>Not testable</b>: fewer than 10 survivors on one side. All three are S16, where only 4 of 40 <code>I2R0W2F2</code> worlds
survived.</li>
</ul>
<p class="note"><b>Example.</b> In the exploratory runs, sr4 survived in 31 of 40 worlds with R fixed on the partner and 40 of 40
with R fixed on its own strand. That comparison was frozen as test <code>C1-sr4-a</code>. In the new worlds it was 25 of 40
against 40 of 40: confirmed.</p>
</section>

<section class="card">
<h3>What happened when</h3>
<p class="note">Batch 2 ran one founder at a time, so it overlapped the confirmatory part. When the tests were frozen, only
batch 1 (orig) and sr4 had been analysed. P16's batch 2 worlds were still running, and S16, sr4pad and pi1 had not started.
So the P16 and S16 tests were not suggested by those founders' own arena results.</p>
<div class="tablewrap"><table class="data">
<thead><tr><th>2026, UTC</th><th>event</th></tr></thead><tbody>
<tr><td>14 Dec</td><td>Batch 1 (orig) run and first analysed; batch 2 starts with sr4</td></tr>
<tr><td>15 Dec</td><td>sr4 finished and analysed; P16 started</td></tr>
<tr><td>16 Dec, 03:04</td><td><b>The 18 tests are frozen</b> (commit 3ba4560)</td></tr>
<tr><td>16 Dec, 03:55 and 04:12</td><td>Two dated amendments, both before any confirmatory run: more seeds for orig and an unpaired test
for survivors; then the rule that the corrected p-value alone decides</td></tr>
<tr><td>16 Dec, 04:19–15:51</td><td><b>The {n_conf} confirmatory worlds run</b>, alongside S16's batch 2 worlds</td></tr>
<tr><td>16 Dec, 21:35–22:16</td><td><b>The frozen analysis runs</b></td></tr>
<tr><td>16–18 Dec</td><td>Batch 2 finishes: S16, sr4pad, pi1</td></tr>
</tbody></table></div>
</section>

<section class="card">
<h3>How to read the rest of this report</h3>
<ul class="note">
<li><b>Check the label above each chart.</b> “Pre-registered” marks the 18 tests on page 6. Everything else is “Exploratory”.</li>
<li><b>Using confirmatory worlds does not make a result confirmatory.</b> Many later analyses, such as the Stepney &amp; Hickinbotham
measures (page 5), use those {n_conf} worlds but were not among the 18 tests.</li>
<li><b>Example of an exploratory finding:</b> in 31 of orig's 35 surviving standard worlds, the main copiers copy their partner. This came from
a survey made after the confirmatory results, so it is not one of the 11 confirmed tests
(<a href="observations.html">page 7</a>).</li>
<li><b>A confirmed test covers what it compared:</b> that founder, those conditions, these settings. sr4pad and pi1
were never in the confirmatory runs, so every result for them is exploratory.</li>
</ul>
<p class="note"><b>Next stage.</b> The 105 sr4 worlds still alive at 2 million steps in three conditions have been continued to
10 million, with the question, tests and analysis script frozen beforehand in <code>docs/tango_long.md</code>. The results have
not been analysed yet and are not in this report.</p>
<p class="small muted">Sources: <code>docs/tango_confirmatory.md</code>, <code>docs/tango_long.md</code>,
<code>experiments/tango/TANGO_PLAN.md</code>, <code>experiments/tango/t2c/results/</code>. Terms:
<a href="definitions.html">Definitions</a>.</p>
</section>
"""
    B.page("design.html", "Experiment design", body)
