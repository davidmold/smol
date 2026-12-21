"""Page 6: the pre-registered (confirmatory) tests.

Sources (read-only):
  experiments/tango/t2c/results/tests.tsv    the 18 tests (t2_confirm.py output, frozen)
  experiments/tango/rmix/c3cut_out/effects.txt   C3 sensitivity, cut releases excluded
  docs/tango_confirmatory.md                 spec, amendments 1-2, post-hoc note (summarised below)
"""
import csv
import html
import os
import re

GROUPS = [
    ("C1", "C1: survival by I–R level", "survival at 2M; effect = A − B over the founder's 40 seed blocks (paired); exact McNemar test"),
    ("C2", "C2: late parasitic share by I–R level", "survivors' mean in-vitro “parasitic” share of productive reactions, windows 15–19; "
           "effect = A − B; permutation test within layout"),
    ("C3", "C3: measured self and hypercycle shares, other-strand condition vs the founder's standard",
     "survivors' shares of exact copies from exec.tsv (three 10k windows ending 1.5M, 1.75M, 2M, pooled); effect = A − B; "
     "permutation test within layout"),
    ("C4", "C4: founder differences in survival", "mean of the condition × layout differences in survival rate, first founder − second; "
           "stratified permutation test"),
]

# A and B with their roles, per test (from the spec's tables)
ROLES = {
    "C1-sr4-a": ("sr4", "survival", "I2R0W2F2 (other/act)", "I2R1W2F2 (same/act)"),
    "C1-sr4-b": ("sr4", "survival", "I2R0W2F2 (other/act)", "I0R1W2F2 (other/pas)"),
    "C1-P16-a": ("P16", "survival", "I2R0W2F2 (other/act)", "I2R1W2F2 (same/act)"),
    "C1-S16-a": ("S16", "survival", "I2R0W2F2 (other/act)", "I2R1W2F2 (same/act)"),
    "C2-sr4-a": ("sr4", "late parasitic share", "I2R0W2F2 (other/act)", "I2R1W2F2 (same/act)"),
    "C2-sr4-b": ("sr4", "late parasitic share", "I2R0W2F2 (other/act)", "I0R1W2F2 (other/pas)"),
    "C2-P16-a": ("P16", "late parasitic share", "I2R0W2F2 (other/act)", "I2R1W2F2 (same/act)"),
    "C2-S16-a": ("S16", "late parasitic share", "I2R0W2F2 (other/act)", "I2R1W2F2 (same/act)"),
    "C3-orig-self": ("orig", "measured self share", "I2R0W2F2", "I2R2W2F2 (standard)"),
    "C3-orig-hyper": ("orig", "measured hypercycle share", "I2R0W2F2", "I2R2W2F2 (standard)"),
    "C3-sr4-self": ("sr4", "measured self share", "I2R0W2F2 + I0R1W2F2 (pooled)", "I2R2W2F2 (standard)"),
    "C3-sr4-hyper": ("sr4", "measured hypercycle share", "I2R0W2F2 + I0R1W2F2 (pooled)", "I2R2W2F2 (standard)"),
    "C3-P16-self": ("P16", "measured self share", "I2R0W2F2", "I2R2W2F2 (standard)"),
    "C3-P16-hyper": ("P16", "measured hypercycle share", "I2R0W2F2", "I2R2W2F2 (standard)"),
    "C3-S16-self": ("S16", "measured self share", "I2R0W2F2", "I2R2W2F2 (standard)"),
    "C3-S16-hyper": ("S16", "measured hypercycle share", "I2R0W2F2", "I2R2W2F2 (standard)"),
    "C4-orig-sr4": ("orig vs sr4", "survival", "orig", "sr4 (in I2R0W2F2 and I2R2W2F2)"),
    "C4-P16-S16": ("P16 vs S16", "survival", "P16", "S16 (in I2R0W2F2, I2R1W2F2 and I2R2W2F2)"),
}


def fnum(x):
    return None if x == "" else float(x)


def load_tests(B):
    path = os.path.join(B.TANGO, "t2c", "results", "tests.tsv")
    with open(path) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) == 18, len(rows)
    out = []
    for r in rows:
        founder, endpoint, A, Bc = ROLES[r["id"]]
        testable = "not testable" not in r["note"]
        decision = ("confirmed" if r["confirmed"] == "yes" else "not confirmed") if testable else "not testable"
        if r["confirmed"] == "yes":
            assert float(r["p_holm"]) < 0.05, r["id"]
        else:
            assert float(r["p_holm"]) >= 0.05, r["id"]
        out.append({
            "id": r["id"], "group": r["id"][:2], "founder": founder, "endpoint": endpoint,
            "A": A, "B": Bc, "n": r["n"],
            "effect": float(r["effect"]), "lo": fnum(r["ci_lo"]), "hi": fnum(r["ci_hi"]),
            "p": r["p"], "p_holm": r["p_holm"], "decision": decision, "testable": testable,
            "note": r["note"], "ci_post": False,
        })
    # intervals the frozen run skipped for the not-testable tests, computed afterwards (18 Dec) with
    # the frozen interval code (t2c/untestable_ci/ci_untestable.py; docs/tango_confirmatory.md)
    post = os.path.join(B.TANGO, "t2c", "untestable_ci", "ci_untestable.tsv")
    with open(post) as f:
        prow = {r["id"]: r for r in csv.DictReader((l for l in f if l.strip() != "done"), delimiter="\t")}
    for t in out:
        if t["lo"] is None and t["id"] in prow:
            r = prow[t["id"]]
            assert not t["testable"] and abs(float(r["effect"]) - t["effect"]) < 5e-5, t["id"]
            t["lo"], t["hi"], t["ci_post"] = float(r["ci_lo"]), float(r["ci_hi"]), True
    assert all(t["lo"] is not None for t in out), [t["id"] for t in out if t["lo"] is None]
    return out


def load_c3cut(B):
    path = os.path.join(B.TANGO, "rmix", "c3cut_out", "effects.txt")
    eff, arms = [], []
    with open(path) as f:
        for line in f:
            m = re.match(r"\s+(C3-\S+): ([+-]?[\d.]+) -> ([+-]?[\d.]+)", line)
            if m:
                eff.append((m.group(1), float(m.group(2)), float(m.group(3))))
            m = re.match(r"\s+(\S+)\s+(I\dR\dW\dF\d): n (\d+)\s+self ([\d.]+) -> ([\d.]+)\s+hyper ([\d.]+) -> ([\d.]+)\s+"
                         r"copies (\d+)\s+dropped (\d+) \(([\d.]+)\)", line)
            if m:
                arms.append(m.groups())
    assert len(eff) == 6 and len(arms) == 7, (len(eff), len(arms))
    return eff, arms


def build(B):
    tests = load_tests(B)
    eff, arms = load_c3cut(B)
    by_id = {t["id"]: t for t in tests}
    # the confirmatory effects quoted in effects.txt must equal tests.tsv's
    for tid, old, _new in eff:
        assert abs(by_id[tid]["effect"] - old) < 5e-5, (tid, old, by_id[tid]["effect"])

    def cis(t):
        return "–" if t["lo"] is None else f"[{t['lo']:+.3f}, {t['hi']:+.3f}]" + (" †" if t["ci_post"] else "")

    B.write_csv("tests_confirmatory.csv",
                ["id", "founder", "endpoint", "A", "B", "n", "effect_A_minus_B", "ci95_lo", "ci95_hi", "p", "p_holm",
                 "decision", "note", "ci_source"],
                [[t["id"], t["founder"], t["endpoint"], t["A"], t["B"], t["n"], f"{t['effect']:.4f}",
                  "" if t["lo"] is None else f"{t['lo']:.4f}", "" if t["hi"] is None else f"{t['hi']:.4f}",
                  t["p"], t["p_holm"], t["decision"], t["note"],
                  "computed after the frozen run (18 Dec 2026)" if t["ci_post"] else "frozen run"] for t in tests])
    B.write_csv("tests_c3_sensitivity_cut_releases.csv",
                ["test", "effect_with_cut_releases", "effect_without"],
                [[a, f"{b:+.4f}", f"{c:+.4f}"] for a, b, c in eff])
    B.write_csv("tests_c3_sensitivity_arms.csv",
                ["founder", "condition", "survivors_with_value", "self_old", "self_new", "hyper_old", "hyper_new",
                 "copies", "dropped", "dropped_share"],
                [list(a) for a in arms])

    def dec(t):
        icon = {"confirmed": "✓", "not confirmed": "–", "not testable": "○"}[t["decision"]]
        return f'<span class="dec">{icon} {t["decision"]}</span>'

    trows = []
    for g, title, _ in GROUPS:
        trows.append(f'<tr class="grp"><td colspan="10"><b>{html.escape(title)}</b></td></tr>')
        for t in tests:
            if t["group"] != g:
                continue
            p = "–" if not t["testable"] else t["p"]
            ph = "–" if not t["testable"] else t["p_holm"]
            trows.append(
                f'<tr><td><code>{t["id"]}</code></td><td>{html.escape(t["founder"])}</td>'
                f'<td>{html.escape(t["A"])}</td><td>{html.escape(t["B"])}</td>'
                f'<td class="small">{html.escape(t["n"])}</td>'
                f'<td class="num">{t["effect"]:+.4f}</td><td class="num">{cis(t)}</td>'
                f'<td class="num">{p}</td><td class="num">{ph}</td><td>{dec(t)}</td></tr>')

    n_conf = sum(t["decision"] == "confirmed" for t in tests)
    n_nt = sum(t["decision"] == "not testable" for t in tests)
    n_no = 18 - n_conf - n_nt

    effrows = "".join(
        f'<tr><td><code>{a}</code></td><td class="num">{b:+.4f}</td><td class="num">{c:+.4f}</td>'
        f'<td class="num">{c - b:+.4f}</td></tr>' for a, b, c in eff)
    armrows = "".join(
        f'<tr><td>{a[0]}</td><td><code>{a[1]}</code></td><td class="num">{a[2]}</td>'
        f'<td class="num">{float(a[3]):.4f} → {float(a[4]):.4f}</td><td class="num">{float(a[5]):.4f} → {float(a[6]):.4f}</td>'
        f'<td class="num">{int(a[7]):,}</td><td class="num">{int(a[8]):,} ({100 * float(a[9]):.2f}%)</td></tr>' for a in arms)

    body = f"""
<style>
tr.grp td {{ background: var(--page); padding-top: 10px; }}
.dec {{ white-space: nowrap; }}
.forest .lbl {{ font-size: 12px; fill: var(--ink); }}
.forest .grpt {{ font-size: 12.5px; font-weight: 650; fill: var(--ink); }}
.forest .dect {{ font-size: 12px; fill: var(--ink-2); }}
</style>
<h2>Pre-registered tests</h2>
<p class="lede">The 18 confirmatory tests (contrasts C1–C4) fixed in <code>docs/tango_confirmatory.md</code> on 16 Dec 2026 before the
confirmatory runs, computed on those runs only (560 worlds, fresh seeds; page 2). Every other analysis in this report is exploratory
(why, and how the two parts fit together: <a href="design.html">Experiment design</a>, page 10).
Of 18 pre-registered contrasts, {n_conf} met the specified Holm-adjusted significance criterion, {n_no} did not, and {n_nt} had
insufficient survivors for testing.</p>

<section class="card">
<h3>Decision rule</h3>
{B.scope("Pre-registered", "Confirmatory runs", "560 worlds, fresh seeds", "C1, C4: all worlds; C2, C3: survivors with a measurement")}
<p class="note">Holm correction across all 18 tests at family-wise α = 0.05. A test is <b>confirmed</b> if and only if its
Holm-adjusted p is &lt; 0.05 (amendment 2): the exact McNemar p for C1, the permutation p for C2–C4. The 95% interval
(resampling whole seed blocks within founder and layout, 10,000 resamples) is reported as the effect's uncertainty and does
not decide a test. A C2 or C3 contrast with fewer than 10 survivors in either group is <b>not testable</b> and enters Holm with p = 1
(amendment 1). Under this rule <code>C4-P16-S16</code>, whose interval excludes 0, has Holm p 0.187 and is not confirmed.
The labels “confirmed” and “not confirmed” on this page mean only that a test did or did not meet this pre-registered
criterion.</p>
</section>

<section class="card">
<h3>Effects and 95% intervals</h3>
{B.scope("Pre-registered", "Confirmatory runs", "560 worlds; measurements available across all conditions: C2 351 survivors (late parasitic share), C3 365 (measured executor share); each contrast uses its own subset (n in the table)", "C2, C3: 1.5M–2M steps")}
<p class="note">Every effect is a difference of shares, A − B, on one scale (−1 to +1). Not-testable tests have a hollow marker;
their intervals (dashed, †) were computed after the frozen run with the frozen interval code, because the pre-registration
reports intervals for all 18 tests. They rest on 4 survivors in group A and decide nothing. The decision is the label at the right.</p>
<div class="chart forest" id="forest"></div>
<div id="forest-table"></div>
</section>

<section class="card">
<h3>All 18 tests</h3>
{B.scope("Pre-registered", "Confirmatory runs", "560 worlds, fresh seeds")}
<div class="tablewrap"><table class="data">
<thead><tr><th>test</th><th>founder</th><th>A</th><th>B</th><th>n</th><th class="num">effect A − B</th><th class="num">95% interval</th>
<th class="num">p</th><th class="num">Holm p</th><th>decision</th></tr></thead>
<tbody>{''.join(trows)}</tbody></table></div>
<p class="note">p and Holm p of the not-testable tests are recorded as 1 in <code>tests.tsv</code> (shown as –).
† Interval computed after the frozen run (18 Dec), not part of <code>tests.tsv</code>: the frozen script stops before the bootstrap
when a group has fewer than 10 survivors. Same code, blocks and seed; run on <code>C2-sr4-a</code> it reproduces the frozen interval
exactly (<code>experiments/tango/t2c/untestable_ci/</code>).
Survivors' executors were all measured from exec.tsv (orig 45, sr4 145, P16 93, S16 84 survivors; none from the
starting-side fallback).</p>
<details class="tableview"><summary>Endpoints and tests by contrast</summary>
<table class="data"><tbody>{''.join(f'<tr><td><b>{g}</b></td><td>{html.escape(d)}</td></tr>' for g, _t, d in GROUPS)}</tbody></table>
<p class="note">C3: for the original and P16 the founder's standard <code>I2R2W2F2</code> is itself other/act by the in-vitro map, so
there C3 contrasts R fixed on the partner with R toggleable. C4 conditions: those viable for both founders.</p>
</details>
</section>

<section class="card">
<h3>Amendments and notes (dated)</h3>
<table class="data"><tbody>
<tr><td style="white-space:nowrap"><b>Amendment 1</b><br><span class="small muted">16 Dec, before any run</span></td><td class="small">
W2F2 kept as every founder's representative condition. C2 and C3 use an unpaired permutation test stratified by layout (intervals still
from seed blocks); C1 keeps the exact McNemar test on seed blocks. The original gets 40 seeds per layout. “Not testable” for C2/C3:
fewer than 10 survivors in either group, entering Holm with p = 1.</td></tr>
<tr><td style="white-space:nowrap"><b>Amendment 2</b><br><span class="small muted">16 Dec, before the confirmatory runs started</span></td><td class="small">
A decision rests on the Holm-adjusted p alone; the block-bootstrap interval never decides a test. Reason given: on the earlier batch-2
data (exploratory), C3-sr4-hyper had permutation p 0.29 (Holm 1) and an interval [0.0004, 0.0125] excluding 0.</td></tr>
<tr><td style="white-space:nowrap"><b>Frozen analysis</b><br><span class="small muted">16 Dec, 21:35–22:16 UTC</span></td><td class="small">
Run unchanged from frozen copies: <code>t2_confirm.py</code> md5 ac787951…, <code>t2_analysis.py</code> 8e94df6, <code>net_family.py</code>
3d696e0, checked by md5. All 560 worlds ran with status 0; three mixed-founder batches failed at load and were rerun by founder.</td></tr>
<tr><td style="white-space:nowrap"><b>Post-hoc note</b><br><span class="small muted">16 Dec, after the results; not an amendment</span></td><td class="small">
Changes no test, endpoint or decision. The I–R level of the standard condition was measured in the arena (exact copies of abundant
species in the three C3 windows, from exec.tsv):
<ul style="margin:4px 0;padding-left:18px">
<li><b>P16</b> <code>I2R2W2F2</code> survivors copy same/act (0.999 of 2,917,399 exact copies; every world ≥ 0.989), where the founder's
in-vitro level is other/act. For P16, C3 therefore compares an other/act condition with a standard whose survivors copy same/act.</li>
<li><b>Original</b> <code>I2R2W2F2</code> survivors: exec.tsv codes R as mixed in 0.846 of 2,530,742 copies (pure other/act 0.072).
exec.tsv's R code records every strand R visited, not where the product was read. Traced in vitro (rmix probe), R first passes over
the active, rewriting each symbol in place, then <code>^B</code> moves R to the passive and every product symbol is read from the passive.</li>
<li><b>rmix survey</b> of all 35 original standard survivors (17 Dec): 31 mainly copy their partner, 3 mainly copy themselves
(WORLD1 RND23, RND29, RND33), WORLD3 RND31 has no copiers (all its listed exact copies are cut releases). Unreconciled: WORLD1 RND23's
executors in the window ending at 2M have no R on the passive, while its value pooled over the three C3 windows is 0.88 R on the passive.</li>
<li><b>Cut releases</b>: the analysis rule counts as an exact copy any placed product equal to the molecule on R's strand, including a
piece of a reactant cut loose without being written. Those with no copy instruction were already left out; the rest are checked below.</li>
</ul></td></tr>
<tr><td style="white-space:nowrap"><b>Intervals for not-testable tests</b><br><span class="small muted">18 Dec, after the results; not an amendment</span></td><td class="small">
The pre-registration reports intervals for all 18 tests, but the frozen script skipped them for the three not-testable tests.
They were computed afterwards with the frozen interval code (marked † above): <code>C2-S16-a</code> [0.067, 0.151],
<code>C3-S16-self</code> [−0.831, −0.458], <code>C3-S16-hyper</code> [0.000, 0.243]. No decision changes.</td></tr>
</tbody></table>
</section>

<section class="card">
<h3>Sensitivity check: C3 without cut releases</h3>
{B.scope("Exploratory", "Confirmatory runs", "orig, sr4, P16", "203 survivors", "C3 windows")}
<p class="note">Exploratory, 17 Dec, after the results; changes no test or decision (<code>experiments/tango/rmix/</code>, “C3 sensitivity”).
The C3 endpoints recomputed for orig, sr4 and P16 (203 survivors) with every (condition, active, passive, product) combination dropped
that smol-react (seeds 1–3) shows as a cut release on every seed that made it. With nothing dropped the code reproduces
<code>worlds.tsv</code> in all 203 worlds. Dropped: 128,310 of 17.9M copies (0.7%). S16's C3 tests are not testable and were not recomputed.</p>
<div class="cols">
<div><table class="data"><thead><tr><th>test</th><th class="num">with cut releases</th><th class="num">without</th><th class="num">change</th></tr></thead>
<tbody>{effrows}</tbody></table></div>
<div><table class="data"><thead><tr><th>founder</th><th>condition</th><th class="num">survivors</th><th class="num">self, old → new</th>
<th class="num">hypercycle, old → new</th><th class="num">copies</th><th class="num">dropped</th></tr></thead><tbody>{armrows}</tbody></table></div>
</div>
</section>

<section class="card">
<h3>Downloads</h3>
<p class="dl"><a href="downloads/tests_confirmatory.csv">tests_confirmatory.csv</a>
<a href="downloads/tests_c3_sensitivity_cut_releases.csv">tests_c3_sensitivity_cut_releases.csv</a>
<a href="downloads/tests_c3_sensitivity_arms.csv">tests_c3_sensitivity_arms.csv</a></p>
</section>
"""
    with open(os.path.join(B.HERE, "assets", "p6.js")) as f:
        script = f.read()
    groups = [{"k": g, "title": t} for g, t, _ in GROUPS]
    B.page("tests.html", "Pre-registered tests", body, {"tests": tests, "groups": groups}, script)
