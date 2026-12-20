"""Page 9: Open checks, and downloads. Runs last in the build, so the downloads list holds every CSV the
other pages wrote (downloads/, read at build time; each file described by its header row)."""
import csv
import html
import os

# (check, status, pending?, detail html, recorded in)
OPEN = [
    ("pi1 analysis with 36 conditions", "done 18 Dec", False,
     "pi1's 28 T1-viable conditions plus the 8 I0 conditions added on 18 Dec (replication through a self-made dimer or "
     "truncation). Rerun with <code>t2b2_pi1_rerun.sh</code> (same v3 code, script md5 unchanged), finished 18 Dec 20:06 UTC; "
     "pages 3–4 show it. The 28-condition outputs stay in git history.",
     "TANGO_PLAN.md, “pi1: the 8 T1-non-viable I0 conditions”"),
    ("P16 and S16 analyses with the conditions added after checking", "running 20 Dec", False,
     "P16 26 + 4 = 30 and S16 28 + 6 = 34 conditions: the T1-non-viable conditions whose arena worlds replicate "
     "(<code>t2b2/nv_P16S16</code>): a self-made dimer helper (F2) or truncation pair (F0) in 8, a screen-passing "
     "<code>^</code> point mutant of the founder in 2 (P16 <code>I0R0W0F2</code>, S16 <code>I0R2W0F2</code>; flagged). "
     "Rerun with <code>t2b2_P16S16_rerun.sh</code> (same v3 code, script md5 unchanged), one founder at a time; the "
     "first runs' outputs are kept on aida as <code>.v26</code> / <code>.v28</code> and in git history.",
     "TANGO_PLAN.md, “P16 and S16: the T1-non-viable survivors”"),
    ("P16 strand use in the standard condition: before 1.5M", "measured 18 Dec", False,
     "P16's founder copies other/act in vitro; its <code>I2R2W2F2</code> survivors copy same/act at 1.5M–2M. Measured from "
     "exec.tsv in all 40 confirmatory worlds: each switches to same/act between 30k and 70k steps (median 50k), and same/act "
     "is ≥ 0.997 of exact copies from 120k on. In every world the top species at 100k has lost the founder's <code>^B</code> "
     "(the toggle that moves R to the partner); in vitro 38 of the 40 copy with R on their own strand (page 7). Not traced: "
     "whether <code>^B</code> is lost in one step.",
     "rmix/p16switch/README.md; page 7"),
    ("simon3", "partial, not rerun", False,
     "Started in batch 2 (all 81 conditions, RND01–10); stopped when aida's disk filled on 15 Dec. {simon_done} of 1,620 "
     "worlds finished, {simon_inc} part-run, the rest not started. Not rerun; shown separately on page 2.",
     "TANGO_PLAN.md, “T2 batch 2: disk full, recovery and second chain”"),
    ("WORLD1 RND23 (orig, standard): R strand in different windows", "unreconciled", False,
     "In the window ending at 2M, the listed executors have R on the active (2,430 copies) or no copy instruction (3,488), "
     "none with R on the passive. The post-hoc note's per-world line, pooled over the three C3 windows, gives 0.88 with R on "
     "the passive. Not resolved.",
     "docs/tango_confirmatory.md, Post-hoc note; rmix/README.md"),
    ("WORLD3 RND13 (orig, standard, extinct at 1,252,205): executor with no copy in vitro", "open", False,
     "Its dominant executor (<code>%=?$%=?D…$$$B^C>B$=?&gt;</code>) makes about 54% of the world's exact copies in the window but "
     "runs no counted <code>=</code> with itself or its partner in smol-react, so its first-pass class is unknown.",
     "rmix/death/README.md"),
    ("Batch 2 sr4: the 14 Dec duplicate claim", "cause unknown", False,
     "A second, failed attempt at batch 0 (status 1, wrote nothing) while batch 0 ran normally; not reproduced in 10 test "
     "launches. The launcher was hardened the same day. The byte check (two batch-0 worlds rerun alone) found every output "
     "SAME, so sr4's batch-0 worlds were not altered.",
     "TANGO_PLAN.md, “T2 batch 2: launch log” and recovery step 7"),
    ("Batch 1: copier attribution with <code>^A</code>", "settled for 1.5M–2M only", False,
     "Batches 1–2 have no exec.tsv, so copies under toggleable I were credited to the active. The t2x remeasurement (71 batch-1 "
     "survivors resumed 1.5M → 2M with EXECLOG) found I mixed in ≤ 0.14 of copies in R0 worlds and the two-family cycles "
     "unchanged. Before 1.5M the executor is not measured.",
     "TANGO_PLAN.md, “Measured executors” (t2x)"),
    ("Batch 2: copier attribution with <code>^A</code>", "partly checked (one condition, confirmatory worlds)", False,
     "Batch 2 also has no exec.tsv, and the t2x remeasurement covered batch 1 only. Every copy under toggleable I is credited "
     "to the active, so a copy made after an executed <code>^A</code> (I moved to the partner) is credited to the wrong "
     "molecule. The share of copies whose active carries <code>^A</code> (late copies of abundant species; carrying "
     "is not executing) is high for P16 other/act: 79 of 241 toggleable-I survivors above 0.05 and 76 above 0.5, including 34 "
     "of its 36 network-regime worlds (mostly <code>I2R0W1F1</code>, <code>I2R0W2F1</code>, <code>I2R0W2F2</code>). Other "
     "batch-2 founders: at most 9 worlds per I–R level above 0.05. So P16's other/act same-species copying, cross-family copying, "
     "copy networks and regimes (page 4) may misattribute copiers. "
     "<b>Check (18 Dec, exploratory)</b> on the 13 confirmatory P16 <code>I2R0W2F2</code> survivors, which have exec.tsv "
     "(three C3 windows, exact copies of abundant species): I was on the active in 0.957 of 858,425 exact copies, on the "
     "partner in 0.036, no copy instruction in 0.006, mixed 0.0004. Actives carrying <code>^A</code> made 0.907 of the copies; "
     "traced in vitro, they execute <code>^A</code> but toggle back, and copy with I on their own strand (0.969 in the "
     "arena), so the rule is right for them. The rule fails in 2 worlds, where I is on the partner (WORLD1 RND19 0.44, by "
     "<code>^A</code> or a <code>&gt;</code> move; WORLD3 RND09 0.24, by a <code>&gt;</code> move, no <code>^A</code>): "
     "there the measured executor raises the same-species share from 0 to 0.44 and 0.24, lowers cross-family copying "
     "(0.14 → 0.09, 0.20 → 0.11) and removes their family cycles. Over the 13: median same-species 0 → 0.008, median "
     "cross-family 0.084 unchanged, worlds with a family cycle 8 → 6. Not checked: <code>I2R0W1F1</code> and "
     "<code>I2R0W2F1</code>, where most of batch 2's <code>^A</code>-carrying worlds are (no exec.tsv), and batch 2's own "
     "seeds and windows. WORLD1 RND12 logged 5,545 exact copies with no copy instruction. In-vitro traces covering 4,355 "
     "of these placed I on the partner. The discrepancy remains unresolved.",
     "t2b2/P16/alive_worlds.tsv.gz (toggle_a_share); rmix/p16exec/README.md"),
    ("Survivors outside the viable sets: P16 and S16", "not checked", False,
     "T1 can miss replication through a self-made helper (as in pi1). P16 has 80 and S16 33 surviving worlds in conditions "
     "outside their viable sets; these have not been checked for it. sr4 and sr4pad have none.",
     "TANGO_PLAN.md, pi1 section, “Caveat for every founder”"),
    ("The R-ordering test of the original plan", "not run", False,
     "docs/two_to_tango.md's primary test (R1 &lt; R0 &lt; R2, one-sided Jonckheere–Terpstra with Holm) has not been run. "
     "The confirmatory contrasts C1–C4 were pre-registered separately (16 Dec).",
     "TANGO_PLAN.md, sr4 v2, item 6; docs/two_to_tango.md §6"),
    ("Simon's self-inspecting self-copier and Hogeweg-paper replicator", "not screened", False,
     "Listed in T1 as to be supplied (they go in <code>designs/</code>).",
     "TANGO_PLAN.md, T1"),
    ("ZERO start option", "for discussion", False,
     "Every pointer at position 0 at binding. Prototyped only in a scratch worktree (not in main); it applies in every "
     "condition including 2222, so it is a chemistry change to discuss with Simon and Susan.",
     "TANGO_PLAN.md, “Minimal modifications of the original seed”"),
]

DESC = {
    "world_fates.csv": "every T2 world (batches 1–2, simon3, confirmatory): fate and step",
    "survival_by_condition.csv": "survival per founder × layout × condition (batches 1–2)",
    "survival_confirmatory.csv": "survival per founder × layout × condition (confirmatory runs)",
    "survival_simon3_partial.csv": "simon3's finished worlds per layout × condition (partial)",
}
GROUPS = [("Survival (page 2)", "survival_"), ("Deaths (page 3)", "deaths_"), ("Survivors (page 4)", "survivors_"),
          ("S&H 2024 measures (page 5)", "sh2024_"), ("Pre-registered tests (page 6)", "tests_"),
          ("Observations (page 7)", "observations_"), ("Every world", "world_fates")]


def simon_counts(B):
    done = inc = 0
    with open(os.path.join(B.HERE, "data", "world_fates.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["founder"] == "simon3":
                if r["status"] in ("alive", "extinct"):
                    done += 1
                elif r["status"] == "incomplete":
                    inc += 1
    return done, inc


def downloads(B):
    files = sorted(f for f in os.listdir(B.DL) if f.endswith(".csv")) if os.path.isdir(B.DL) else []
    used, out = set(), []
    for title, pre in GROUPS + [("Other", "")]:
        fs = [f for f in files if f.startswith(pre) and f not in used]
        if not fs:
            continue
        used.update(fs)
        rows = []
        for f in fs:
            p = os.path.join(B.DL, f)
            with open(p, newline="") as fh:
                rd = csv.reader(fh)
                head = next(rd, [])
                n = sum(1 for _ in rd)
            kb = os.path.getsize(p) / 1024
            d = DESC.get(f, "")
            rows.append(f'<tr><td><a href="downloads/{html.escape(f)}">{html.escape(f)}</a></td>'
                        f'<td class="num">{n:,}</td><td class="num">{kb:,.0f} KB</td>'
                        f'<td class="small">{html.escape(d) + "<br>" if d else ""}<span class="muted">columns: '
                        f'{html.escape(", ".join(head))}</span></td></tr>')
        out.append(f'<h4 style="margin:14px 0 4px">{html.escape(title)}</h4><div class="tablewrap"><table class="data">'
                   f'<thead><tr><th>file</th><th class="num">rows</th><th class="num">size</th><th>contents</th></tr></thead>'
                   f'<tbody>{"".join(rows)}</tbody></table></div>')
    return "".join(out) or '<p class="note">No CSV files yet.</p>', len(files)


def build(B):
    sd, si = simon_counts(B)
    rows = []
    for check, status, pending, detail, where in OPEN:
        badge = B.pend(status) if pending else f'<span class="statustag">{html.escape(status)}</span>'
        rows.append(f"<tr><td><b>{check}</b></td><td>{badge}</td>"
                    f"<td class=\"small\">{detail.format(simon_done=f'{sd:,}', simon_inc=si)}</td>"
                    f"<td class=\"small muted\">{html.escape(where)}</td></tr>")
    dl, nfiles = downloads(B)
    style = """<style>
.statustag { display: inline-block; font-size: 12px; font-weight: 600; border: 1px solid var(--ring); border-radius: 999px;
  padding: 0 9px; color: var(--ink-2); white-space: nowrap; }
</style>"""
    body = f"""{style}
<h2>Open checks and downloads</h2>
<p class="lede">What is still running, not yet measured, unresolved or not run, with where each is recorded; then every
CSV the report offers.</p>
<section class="card">
<h3>Open checks</h3>
<div class="tablewrap"><table class="data">
<thead><tr><th>check</th><th>status</th><th>detail</th><th>recorded in</th></tr></thead>
<tbody>{''.join(rows)}</tbody></table></div>
</section>
<section class="card">
<h3>Downloads</h3>
<p class="note">{nfiles} CSV files, written by <code>build.py</code> from the repo's result files and
<code>data/world_fates.tsv</code>. UTF-8, comma-separated, one header row. Layouts are named
{html.escape(B.LAYOUT_LABEL['W1'])} and {html.escape(B.LAYOUT_LABEL['W3'])}.</p>
{dl}
</section>
"""
    B.page("open.html", "Open checks", body)
