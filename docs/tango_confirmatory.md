# Two to Tango: confirmatory contrasts (frozen 16 Dec 2026, before any new run)

David asked for this on 16 Dec 2026, after the v3 analyses and the EXECLOG remeasurement. It fixes
the primary contrasts, their endpoints, tests, effect sizes and multiplicity correction before the
confirmatory runs exist. **Only the contrasts C1–C4 below are confirmatory.** Every other analysis
of the T2 runs is **exploratory**. That includes all of batch 1, batch 2 (sr4, P16, S16, padsr4,
pi1) and the t2x remeasurement, and any further analysis of the new runs: novelty, regimes, booms,
onset and net_track, in-vitro hypercycle classes, per-condition tests, layout effects, I-mixed and
`---` shares.

The earlier data may guide the design (below) but are not pooled with the new runs. If anything
here changes before the runs finish, the change is dated in this file and committed before the
data are looked at. After that, deviations are reported as deviations.

## Amendment 1 (16 Dec 2026, David, before any run)

- **Representatives:** W2F2 is kept for every founder. The original's other/act representative is
  not swapped to I2R0W1F1: that would change W and F as well, and would be chosen from batch-1
  results.
- **C2 and C3** use an unpaired permutation test stratified by layout: the survivors of each
  condition are compared directly. The 95% intervals still come from resampling whole seed blocks.
  Pairing is not needed for survivor composition, and requiring it makes low-survival founders
  untestable. C1 keeps the exact McNemar test on seed blocks.
- **The original gets 40 seeds per layout** for its two conditions (RANDSEED = 100003 + 1001·k,
  k = 0..39). Its worlds die early, so the cost is small.
- **"Not testable" for C2/C3** now means fewer than 10 survivors in either arm. Such a contrast
  enters Holm with p = 1.

The text below incorporates this amendment.

## Amendment 2 (16 Dec 2026, David, before any confirmatory run had started)

- **A test's decision rests on its Holm-adjusted p alone.** That p is the permutation p for C2, C3
  and C4, and the exact McNemar p for C1. A test is "confirmed" if and only if that adjusted p is
  < 0.05.
- **The block-bootstrap 95% interval is the effect size's uncertainty only.** It is always reported
  but never decides a test. An interval that excludes 0 does not confirm a contrast, and one that
  includes 0 does not overturn a confirmed one.
- **Reason:** on the earlier arms' data (`experiments/tango/t2c_test/`, exploratory), C3-sr4-hyper
  had permutation p 0.29 (Holm 1) but a bootstrap interval of [0.0004, 0.0125], which excludes 0.
  The two methods answer different questions:
  - the permutation test asks whether the survivors' labels are exchangeable within layouts;
  - the interval resamples seed blocks.

  They can disagree on a small, skewed effect, so only one of them may decide.
- t2_confirm.py already decides this way (column `confirmed` = Holm p < 0.05). The code is unchanged.

## Post-hoc note (16 Dec 2026, written after the confirmatory results; not an amendment)

**This note was written after the results were known.** It changes no test, endpoint or decision.
*Corrected 16 Dec 2026 after the rmix probe (`experiments/tango/rmix/`): the first version read the
original's "R mixed" as R changing strand mid-copy; the trace shows its products are read from the
passive only (below).*

The C3 note below calls the standard condition I2R2W2F2 other/act for the original and P16. That
label comes from the in-vitro map of the founder molecules (`irmap_<founder>.tsv`). It was measured
in the arena: placed exact copies of each point's abundant species in the three C3 windows (10k
steps ending at 1.5M, 1.75M and 2M), from exec.tsv, read-only from `~/gpuruns/tango/t2c` with the
frozen scripts. Copies with I mixed or none are kept.

- **P16:** the standard survivors copy **same/act**: 0.999 of exact copies, and every world ≥ 0.989.
- **Original:** exec.tsv codes R as mixed in most of the standard survivors' copies (0.846; pure
  other/act 0.072). The rmix probe (`experiments/tango/rmix/`) shows what that means
  in the worlds it traced: R first reads the active only to walk W to the active's end (each `=` rewrites the same
  symbol in place), then `^B` moves R to the passive, and every product symbol is read from the
  passive. So the original's standard survivors effectively copy **other/act**.

The C3 tests use measured self and hypercycle shares, so their results are unchanged. The C3
description below is right for the original. Only P16 differs: for P16, C3 compares an other/act arm
with a standard whose survivors copy same/act.

Evidence for the original (rmix probe): the dominant executors at 2M of three survivors with R mixed
in ≥ 0.99 of copies (WORLD1 RND17, WORLD3 RND19, WORLD3 RND32), traced in vitro with a copy of
themselves under POINTERS 2222, each switch R once (act → pas, at their `^B`) and never back, and
release a product read entirely from the passive. In the arena (window ending at 2M), their R-mixed
copies with a different partner equalled the passive 3547, 1970 and 1792 times, and the active
never.

All 35 standard survivors (rmix survey, 17 Dec 2026, `experiments/tango/rmix/README.md`):
- Method: in each world, the executors that together made ≥ 50% of the exact copies in the window
  ending at 2M (at most 40 per world; 5 worlds stop at the cap with 0.27–0.38 covered). Each was
  traced in vitro with itself (POINTERS 2222, mutation off, seeds 1–3), and with its most frequent
  partner when that is another species.
- Deviation: copies with I mixed or no copy instruction were attributed to the active, where
  net_family gives no executor.
- Result: **31 of the 35 survivors mainly copy their partner** (passive). **3 mainly copy
  themselves:** WORLD1 RND23, RND29 and RND33. **WORLD3 RND31 has no copiers**: all its listed
  exact copies are cut releases.
- The arena agrees with the traces: partner-copiers' copies with a different-species partner
  equalled the passive 291,924 times and the active 235 times; self-copiers', the active only.
- **Unreconciled:** in the window ending at 2M, WORLD1 RND23's listed executors have R on the
  active (2,430 copies) or no copy instruction (3,488), and none has R on the passive. The per-world
  line below gives this world 0.88 with R on the passive, pooled over the three C3 windows. The
  difference has not been resolved.

Cut releases: the analysis rule (net_family.copy_rows) counts as an exact copy any placed product
equal to the molecule on R's strand, even when the product was never written in the reaction. Such
a product is a piece of a reactant cut loose, e.g. a dimer's half, or the whole active cut at 0. The
rmix probe calls these cut releases. measured_shares already leaves out those with no copy
instruction (no executor). An exploratory check excluding the rest (rmix README, "C3 sensitivity")
dropped 0.7% of the C3 copies and moved no C3 effect by more than 0.002.

Note on exec.tsv: its R code records every strand R visited during the reaction, not where the
product was read. "m" (mixed) here therefore does not mean a product assembled from both strands.

| I2R2W2F2 survivors | exact copies | R a / p / m | I a / p / m / – | main I–R levels |
|---|---|---|---|---|
| P16, 40 worlds | 2,917,399 | 0.999 / 0.001 / 0.000 | 0.999 / 0.001 / 0.000 / 0.000 | same/act 0.999 |
| original, 35 worlds | 2,530,742 | 0.054 / 0.072 / 0.846 | 0.855 / 0.000 / 0.117 / 0.029 | I a + R mixed 0.729; I and R mixed 0.116; other/act 0.072 |
| S16 (reference), 40 worlds | 2,610,980 | 0.999 / 0.000 / 0.001 | 0.999 / 0.000 / 0.001 / 0.000 | same/act 0.999 |

Codes: a = the active's strand, p = the passive's, m = visited both strands during the reaction,
– = no copy instruction ran. For the original, R mixed means an in-place pass on the active followed by
copying from the passive (traced; see above), so the product is read from the passive.
Shares are weighted by copies.

Per world:
- **P16:** all 40 worlds ≥ 0.989 same/act. The largest departures are same/pas 0.011 (WORLD3
  RND06) and no copy instruction 0.010 (WORLD3 RND15).
- **Original:** R is mixed in most copies in 30 of the 35 survivors (≥ 0.99 in 17). I is also
  mixed in some, up to 0.86 (WORLD1 RND22). R on the passive throughout (coded other/act) mostly in WORLD1 RND23 (0.88), partly in
  RND35 (0.44) and RND19 (0.35). Same/act in WORLD1 RND29 (1.00). WORLD3 RND31 has no eligible
  copies (its missing C3 value).

## Intervals for the not-testable tests (18 Dec 2026, computed after the frozen run; not an amendment)

Amendment 2 and "Multiplicity" say intervals are reported for all 18 tests. The frozen
`t2_confirm.py` returns before the bootstrap when a C2/C3 arm has fewer than 10 survivors, so the
three not-testable tests had no interval in `t2c/results/tests.tsv`. They were computed afterwards
by `experiments/tango/t2c/untestable_ci/ci_untestable.py`. That script imports the frozen script
unchanged and runs the interval code `t_surv` would have run past the gate (same blocks, redraw
rule, 10,000 resamples, default_rng(20261216)). Run on C2-sr4-a, it reproduces the frozen interval
exactly. Decisions are unchanged: these tests stay not testable, with p = 1 in Holm.

| test | survivors with a value (A, B) | effect A − B | 95% interval |
|---|---|---|---|
| C2-S16-a | 4, 36 | +0.1088 | [0.0665, 0.1505] |
| C3-S16-self | 4, 40 | −0.6446 | [−0.8313, −0.4578] |
| C3-S16-hyper | 4, 40 | +0.1217 | [0.0000, 0.2434] |

With 4 survivors in arm A, these intervals rest on very few worlds.

## Terminology note (20 Dec 2026; cosmetic, not an amendment)

This document's text is left as frozen. It changes no test, endpoint or decision. Elsewhere in the
Tango documents the word "arm" has been replaced, and in this document it has two meanings:
- **one side (A or B) of a contrast**, i.e. the survivors of one founder's condition, as in "fewer
  than 10 survivors in either arm", "arm A" and "an other/act arm". Elsewhere this is now
  **group** or **condition**;
- **one founder's set of exploratory batch-2 runs**, as in "the earlier arms' data" and "the chain's
  P16 arm". Elsewhere this is now **founder** or **founder set**.

## Founders and their I–R levels

The four founders are original, sr4, P16 and S16, with the sequences and plain start of the T2 arms
(TANGO_PLAN.md). The I–R level of each condition comes from that founder's in-vitro map,
`experiments/tango/irmap/irmap_<founder>.tsv` (orig, sr4, P16, S16). Levels:

- same/act: same strand, active's code;
- other/act: other strand, active's code;
- other/pas: other strand, passive's code;
- same/pas: same strand, passive's code.

Viable conditions (T1 rule / the arms' viable lists), by level:

| founder | same/act | other/act | other/pas | same/pas |
|---|---|---|---|---|
| original (16 viable) | none | all 16 (I1/I2, R0/R2, W1/W2, F1/F2) | none | none |
| sr4 (36) | 16 (I1/I2 R1/R2) | 8 (I1/I2 R0) | 8 (I0 R1/R2) | 4 (I0R0) |
| P16 (26) | 8 (I1/I2 R1) | 16 (I1/I2 R0 and R2, incl. I2R2W2F2) | none | 2 |
| S16 (28) | 16 (I1/I2 R1/R2, incl. I2R2W2F2) | 8 (I1/I2 R0) | none | 4 |

The standard condition is I2R2W2F2 for every founder. It is other/act for original and P16, and
same/act for sr4 and S16.

## Design of the confirmatory runs

Each contrast uses one representative condition per I–R level. The representative is W2F2, the
condition that fixes only the pointer that sets the level:

| role | condition | original | sr4 | P16 | S16 |
|---|---|---|---|---|---|
| other/act (R fixed on the partner) | I2R0W2F2 | other/act | other/act | other/act | other/act |
| same/act (R fixed on own strand) | I2R1W2F2 | not viable | same/act | same/act | same/act |
| other/pas (I fixed on the partner) | I0R1W2F2 | not viable | other/pas | not viable | not viable |
| standard | I2R2W2F2 | other/act | same/act | other/act | same/act |

- **I2R0W2F2 vs I2R1W2F2** differ only in R's side: partner vs own.
- **I0R1W2F2** mirrors I2R0W2F2: I on the partner and R on the own strand, against I on the own
  strand and R on the partner.
- **Runs:**
  - Conditions: original 2 (I2R0W2F2, I2R2W2F2); sr4 4 (all four); P16 3 and S16 3 (I2R0W2F2,
    I2R1W2F2, I2R2W2F2). That is 12 conditions.
  - Each condition runs in both T2 layouts, WORLD1 (box 125 x 100) and WORLD3 (slot 250 x 50),
    with 20 seeds per layout (40 for the original; amendment 1): 40 worlds per condition (80 for
    the original's two) and 560 worlds in all (corrected from 520 on 16 Dec,
    an arithmetic slip, before any run).
  - Settings: 2M steps, PHASED 1, the T2 base configs and plain start, **EXECLOG 1, GZIPLOGS 1**.
- **Seeds: fresh, and distinct per founder.**
  - RANDSEED = B + 1001·k for k = 0..19 (k = 0..39 for the original), with B = 100003
    (original), 200003 (sr4), 300003 (P16) and 400003 (S16). The original's 40 seeds end at 139042,
    below sr4's list.
  - None of these seeds has been used before; T2 used 18018 + 1001·k.
  - Within a founder, every condition and both layouts use the same seeds.
- **Seed block:** (founder, layout, seed), i.e. the founder's 2–4 conditions run with that seed in
  that layout. Each founder has 40 blocks (the original 80). C1 compares conditions within blocks
  (matched). C2/C3 compare survivors unpaired, with blocks resampled for the intervals. Founders
  are independent samples.
- **Build:** smol-gpu from the EXECLOG commit adeec4b (`~/smol-execlog` on aida; its md5 is recorded
  in the launch log). Pre-run gate: EXECLOG 1 + GZIPLOGS 1 for 200k steps on 2 conditions. The
  decompressed exec.tsv and copies.tsv must equal those of the same runs with GZIPLOGS 0, and
  CPU must equal GPU. The EXECLOG gates were run without GZIPLOGS.
- **No exclusions:**
  - Every world counts. Duplicates are flagged only.
  - A crashed world is resumed from its last checkpoint (exact), never dropped.

## Endpoints

- **Survival:** the world has ≥ 1 molecule at step 2,000,000 (popdy001.dat).
- **Late parasitic share** (survivors):
  - the mean over windows 15–19 (the last 10k steps of each 100k window from 1.5M to 2M) of the
    in-vitro "parasitic" class share of productive reactions;
  - as defined in t2_analysis.py, v3 code at commit 8e94df6: smol-react, NSEED 5, the 2021 class
    definitions, shares over classified products.
- **Measured self-replication share and hypercycle share** (survivors, from exec.tsv):
  - Events: placed products of abundant species in the three 10k windows ending at 1.5M, 1.75M
    and 2M (net_family's points; abundant = ≥ 1% and ≥ 20 molecules at the point).
  - Each product must be an exact copy (equal to the molecule on R's strand) and have a measured
    executor (I = a or p, the molecule on I's strand).
  - **Self share:** the share of those copies whose executor's species is the product's species.
  - **Hypercycle share:** the share made by an abundant executor of another family F, where F and
    the product's family G have edges both ways in that point's family graph. Families are single
    linkage at 0.25; an edge needs ≥ 5% of the exact copies of the family's abundant species
    (net_family.py, commit 3d696e0).
  - The three windows are pooled.

## Contrasts, tests and effect sizes

Common rules:

- **Bootstrap intervals:** resample whole seed blocks with replacement within each founder and
  layout (20 blocks per layout, the original 40), 10,000 resamples, 95% percentile interval, numpy
  default_rng(20261216). A resample in which an arm has no survivor in a layout is redrawn.
- **Survivor endpoints (C2, C3; amendment 1):** unpaired, stratified by layout.
  - Statistic: the difference in survivor means, A − B, in each layout. These are averaged over
    the two layouts, weighted by the layout's total survivors in A and B.
  - Test: two-sided, permuting the A/B labels among the survivors within each layout (100,000
    permutations, seed 20261216). Effect: that statistic, in share points.
  - With fewer than 10 survivors in either arm (both layouts together), the contrast is "not
    testable". It enters the Holm family with p = 1 and is reported as such.

**C1: survival by I–R level** (4 tests). Endpoint: survival. Test: exact McNemar on the seed
blocks (two-sided binomial on the discordant blocks). Effect: survival difference, A − B (paired,
over the founder's 40 blocks).

| id | founder | A | B |
|---|---|---|---|
| C1-sr4-a | sr4 | I2R0W2F2 (other/act) | I2R1W2F2 (same/act) |
| C1-sr4-b | sr4 | I2R0W2F2 (other/act) | I0R1W2F2 (other/pas) |
| C1-P16-a | P16 | I2R0W2F2 (other/act) | I2R1W2F2 (same/act) |
| C1-S16-a | S16 | I2R0W2F2 (other/act) | I2R1W2F2 (same/act) |

The original has neither a same/act nor an other/pas viable condition, so no C1 test is possible.
P16 and S16 have no viable other/pas condition.

**C2: late parasitic share by I–R level** (4 tests). The same four contrasts on the late
parasitic share of survivors (survivor rule above).

**C3: self-replication and hypercycle shares, other-strand vs the founder's standard** (8 tests: 4
founders x 2 endpoints). A = the founder's other-strand representatives, B = I2R2W2F2.

- original: A = I2R0W2F2;
- sr4: A = I2R0W2F2 and I0R1W2F2;
- P16: A = I2R0W2F2;
- S16: A = I2R0W2F2.

For sr4, A's survivors are those of both representatives, pooled. Endpoints are the measured self
share (C3-<founder>-self) and the measured hypercycle share (C3-<founder>-hyper), with the survivor
rule above.

Note: for the original and P16 the standard is itself other/act, so there C3 contrasts fixing R on
the partner with leaving R toggleable, not other strand with same strand. For sr4 and S16 it
contrasts other strand with same strand.

**C4: founder differences in survival** (2 tests):

| id | founders | conditions (viable for both) |
|---|---|---|
| C4-orig-sr4 | original vs sr4 | I2R0W2F2, I2R2W2F2 |
| C4-P16-S16 | P16 vs S16 | I2R0W2F2, I2R1W2F2, I2R2W2F2 (incl. the standard) |

- Test: a stratified permutation test. Strata = condition x layout. Founder labels are permuted
  within each stratum (100,000 permutations, seed 20261216). The statistic is the pooled survival
  difference: first founder minus second, the unweighted mean of the stratum differences in survival
  rate. Each stratum's difference is a rate difference, so the original's 40 seeds per layout and
  sr4's 20 count equally.
- Effect: that difference, with a bootstrap interval from resampling seed blocks independently
  within each founder.

**Multiplicity:** Holm across all 18 tests (C1 4, C2 4, C3 8, C4 2) at family-wise α = 0.05. Both
raw and Holm-adjusted p are reported. A contrast is "confirmed" only if its Holm-adjusted p is
< 0.05. Effect sizes and intervals are reported for all 18, whatever the test result.

## Analysis code

`experiments/tango/t2_confirm.py` will be written from this file. It reuses t2_analysis.py (v3,
8e94df6) for the parasitic share and net_family.py (3d696e0) for families and edges. It will be
tested on the earlier arms' data (exploratory only), committed, and its md5 recorded here before
the confirmatory runs finish. Its output: one row per test with n (blocks or survivors per arm), effect, 95% interval,
raw p, Holm p and confirmed (yes/no).

Written and tested 16 Dec 2026: `t2_confirm.py` md5 ac787951a946280bddb37cd4b5f2e545 (commit below). The test on the
earlier arms (batch 1 as the original, sr4 and P16, without exec.tsv, so starting-side executors;
exploratory only) is in `experiments/tango/t2c_test/`. On that data the code reproduces the known
survival counts and reports "not testable" and "no data" as specified.

## Expected size and cost (planning only; from the earlier arms, which are not used in the tests)

- **Earlier survival in these conditions:**
  - original (batch 1): I2R0W2F2 5/40, I2R2W2F2 12/40;
  - sr4: I2R0W2F2 31/40, I2R1W2F2 40/40, I0R1W2F2 40/40, I2R2W2F2 40/40;
  - P16 and S16: not yet analysed.

  With 40 seeds per layout (amendment 1) and these rates, the original would have about 10
  I2R0W2F2 survivors and 24 I2R2W2F2 survivors, so its C3 tests sit at the edge of the
  10-survivor rule.
- **GPU time:**
  - Earlier arms needed about 19 s (P16: 220 worlds in ~4,200 s) to 80 s (sr4: 144 worlds in
    8,800–11,500 s) of card time per 2M-step world. EXECLOG adds a little; this is not yet
    measured at scale.
  - The original's 160 worlds mostly die early: 63 of batch 1's 80 in these two conditions
    died, and a dead world costs almost nothing. Count its survivors as full worlds: about 34 at
    batch-1 rates.
  - The other founders contribute 400 worlds (sr4 160, P16 120, S16 120).
  - About 435 full-length worlds is therefore 2.5–10 card-hours: about 1.5–5 h on aida's two cards, and
    more if they share the cards with the chain.
  - Launch (amendment 1): after the chain's P16 arm ends, in batches of at most 80 worlds (one
    layout per batch, about 4 GB at --drain 100). They fit on a card beside an arm's batch, so
    they run alongside S16.
- **Disk:**
  - About 45 MB per surviving world: sr4 survivors with gzipped logs are 31–37 MB, and exec.tsv
    is about the size of copies.tsv (10.8 MB plain per 500k steps; gzipped a few MB per 2M).
    Dead worlds are small.
  - So at most about 25 GB for 560 worlds, plus about 3 GB of analysis cache (no novelty nulls:
    they are not part of C1–C4). Aida had 571 GB free on 16 Dec.
- **CPU:** the in-vitro classification for C2 (smol-react on the survivors' late pairs), about
  1–2 h.
