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
    with 20 seeds per layout: 40 worlds per condition and 480 worlds in all.
  - Settings: 2M steps, PHASED 1, the T2 base configs and plain start, **EXECLOG 1, GZIPLOGS 1**.
- **Seeds: fresh, and distinct per founder.**
  - RANDSEED = B + 1001·k for k = 0..19, with B = 100003 (original), 200003 (sr4), 300003 (P16)
    and 400003 (S16).
  - None of these seeds has been used before; T2 used 18018 + 1001·k.
  - Within a founder, every condition and both layouts use the same 20 seeds.
- **Seed block:** (founder, layout, seed), i.e. the founder's 2–4 conditions run with that seed in
  that layout. Each founder has 40 blocks. Conditions within a founder are compared within blocks
  (matched). Founders are independent samples.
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

- **Bootstrap intervals:** resample whole seed blocks with replacement within each founder (40
  blocks), 10,000 resamples, 95% percentile interval, numpy default_rng(20261216).
- **Paired survivor endpoints (C2, C3)** use the blocks where both arms have a survivor.
  - Test: a two-sided sign-flip permutation test of the mean paired difference (100,000 random
    flips, seed 20261216). Effect: that mean difference.
  - With fewer than 10 such blocks, the contrast is "not testable". It enters the Holm family with
    p = 1 and is reported as such.

**C1: survival by I–R level** (4 tests). Endpoint: survival. Test: exact McNemar on the seed
blocks (two-sided binomial on the discordant blocks). Effect: survival difference, A − B (paired,
over the 40 blocks).

| id | founder | A | B |
|---|---|---|---|
| C1-sr4-a | sr4 | I2R0W2F2 (other/act) | I2R1W2F2 (same/act) |
| C1-sr4-b | sr4 | I2R0W2F2 (other/act) | I0R1W2F2 (other/pas) |
| C1-P16-a | P16 | I2R0W2F2 (other/act) | I2R1W2F2 (same/act) |
| C1-S16-a | S16 | I2R0W2F2 (other/act) | I2R1W2F2 (same/act) |

The original has neither a same/act nor an other/pas viable condition, so no C1 test is possible.
P16 and S16 have no viable other/pas condition.

**C2: late parasitic share by I–R level** (4 tests). The same four contrasts on the late
parasitic share of survivors (paired rule above). Effect: mean paired difference A − B, in share
points.

**C3: self-replication and hypercycle shares, other-strand vs the founder's standard** (8 tests: 4
founders x 2 endpoints). A = the founder's other-strand representatives, B = I2R2W2F2.

- original: A = I2R0W2F2;
- sr4: A = I2R0W2F2 and I0R1W2F2;
- P16: A = I2R0W2F2;
- S16: A = I2R0W2F2.

For sr4, a block's A value is the mean over its surviving A worlds. Endpoints are the measured self
share (C3-<founder>-self) and the measured hypercycle share (C3-<founder>-hyper), with the paired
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
  difference: first founder minus second, the mean of the stratum differences (equal sizes).
- Effect: that difference, with a bootstrap interval from resampling seed blocks independently
  within each founder.

**Multiplicity:** Holm across all 18 tests (C1 4, C2 4, C3 8, C4 2) at family-wise α = 0.05. Both
raw and Holm-adjusted p are reported. A contrast is "confirmed" only if its Holm-adjusted p is
< 0.05. Effect sizes and intervals are reported for all 18, whatever the test result.

## Analysis code

`experiments/tango/t2_confirm.py` will be written from this file. It reuses t2_analysis.py (v3,
8e94df6) for the parasitic share and net_family.py (3d696e0) for families and edges. It will be
tested on the earlier arms' data (exploratory only), committed, and its md5 recorded here before
the confirmatory runs finish. Its output: one row per test with n blocks, effect, 95% interval,
raw p, Holm p and confirmed (yes/no).

## Expected size and cost (planning only; from the earlier arms, which are not used in the tests)

- **Earlier survival in these conditions:**
  - original (batch 1): I2R0W2F2 5/40, I2R2W2F2 12/40;
  - sr4: I2R0W2F2 31/40, I2R1W2F2 40/40, I0R1W2F2 40/40, I2R2W2F2 40/40;
  - P16 and S16: not yet analysed.

  If the original repeats this, few blocks will have survivors in both its arms, so **its C3 tests
  will probably be "not testable"**. Swapping its other/act representative (e.g. I2R0W1F1, 19/40
  in batch 1) would have to be decided and dated here before the runs.
- **GPU time:**
  - Earlier arms needed about 19 s (P16: 220 worlds in ~4,200 s) to 80 s (sr4: 144 worlds in
    8,800–11,500 s) of card time per 2M-step world. EXECLOG adds a little; this is not yet
    measured at scale.
  - 480 worlds is therefore 2.5–11 card-hours: about 1.5–6 h on aida's two cards.
  - The runs go as one batch per layout (240 worlds, about 11 GB at --drain 100), so they need a
    free card each, after the running chain (P16 → S16 → padsr4 → pi1) or between its arms.
- **Disk:**
  - About 45 MB per surviving world: sr4 survivors with gzipped logs are 31–37 MB, and exec.tsv
    is about the size of copies.tsv (10.8 MB plain per 500k steps; gzipped a few MB per 2M).
    Dead worlds are small.
  - So at most about 22 GB for 480 worlds, plus about 3 GB of analysis cache (no novelty nulls:
    they are not part of C1–C4). Aida had 571 GB free on 16 Dec.
- **CPU:** the in-vitro classification for C2 (smol-react on the survivors' late pairs), about
  1–2 h.
