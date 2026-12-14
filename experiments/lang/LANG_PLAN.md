# Language search: plan and decisions (docs/language_search.md, revision 2)

## Decisions after L1, before any evolution (David, 9 Dec 2026)

Taken after the first screen (`screen_v1/`, superseded) and before any L2 run. They change the
spec where it says otherwise.

1. **Seed-only basis.** The stop rule (section 3) and the choice of the 8 L2 languages (section 4)
   use each language's measures on the compiled seed, the L2 AGENT and the one reference viable in
   all 36 languages (76 of the 180 compiled references are viable: seed 36, e57 8, e21 12, e32 8,
   e36 12). Measures on the evolved references are reported as secondary. The screen summary also
   reports which axis makes compiled e57, e21, e32 and e36 non-viable.

2. **Executed-code variety replaces code-skeleton variety.** The skeleton (section 3) counted every
   opcode in the string; about 80% of the distinct skeletons along the walks differed only outside
   the core program (opcodes in letter regions that never run), and grouped mutation order halved
   the count. The new measure: the canonical sequence of instructions actually executed in each
   viable variant's self-copy reaction (smol-screen records the trace of the first passing seed:
   every instruction site the active executes, in order of first execution, as a token: the opcode;
   `^X`, `>X`, `+X` with the argument resolved to I, R, W, F in the language; `$L`/`?L` for a
   labelled search or test; a `p` prefix for a site on the partner's string; loop iterations and
   letters executed as no-ops do not count). Executed-code variety = distinct executed code among
   the accepted variants of the 100 walks by 200 steps (also by 50 and 100, and per walk). The
   screen is rerun and the 3x stop rule reapplied with robustness and executed-code variety; if
   neither reaches 3x, stop and report (the family needs widening before L2). Section 4's "lowest
   and highest in code-skeleton variety" and its readout (b) use executed code accordingly
   (readout (b) for L2 is to be fixed before L2).

3. **Coarse copy patched.** `L_COPY 0`'s `=` copies up to the template's length as it was when the
   instruction started (and still stops at MAXLEN), so a copy onto the same strand cannot run away
   to MAXLEN. Unpatched, coarse worlds filled with strands at the 2,000 cap (0010 at 50k: mean
   length 1678, 4513 of 8577 molecules at the cap; 0101: 809, 2799 of 8375), and ran at ~6 steps/s
   on the CPU and ~55 on the GPU. The L0 gates were rerun on the patched build (all of them; the
   coarse languages' resume tests never finished on the old one) and the coarse languages are in
   the new screen.

## Fixed before L2 (David, 9-10 Dec 2026)

### The 8 L2 languages (confirmed; coarse copy dropped 10 Dec 2026)

**Coarse copy (L_COPY 0) is dropped from L2** (David, 10 Dec 2026, after the 150k bench below):
0111 and 0101 are replaced by the next distinct languages in rank order under section 4's rule
(`summarise_screen.py screen_q2 --no-coarse`: coarse languages skipped as candidates; ranks and
medians stay over all 36): **1111** (highest robustness without coarse, 0.754) and **1120**
(nearest the median robustness 0.615, 0.614). 2001 keeps the middle-variety slot (0001 is coarse,
which settles the token-fix question). Note: run from scratch without coarse, the rule would pick
1000 (1298, 51 from the median 1247) for that slot rather than 2001 (1181, 66 away); 2001 stays as
confirmed, since only 0111 and 0101 were replaced.

From the rerun screen, seed measures, section 4's rule. Numbers are from `screen_q2/` (10 Dec
2026): the screen rerun after the `?` token fix (a `?` with one letter is the plain end test, so it
tokens as `?`, not `?L`). Walks, acceptance and robustness are identical to `screen/`; only executed
code and skeletons changed. The fix is not a pure merge (`?A` used to share `?L` with `?AB`, now
shares `?` with `?`), so a few coarse counts rise. Under the fixed tokens the rule's "near the middle
in executed variety" pick would be **0001** (1274; median 1247) instead of 2001 (1181); the other
seven picks are unchanged. 2001 stays as confirmed unless David decides otherwise.

| code | language | role | robustness | exec200 | sites | per site | steps/copy | per step |
|---|---|---|---|---|---|---|---|---|
| 1010 | classic | classic | 0.701 | 1182 | 11 | 107.5 | 231 | 5.12 |
| 2010 | fine copy | York point | 0.669 | 1654 | 13 | 127.2 | 515 | 3.21 |
| 2000 | fine copy, strict labels | lowest robustness | 0.521 | 2117 | 13 | 162.8 | 515 | 4.11 |
| 1111 | block args, grouped order | highest robustness (replaces 0111) | 0.754 | 730 | 11 | 66.4 | 231 | 3.16 |
| 1021 | graded labels, grouped order | lowest executed variety | 0.612 | 474 | 11 | 43.1 | 231 | 2.05 |
| 2100 | fine copy, block args, strict labels | highest executed variety | 0.565 | 2465 | 13 | 189.6 | 515 | 4.79 |
| 1120 | block args, graded labels | middle robustness (replaces 0101) | 0.614 | 1220 | 11 | 110.9 | 231 | 5.28 |
| 2001 | fine copy, strict labels, grouped order | middle executed variety | 0.543 | 1181 | 13 | 90.8 | 515 | 2.29 |

### What the proceed decision rests on

The decision to run L2 rests on **executed-code variety only**: 474-2465 = 5.20x over the 36
languages (2.80x as the secondary mean over viable references; 530-2653 = 5.01x before the `?` token fix). **Robustness spans only 1.52x**
(0.521-0.792; 1.69x secondary), below the 3x threshold; over the 8 L2 languages without coarse
copy, 0.521-0.754 = 1.45x. So the section 6 "evidence against" rule
can be met only through executed variety, and any negative conclusion from L2 or L3 must say that
the family spans 3x in executed-code variety but not in robustness: robustness has not been tested
across a wide range.

### Executed variety per executed instruction

Fine copy executes more instructions per copy, so the raw count (distinct executed code among
accepted variants of 100 walks x 200 steps) is reported with two normalisations:
- **per site**: exec200 / number of instruction sites in the seed's executed code (coarse 9,
  classic 11, fine 13). Range over the 36: 43.1-240.8 = 5.59x (so the proceed decision holds on
  this measure too); over the 8: 43.1-189.6 = 4.4x.
- **per step**: exec200 / steps per self-copy (coarse 41, classic 231, fine 515). Mostly copy speed
  (coarse 21-52, fine 1.9-5.2), so reported but not used to choose.

Section 6's "evolvability predicts it" Spearman correlations (with 95% CIs) are given across the 8 for
the raw count, per site and per step, against (a) and (b), alongside robustness. The 0.6 pattern
the hypothesis predicts is read on the raw count, as the spec says; the per-site correlation is the
check that it does not come from fine copy's longer programs.

### Generations (from the bench, `~/gpuruns/lang/bench*`)

Generations as section 4 defines them (sum over 1000-step rows of exact copies placed / population)
are fixed by turnover at steady state: with DECAY 0.0005 each molecule dies at 0.5 per 1000 steps,
so births per molecule match that whatever the copy speed. Bench (60 worlds, 20k-30k steps):
median generations per 1000 steps 1010 0.501, 2010 0.509, 2000 0.493, 2100 0.495, 2001 0.499,
1021 0.499, 0111 0.423, 0101 0.470. At 120k-150k (150k bench, worlds alive at 150k): 1010 0.472
(36 worlds), 1021 0.469 (42), 2000 0.448 (13), 2010 0.444 (11), 2001 0.452 (16), 2100 0.372 (11)
(coarse not computed: millions of species per world make the logs too slow to parse).
So generation matching changes the horizon only slightly: fine copy runs about 5% short of classic
per step, so it matches at about 2.1M steps, not 6M. Matching is still applied as written (median G
at 2M vs classic's, extend in 100k steps up to 6M), and the late window is the last quarter of each
language's matched horizon.

### Found in the 150k bench (DECAY 0.0005 everywhere; `bench150/`)

1. **Fine copy mostly dies early.** Alive at 150k of 60 worlds: 1010 36 (mean 5338 molecules),
   1021 40 (4211), **2000 9 (275), 2010 8 (609), 2001 11 (365), 2100 3 (441)**; coarse 0111 53,
   0101 40. L2 would compare 3-11 surviving worlds per fine-copy language against classic's ~36
   (fewer by 2M), and the York-point positive control rests on those few.
2. **Coarse copy still runs away to MAXLEN, at the lineage level.** The patch stops one `=` at the
   template's length, but copies accumulate onto existing strands: in 0111 w0, mean length 60 at 5k,
   102 at 20k, 1495 at 50k (4381 of 7946 molecules at >= 1900), 1755 at 90k (7246 of 10605);
   0101 w0: 61, 91, 260, 1418. Long strands are concatenated copies of the program and its
   fragments, and almost every molecule is a distinct species (10502 species in 10605 molecules).
   This makes coarse copy about 20x slower per molecule-step than classic (~9 steps/s for a
   60-world batch at 90k): about 90 GPU-hours per language to 2M. **A screen-level finding about
   coarse copy, not a result of L2**: in this family, copying the whole template in one instruction
   leads to junk runaway to MAXLEN. Coarse copy is dropped from L2 (David, 10 Dec 2026).

### Decay scaled per language (David, 10 Dec 2026)

To equalise copies per lifetime: **DECAY = 0.0005 x 231 / (the language's seed steps per copy)**
(L1 screen, exact: 231 for L_COPY 1, 515 for fine copy). Classic-speed languages keep 0.0005 (their
config is byte-identical to before); fine copy (2010, 2000, 2100, 2001) gets **0.000224271845**.
`bench.sh` with `SCALE_DECAY=1` writes it. Test: rerun the 150k bench on the 8 languages; the
target is fine-copy survival at 150k at least 2/3 of classic's. If met, L2 uses these rates, with
generation matching as specified (fine copy turns over at about 0.22 per 1000 steps, so it needs
about 4.5M steps to match classic's generations at 2M). If not, stop: the fallback is more
instructions per step for fine copy. The null for (a) then needs `neutral_null.py --decay` set to
the language's DECAY (its default is 0.0005).

Result (`~/gpuruns/lang/bench_decay`, 60 worlds x 150k, 10 Dec 2026): **target met.**

| lang | DECAY | alive at 150k | mean molecules | gen/1000 steps (120k-150k) | wall 150k |
|---|---|---|---|---|---|
| 1010 | 0.0005 | 36 | 5338 | 0.472 | 171 s |
| 1111 | 0.0005 | 33 | 5438 | 0.473 | 164 s |
| 1021 | 0.0005 | 40 | 4211 | 0.469 | 167 s |
| 1120 | 0.0005 | 34 | 3472 | 0.468 | 156 s |
| 2010 | 0.000224 | 51 | 2739 | 0.222 | 147 s |
| 2000 | 0.000224 | 53 | 2162 | 0.207 | 145 s |
| 2100 | 0.000224 | 44 | 1653 | 0.203 | 134 s |
| 2001 | 0.000224 | 59 | 1906 | 0.211 | 147 s |

Fine-copy survival 44-59 of 60, against classic's 36 (target >= 24): above classic in all four.
1010's numbers are identical to the DECAY 0.0005 bench (same configs). Fine-copy worlds are smaller
(1.7-2.7k molecules vs 3.5-5.4k), so they may still be growing at 150k. Fine copy turns over at
0.20-0.22 generations per 1000 steps against classic's 0.47, so generation matching needs about
2M x 0.47 / 0.21 = 4.5M steps.

GPU hours with these rates (one 60-world batch per card): classic-speed languages ~170 s per 150k,
so ~0.6 h each to 2M (2.5 h for four); fine copy ~145 s per 150k now, ~1.2 h each to 4.5M if speed
holds, more if populations grow (allow up to ~3 h each). Total about 7-15 GPU-hours, 4-8 h wall on
two cards.

### Windows and null replicates (Part A's values)

- **Windows:** 100k steps, or for a language whose matched horizon is not 2M, the same number of
  windows (20) of equal generations, matched **at the language level** (section 4): window w runs
  from the step where the language's median G (over its worlds alive at the end of its run) reaches
  classic's median G at w x 100k (over classic worlds alive at 2M) to the step where it reaches it at
  (w+1) x 100k; the same boundaries for all of a language's worlds. The late window is windows 15-19
  (classic 1.5M-2M). *Corrected 11 Dec 2026, after L2 ran and before any readout:* this plan first
  said per world (each world's own G against classic's median). That fails by construction: about
  half of classic's own surviving worlds never reach the median (15 of 28 did), so worlds were
  dropped for slow turnover, not death. The language-level version is the spec's.
- **(a) sequence novelty** is Part A's `window_novelty.py` (aida `~/stringmol`): A_w = species
  reaching 1% and 20 molecules at a sampled step (every 1000 steps) in window w; new = members of
  A_w further than 0.25 normalised Levenshtein from every member of A_(w-1), clustered single-linkage
  at 0.25; (a) = new families summed over the late window's 5 windows, real minus null. Before L2 it
  needs a horizon / window-boundary option (it assumes 1M and 100k windows) and a copy in `tools/`.
- **Null for (a):** `tools/neutral_null.py --placed --lang CODE`, **1 replicate per world (seed 1)**
  as Part A, started at the step one window before the late window (so A_(w-1) exists for its first
  window) and run to the end of the late window; r calibrated from the 100k (or one window) before.

### Readout (b): new executed-code variants

Per world, per window of the late window (as above):
1. **Above-cut replicators.** The species in A_w (Part A's cut: >= 1% of the population and >= 20
   molecules at a sampled step in the window; the same set (a) uses). Each is run through
   smol-screen's viability test in its language (self-binding P > 0; exact copy with net gain >= 3 in
   >= 15 of 20 seeds, mutation off, MAXSTEPS 5000); species that pass are the window's replicators,
   and smol-screen gives each one's executed code (same tokens as the screen). Run with
   `smol-screen --viability` (one viability test per sequence, early stop at 15 passes or 6 fails;
   no copy-time pass), for the A_w species and the null lineages' mutants alike. Token rule fixed
   10 Dec 2026 before L2: `?` is a labelled test (`?L`) only with 2 or more letters; with 0 or 1 it
   runs the same end-of-template test as bare `?` (src/reaction.rs), so `?A` tokens as `?`.
2. **New executed code**: executed code among window w's replicators not present among window
   (w-1)'s replicators (window to window, as (a)). **(b) = number of distinct new executed codes,
   summed over the late window's 5 windows.** Reported also: the fraction of A_w that are
   replicators, and distinct executed codes present per window.
3. **Null**: for each window, n_w neutral lineages, n_w = number of replicators in the real window.
   Each starts from a replicator of window (w-1) chosen in proportion to its summed abundance at
   window (w-1)'s sampled steps, and makes k ~ Poisson(lambda_w) **attempted** mutations under the
   language's kernel (2:1:1 neighbour substitution, uniform insertion over its alphabet, deletion).
   A viable mutant replaces the current sequence; a non-viable one is discarded and the lineage
   keeps its current sequence (not redrawn: lethal mutants die under purifying selection, so a
   surviving lineage accumulates about Poisson(R x lambda_w) neutral mutations, R the language's
   robustness. Redrawing would force lambda_w accepted steps in every language and inflate the
   null by about 1/R in low-robustness ones; corrected 10 Dec 2026 before L2). Null (b) = distinct endpoint executed codes not
   among window (w-1)'s replicators, summed over the 5 windows; **1 replicate per world** (as Part A),
   seed fixed per world.
4. **Walk length** lambda_w = G_w x 2m x L_w: G_w the world's generations in the window (from
   copies.tsv, as for matching), 2m the per-symbol mutation probability (MUTATE 0.0002 gives an
   indel with probability m and a neighbour substitution with probability m per symbol copied), L_w
   the abundance-weighted mean length of window (w-1)'s replicators. So one null lineage receives
   the expected number of mutations a lineage receives over the window's copy events. At classic
   rates (0.5 generations per 1000 steps, L ~ 64): lambda ~ 1.3 per 100k window.

Real minus null is reported per world; section 6's "above its null in at least half its worlds"
reads (b) > null (b).

L2 configs need `OFFSPRINGLOG 1` (copies.tsv, for G, the `--placed` calibration and lambda_w) and
`GZIPLOGS 1`.

### GPU hours (one card per 60-world batch; aida has 2)

Superseded by the decay-scaled estimate above (coarse dropped): about 7-15 GPU-hours. The original
estimate, with coarse copy and DECAY 0.0005 everywhere:

From the 150k bench (wall time for 60 worlds; aida shared with the L0 CPU gates):
- 1010 177 s, 1021 173 s for 150k → about 0.7 h to 2M each.
- 2000 85 s, 2010 91 s, 2100 76 s, 2001 82 s (fast because most worlds are dead or tiny) → under
  0.5 h each to the matched ~2.1M.
- 0101 6455 s, 0111 15893 s for 150k (coarse): 0111 had slowed to ~6 steps/s by 90k-127k with
  strands at the cap → about 90 h to 2M each, more if generation matching extends them.

Total: about 4 GPU-hours for the six non-coarse languages, plus about 180 for the two coarse ones
(about 90 h wall on two cards). Coarse copy as it stands is about 98% of the cost.

## L2 launched (10 Dec 2026, 17:25 UTC; `~/gpuruns/lang/l2`, `l2.sh`)

The 8 languages, 60 worlds each, DECAY scaled as above, PHASED 1, OFFSPRINGLOG 1, GZIPLOGS 1,
CKPTEVERY 250000. smol-gpu md5 3183134932a6ca33ec2dbd866ebc9669 (the L0-gated build).
- **Deviation (procedure only):** fine copy runs straight to 4.5M, its expected matched horizon,
  instead of 2M and then resume; the two give identical output (resume is gated exact). Matching is
  computed afterwards from the logs; a language still short is extended with `smol-gpu resume` (up to
  6M). Classic-speed languages run to 2M (extended the same way if short of classic).
- **Readouts:** `tools/lang_readouts.py` (windows, a, b), driven by `l2_readouts.sh`.
  - Windows: generation-matched per language (primary; see "Windows" above) and matched steps (secondary), 20 windows to
    classic's 2M; late window = windows 15-19.
  - (a) re-implements `window_novelty.py` on arbitrary window bounds, importing Part A's
    `families.py` (now in `tools/`, with `window_novelty.py`, byte copies of aida `~/stringmol`).
    Check: on Part A's 24 placed nulls (`~/smol/nulls_pr0placed`, 100k windows to 1M) its output is
    byte-identical to `window_novelty.py`'s.
  - Null for (a): `neutral_null.py --placed --lang CODE --decay DECAY`, 1 replicate per world (seed 1),
    from window 14's start to window 19's end; `--calib` (new, default 100000 as Part A) calibrates r
    over one window (window 13).
  - (b) as "Readout (b)" above: `smol-screen --viability`; the null's lethal mutants are discarded.

### L2 outcome before readouts (11 Dec 2026)

All 8 batches finished (exit 0; wall 1600-11105 s). Alive (mean molecules) by step:

| lang | 150k | 500k | 1M | 2M | 4.5M | median G at end | G per 1000, last 500k |
|---|---|---|---|---|---|---|---|
| 1010 | 36 (5338) | 30 | 29 | 28 (9809) | - | 974.0 | 0.481 |
| 1111 | 33 | 29 | 26 | 20 | - | 1077.7 | 0.511 |
| 1021 | 40 | 27 | 17 | 11 | - | 967.8 | 0.472 |
| 1120 | 34 | 13 | 8 | 6 | - | 954.5 | 0.485 |
| 2010 | 51 | 41 | 32 | 27 | 26 (10884) | 472.1 | **0.027** |
| 2000 | 53 | 35 | 27 | 19 | 6 | 954.3 | 0.211 |
| 2100 | 44 | 15 | 13 | 12 | 4 | 950.4 | 0.210 |
| 2001 | 59 | 36 | 30 | 24 | 14 | 953.8 | 0.209 |

- Matching (language level): 1111 matches at 1.797M. 1021, 1120 (at 2M) and 2000, 2100, 2001 (at 4.5M)
  fall 1-2% short: they need about 2.1M and 4.7M (resume; about 1-2 GPU-hours). Not yet done.
- **2010 stalls:** exact placed copies per molecule fell to 0.027 per 1000 steps over the last 500k
  while its worlds hold ~10.9k molecules, so its generation count (472 at 4.5M) cannot reach classic's
  974 within the 6M cap. Its populations are sustained by products that are not exact copies of the
  template or maker, so section 4's generation measure does not capture how 2010 replicates.
- **Survival:** the 150k bench target (fine copy >= 2/3 of classic) held at 150k but not at the
  matched horizon: 2001 14, 2000 6, 2100 4 against classic's 28 (2/3 = 19); 2010 26 passes. Two
  classic-speed languages are also low: 1021 11, 1120 6.

Stopped here for David's decision before extending or computing readouts.

## Decisions after L2 ran, before readouts (David, 11 Dec 2026)

1. **No fallback; survival is a primary result.** The three classic-label languages (1010, 1111,
   2010) survived well; all five L_LABEL 0/2 languages crashed. Survival is reported with
   Kaplan-Meier curves and log-rank tests strictly on the matched cohort k = 0..59
   (`survival.py`; `~/gpuruns/lang/l2r/survival/`: km.tsv, logrank.txt, km.png). On steps,
   censored at the common 2M horizon:

   | lang | alive 500k | 1M | 2M | end (4.5M fine) | log-rank vs 1010 (to 2M) |
   |---|---|---|---|---|---|
   | 1010 | 30 | 29 | 28 | 28 | reference |
   | 1111 | 29 | 26 | 20 | 20 | chi2 1.23, p 0.27 |
   | 2010 | 41 | 32 | 27 | 26 | 0.71, p 0.40 |
   | 1021 | 27 | 17 | 11 | 11 | 4.42, p 0.035 |
   | 1120 | 13 | 8 | 6 | 6 | 10.49, p 0.0012 |
   | 2000 | 35 | 27 | 19 | 6 | 0.11, p 0.74 |
   | 2100 | 15 | 13 | 12 | 4 | 3.53, p 0.06 |
   | 2001 | 36 | 30 | 24 | 14 | 0.16, p 0.69 |

   All 8: chi2 44.5 on 7 df, p = 1.7e-7. Exploratory (grouping suggested by the data after L2):
   L_LABEL 1 vs 0/2 pooled, chi2 8.2, p = 0.004. The classic-label curves level off; the label-0/2
   curves keep falling to the end of their runs. Fine copy's deaths come mostly after 2M, so on
   steps to 2M 2000 and 2001 do not differ from classic; the comparison that matches lifetimes is on
   generations (to be added once item 2 fixes the generation measure).

   **Survivor-only readouts are conditional on survival.** (a), (b), QNN and the census are computed
   on the worlds alive at the end of the late window; they describe what survivors do, not the
   language as a whole, and are always reported next to its survival.

   **Extra seed batches** (fixed in advance, no optional stopping) for the five languages below 19
   survivors, sized to expect >= 19 survivors at the matched horizon from the survival fraction of
   the first 60 (seeds k = 60.. onward, as Part B's seed rule), all extra worlds counted whatever
   happens. Not launched until item 2 settles the target horizon (estimates below use the current
   horizons, 2M / 4.5M):

   | lang | p (95% CI) | N total | extra | GPU-h | (N for P(>= 19) = 0.8) |
   |---|---|---|---|---|---|
   | 2001 | 0.233 (0.14-0.35) | 82 | 22 | 0.5 | 95 |
   | 2000 | 0.100 (0.05-0.20) | 190 | 130 | 2.8 | 224 |
   | 2100 | 0.067 (0.03-0.16) | 285 | 225 | 4.1 | 336 |
   | 1021 | 0.183 (0.11-0.30) | 104 | 44 | 0.4 | 121 |
   | 1120 | 0.100 (0.05-0.20) | 190 | 130 | 1.0 | 224 |

   About 9 GPU-hours (about 11 for the 80% sizing). Sized to the expectation, each language has only
   a 53-56% chance of reaching 19 survivors, and p is uncertain (4-14 survivors).
3. Extensions and extra seeds wait for items 1 and 2.
4. **Readout sampling:** popdy is sampled 100 times per window, every round(window length / 100)
   to the nearest 100 steps (`lang_readouts.sample_steps`; `neutral_null.py --bounds` writes the
   null's rows at the same steps; `b1_qnn.py` with `BOUNDS=`), so fine copy's longer
   generation-matched windows are not sampled 2.25x more densely. A 100k window is sampled every
   1000 steps, exactly as before (checked: the sample set equals Part A's); `b1_qnn.py` without
   BOUNDS writes byte-identical output (md5 checked).
5. **The bench survival counts did not use the faulty "alive" check:** they counted worlds with
   molecules in the popdy row at exactly step 150000, and an extinct world has no such row. They
   agree exactly with L2's own counts at 150k (1010 36; 2010 51, 2000 53, 2100 44, 2001 59: the
   same seeds and settings to 150k).

### Item 2: what replicates in 2010 (probe, 11 Dec 2026; `probe_lang.py`, `~/gpuruns/lang/probe`)

Trajectories (medians over each language's worlds alive at the end; per molecule per 1000 steps):

| lang | exact placed (2M / end) | all placed (2M / end) | exact share | median length (2M / end) |
|---|---|---|---|---|
| 1010 | 0.477 | 0.502 | 0.95 | 28 |
| 1111 | 0.490 | 0.520 | 0.94 | 27 |
| 1021 | 0.479 | 0.494 | 0.97 | 40 |
| 1120 | 0.479 | 0.496 | 0.97 | 37 |
| 2010 | 0.102 / 0.021 | 0.227 / 0.226 | 0.45 / 0.09 | 60 / 58 |
| 2000 | 0.210 / 0.209 | 0.224 / 0.221 | 0.94 | 52.5 / 55 |
| 2100 | 0.210 / 0.209 | 0.223 / 0.223 | 0.94 | 67 / 58.5 |
| 2001 | 0.213 / 0.194 | 0.231 / 0.224 | 0.92 / 0.86 | 55 / 53.5 |

- All placed products per molecule equal turnover (DECAY x 1000) in every language, throughout: births
  balance deaths. Only the share of births that are exact copies differs.
- 2010 alone lost exact replication: exact share 0.96 at 100k, 0.83 at 1.5M, 0.45 at 2M, ~0.1 from
  2.5M on (median length unchanged, 51-70: no bloat). In 4.0-4.5M, of 33.8M placed products
  (pooled over 26 worlds): exact 13.4%, = maker 12.6%, 1 edit 4.9%, 2 edits 2.6%, **3+ edits 66.5%**;
  71% shorter than their template. Mutation (2 x MUTATE x ~68 = 2.7% per copy) cannot produce this:
  the copying itself is inexact or chimeric. In 23 of 26 worlds the commonest species is <= 0.2% of
  molecules and none of the top 3 is viable; in 3 (w3, w21, w48) viable replicators dominate, and in
  w3 they copy themselves and each other exactly (smol-react, mutation off).
- Late A_w species passing `smol-screen --viability`: 2010 15% (19% weighted by abundance), against
  1010 51% (67%) and 2001 20% (33%). Readout (b) would miss most of what persists in 2010.
- Pooled over worlds (rather than median per world) the exact share is lower everywhere (1010 72% +
  6% = maker; 2001 36% + 17%): a few worlds with many placements copy inexactly. 2001's late edit
  distribution (3+ edits 35%) shows the same drift as 2010, less advanced.

Proposal for the generation measure (David to decide): **all placed products / population**, applied
to all 8. It is defined for every language, including 2010, and measures lifetimes, which is what
the scaled DECAY equalised; the exact-copy share becomes a reported readout (the loss of exact
replication is itself a result). Under it, approximately (from the medians above): classic's G at 2M
~1004; fine copy matches at ~4.4M (inside its 4.5M runs, 2010 included); 1111 at ~1.93M; 1021 and
1120 at ~2.03-2.04M (a short resume, ~0.1 GPU-hour). Exact horizons to be computed once decided.
Extra seed batches at these horizons: about the same as the estimate above (~9 GPU-hours, ~11 for
the 80% sizing).

## Decisions on the generation measure and readouts (David, 11 Dec 2026)

1. **Generation measure: all placed products / population, for all 8 languages** (lifetimes). The
   exact-copy share of births (G_exact / G) is reported as a readout. `lang_readouts.py` caches
   both (`<world>.v2.tsv`: step, G, population, G_exact). Classic's median G at 2M = 1036.4 (28
   worlds). Matched horizons: 1111 1.865M, 2010 4.452M (both inside their runs); 1021 ~2.004M,
   1120 ~2.094M, 2000 ~4.61M, 2100 ~4.65M, 2001 ~4.55M (short: extended with margin to 2.1M,
   2.2M and 4.8M, `l2x.sh`, `l2x_jobs.txt`).
2. **Extra seeds sized to the 80% target** (P(>= 19 survivors) >= 0.8 at the k = 0..59 survival
   fraction): 2001 +35, 2000 +164, 2100 +276, 1021 +61, 1120 +164 (k = 60 onward; batches of at most
   70), run to the same horizons. Launched 11 Dec 2026, 15:58 UTC with the extensions (estimated
   ~12 GPU-hours, ~6-7 h wall on two cards). Survival tests stay on k = 0..59; the extra worlds
   enter only the conditional-on-survival readouts.
3. **Novelty must not reward sloppy copying.** Both readouts are reported twice, against their own
   drift nulls (`lang_readouts.py ab`): all species, and viable/heritable species only (passing
   `smol-screen --viability`, or placed as an exact copy of their template by the window's end).
   - a_all / a_her: Part A's window novelty on all of A_w / on its heritable species; null: the
     world's Moran null (`neutral_null.py`, which now also writes the species it copied unmutated,
     exact.tsv: the null's "made by an exact copy"; its random draws are unchanged).
   - b_all: new executed code among all A_w species (each species' first-seed self-reaction trace,
     passing or not: `smol-screen --viability`'s new `executed_any` column); null: drift with every
     mutation kept. b_her: viable or exact-copied species; null: purifying selection (non-viable
     mutants discarded).
4. **2010 split by regime**, per world: "replicator" if the most abundant species over the late
   window is viable, else "no-replicator"; reported per regime rather than pooled, and the same
   split is applied to every language (including the extra seeds). 2010 has 26 survivors and gets
   no extra seeds, so the split "in the new seeds" can only be checked in 2001, the language drifting
   the same way (exact share 0.86 at 4.5M).
5. **2010 takeover look** (`probe_lang.py takeover`): per surviving world, every 50k over 1-3M, the
   exact-copy share and the top species (share, length, viable, same as before or not), with the
   collapse point (first bin with exact share < 0.5).

## L2 readouts, matched generations (12 Dec 2026; `~/gpuruns/lang/l2r2`)

Two tool fixes first (both committed): gen windows took "end of run" from w0's NSTEPS, which the
extensions left unchanged, so 2001/1021/1120 came out short and 2000/2100's bounds shifted (1010,
2010, 1111 byte-identical after the fix); `ab` held every world's full species table and 2010
needed 62 GB (now A_w species only; 1010 output md5-identical, 2010 peak 8 GB). The old
`l2r/curves` cache is stale for extended worlds; l2r2 rebuilt it. Horizons: 1111 1.865M, 2010
4.452M, 1021 2.056M, 1120 2.074M, 2001 4.586M, 2000 4.638M, 2100 4.598M.

Survival on classic-equivalent steps (generation-matched), k = 0..59, censored at 2M
(`survival_gen/`): alive at the horizon 1010 28, 2010 26, 1111 22, 2001 13, 1021 10, 1120 6, 2000 6,
2100 4. Log-rank vs 1010: 2010 p 0.96, 1111 0.39, 2001 0.11, 1021 0.024, 2000 0.0034, 1120 0.0012,
2100 1.2e-5; all 8 chi2 49.1/7 df, p 2.2e-8; exploratory L_LABEL 1 vs 0/2, p 1.5e-7.

Readouts (surviving worlds incl. extra seeds; medians real / null / per-world diff; MW = one-sided
Mann-Whitney on diff vs 1010; `l2_summary.py`):

| lang | ok | repl/no | a_all diff (MW p) | a_her diff (MW p) | b_all diff (MW p) | b_her diff (MW p) |
|---|---|---|---|---|---|---|
| 1010 | 28 | 21/7 | 3.5 (null 15.5) | 0.5 | 5.0 | 57.5 (null 9) |
| 1111 | 22 | 14/8 | 14.0 (0.016) | 10.5 (0.021) | -3.0 (0.97) | 40.0 (0.98) |
| 2010 | 26 | 3/23 | 0.0 (0.73) | 0.0 (0.64) | 0.0 (0.99) | 1.0 (1) |
| 1021 | 28 | 7/21 | 18.0 (0.0099) | 14.0 (0.012) | 2.5 (0.67) | 20.0 (1) |
| 1120 | 30 | 9/21 | 9.0 (0.026) | 5.0 (0.043) | 0.5 (0.82) | 13.0 (1) |
| 2000 | 32 | 10/22 | 15.0 (0.024) | 8.5 (0.053) | -14.0 (1) | 11.0 (1) |
| 2100 | 38 | 14/24 | 18.5 (0.014) | 13.0 (0.014) | -4.0 (1) | 13.0 (1) |
| 2001 | 18 | 8/10 | 6.5 (0.056) | 3.0 (0.11) | -22.0 (1) | 8.5 (1) |

No language beats classic on both (a) and (b), so by section 5 none qualifies on merit; the
fallback sends classic, the York point (2010) and the top 2 by (b) to L3 (which (b) is open).
Caveats: classic's (a) null (15.5) is about 3x every other language's (3-6), and the margins on (a)
come mostly from that; b_her's purifying null is near 0 everywhere (too weak to discriminate);
"no-replicator" mixes 2010's inexact copying (exact share 0.12) with exactly copied but not
self-viable dominants (exact 0.92-0.96, viable share 0) in the other languages. Steps-matched pass
(secondary) still running.

### Why classic's (a) null is ~3x the others' (12 Dec 2026; diagnosis only, nothing rerun)

- The null's new families are almost all mutants the null itself made (1010 83/85 new species,
  1111 55/55, 2000 63/68 in 6 worlds each), about 3 edits (1-14) from their real ancestor, often
  short (length <= 4: 26-41 of them). Standing diversity at the null's start is not the source.
- Null novelty scales with x = r x (null generations per window) / (0.25 x median length): edits per
  lineage per window, in units of the family distance. Generations per window are ~50 everywhere
  (scaled DECAY), so x is r / L. Medians: 1010 0.123; others 0.055-0.069. Spearman a_null vs x over
  170 worlds (r < 0.1) +0.43, within classic +0.78. Non-classic worlds with x in classic's
  interquartile range: median a_null 14 vs classic's 19 (most of the 15.5 vs 3-6 gap).
- x is high in classic for two reasons: short molecules (median 26 vs 44-58 in the label 0/2
  languages; 1111 is also 26) and r at 1.54x the point-mutation expectation 2 x MUTATE x L (all
  others 0.67-0.86x; 1111 0.86x). In typical classic worlds 20-46% of new placed species are 5+
  edits from their template at unchanged length (1111, 2100: 6-23%); the null turns each of them
  into one random edit, so it mutates classic lineages faster than mutation does.
- Unexplained: classic stays ~5 above other languages at matched x (OLS classic term +6.7, R2 0.20);
  26 worlds with r > 0.1 (inexact-copying collapse) have null novelty 0 and were left out of the
  fits.

### What the "0-edit new species" are (12 Dec 2026, checked by hand in 1010 w2, then 6 worlds per language)

Not copies: reactants changed in place. `World::release` (src/world.rs:788) re-reads a molecule's
species from its sequence when a reaction ends; a reactant the in-place chemistry altered
(overwritten, truncated, or with a copy left attached, e.g. 1010 w2 s309163 = its active + the
passive) becomes a new species with the reacting pair as "parents" and no product row. Its first
placed row is a later exact copy of itself, which my diagnostic read as "0 edits from the
template" (a few percent were my script's artifacts: birth row in the block before the window, or
sorted after a self-copy row in the same block). DAMAGE is off in L2, so none come from damage.
`neutral_null.py` counts such species in r (born in the window, first placed product row in it),
although they are not replacements.

Share of r's count born in place (6 surviving worlds each; typical worlds, collapsed ones aside):
1010 32-45%, 1111 11-48% (mostly 36-48%), 1021 13-31%, 1120 9-30%, 2000 13-24%, 2100 12-24%,
2001 8-21%, 2010 7-31%. Product-born new species are 1 edit from the nearer parent in 60-70% of
cases in classic (5+ edits 23-36%) against 78-92% in the label 0/2 languages (5+ edits 6-19%).
So classic's r is inflated twice over: in-place births, and more non-mutational products.

## Null (a) recalibrated to point mutation (David, 13 Dec 2026)

Decisions: the (a) null mutates a copy of a length-L molecule with probability 2 x MUTATE x L
(`neutral_null.py --rpoint`, default byte-identical on 1010 w2; `l2_readouts.sh NULLR=point`), not
the calibrated r; (a) reported raw and against this null. The (b) nulls already use point
mutation (lambda_w = G_w x 2 x MUTATE x L_w) and do not read r: not rescored. Rescoring in
`~/gpuruns/lang/l2r3` (both modes); `l2r2` kept.

Check that the formula matches observed mutation (`mutcheck.py`, 10 surviving worlds per language,
the null's calibration window): placed copy products 1-2 edits from the nearer parent, per placed
product, against 2 x MUTATE x L of that parent:

| lang | exact | 1-2 edits | 2 MUTATE L | ratio, median (range) | 3+ edits |
|---|---|---|---|---|---|
| 1010 | 0.936 | 0.0120 | 0.0116 | 1.19 (0.99-9.25) | 0.053 |
| 1111 | 0.964 | 0.0092 | 0.0102 | 1.04 (0.64-6.09) | 0.022 |
| 1021 | 0.956 | 0.0177 | 0.0166 | 1.08 (1.00-1.36) | 0.025 |
| 1120 | 0.952 | 0.0178 | 0.0165 | 1.19 (1.04-7.80) | 0.028 |
| 2000 | 0.947 | 0.0221 | 0.0204 | 1.05 (1.01-21.1) | 0.036 |
| 2100 | 0.950 | 0.0208 | 0.0191 | 1.09 (0.80-3.09) | 0.030 |
| 2001 | 0.934 | 0.0277 | 0.0178 | 1.55 (1.05-19.0) | 0.029 |
| 2010 | 0.111 | 0.0363 | 0.0346 | 1.32 (0.10-18.1) | 0.494 |

In typical worlds the formula matches within ~20%; the large ratios are worlds whose copying has
collapsed (many short-edit products from inexact copying, not mutation).

### Finding: reactants changed in place

A reactant whose sequence the in-place chemistry changed (overwritten, truncated, or left with a
copy attached) becomes a new species when its reaction ends (`World::release`), with the reacting
pair recorded as parents and no product. Over the calibration window (10 worlds per language,
medians): share of all new species born in place 1010 0.59, 1111 0.55, 1021 0.44, 1120 0.42,
2000 0.49, 2100 0.43, 2001 0.46, 2010 0.65; of these, later placed as a product (copied) by the end
of the run: 1010 0.18, 1111 0.21, 1021 0.15, 1120 0.14, 2000 0.14, 2100 0.13, 2001 0.13, 2010 0.09
(product-born new species copied again: 0.21-0.27). Among the new species the calibrated r
counted (first placed row in the window), 1010 32-45%, label 0/2 languages ~10-30% were born in
place.

### (a) rescored with the point-mutation null, matched generations (13 Dec 2026; `l2r3/gen`)

(b), regime, viable and exact shares identical to l2r2 in all 8 languages (b does not use r).
Surviving worlds; medians; MW = one-sided Mann-Whitney vs 1010 (raw: on real values; null columns:
on per-world real minus null). `rescore.py l2r2 l2r3 gen [regime]`.

| lang | n | a_all raw (MW) | old null / diff (MW) | point null / diff, >0 (MW) | a_her raw (MW) | point null diff (MW) |
|---|---|---|---|---|---|---|
| 1010 | 28 | 18.0 | 15.5 / 3.5 | 4.0 / 17.0, 23/28 | 17.5 | 15.0 |
| 1111 | 22 | 21.0 (0.40) | 6.0 / 14.0 (0.016) | 2.5 / 18.5, 19/22 (0.35) | 18.0 (0.54) | 15.0 (0.43) |
| 2010 | 26 | 2.0 (1.0) | 0.0 / 0.0 (0.73) | 9.0 / -7.0, 5/26 (1.0) | 0.0 (1.0) | -8.5 (1.0) |
| 1021 | 28 | 31.5 (0.11) | 5.5 / 18.0 (0.010) | 2.5 / 30.0, 21/28 (0.036) | 26.0 (0.18) | 24.0 (0.051) |
| 1120 | 30 | 19.5 (0.59) | 3.0 / 9.0 (0.026) | 2.5 / 16.5, 21/30 (0.41) | 14.0 (0.85) | 12.5 (0.66) |
| 2000 | 32 | 24.0 (0.31) | 6.0 / 15.0 (0.024) | 1.0 / 23.0, 28/32 (0.13) | 18.0 (0.62) | 16.0 (0.36) |
| 2100 | 38 | 25.5 (0.29) | 5.0 / 18.5 (0.014) | 1.5 / 23.5, 29/38 (0.12) | 20.5 (0.42) | 18.5 (0.20) |
| 2001 | 18 | 25.5 (0.46) | 3.5 / 6.5 (0.056) | 1.0 / 24.5, 15/18 (0.15) | 19.0 (0.77) | 17.5 (0.53) |

With the point null every language except 2010 is above its null (Wilcoxon p <= 0.003 on a_all);
only 1021 beats classic on a_all (0.036), borderline on a_her (0.051); raw (a) shows no language
beating classic. By regime: in replicator worlds no language beats classic (1021 a_all 0.033, n 7);
in no-replicator worlds every label 0/2 language "beats" classic (MW 0.003-0.032) because classic's
7 such worlds (collapsed copying) sit below the point null (real 7, null 13), as do 2010's 23 (real
1, null 12): in collapsed worlds the point null, which keeps exact copying, out-innovates the real
run. 2010 is below its point null overall (5/26 above).

### Step-matched pass (secondary; 13 Dec 2026; `l2r3/steps`, point-mutation null)

All languages windowed on 0-2M steps (classic's windows: 1010 identical to the gen pass). Fine copy
is then at about half classic's generations. Survival on steps to 2M (`l2r2/survival_steps`,
rebuilt curves) equals the 11 Dec table exactly: 1010 28, 2010 27, 2001 24, 1111 20, 2000 19,
2100 12, 1021 11, 1120 6; all 8 p 1.7e-7; vs 1010 only 1021 (0.035) and 1120 (0.0012) differ.
Surviving worlds at 2M including extra seeds: 1111 20, 2010 27, 1021 29, 1120 31, 2000 61, 2100 69,
2001 34. (b) identical to l2r2; one-sided MW vs 1010:

| lang | n | repl/no | a_all raw (MW) | a_all - point null, >0 (MW) | a_her - point null (MW) | b_all diff (MW) | b_her diff (MW) |
|---|---|---|---|---|---|---|---|
| 1010 | 28 | 21/7 | 18.0 | 17.0, 23/28 | 15.0 | 5.0 | 57.5 |
| 1111 | 20 | 14/6 | 25.0 (0.040) | 23.0, 17/20 (0.026) | 21.5 (0.026) | -10.5 (1) | 40.0 (0.92) |
| 2010 | 27 | 5/22 | 4.0 (1.0) | -1.0, 12/27 (1.0) | -1.0 (1.0) | -4.0 (1) | 1.0 (1) |
| 1021 | 29 | 7/22 | 32.0 (0.089) | 28.0, 22/29 (0.048) | 23.0 (0.060) | 4.0 (0.62) | 21.0 (1) |
| 1120 | 31 | 9/22 | 17.0 (0.63) | 15.0, 21/31 (0.38) | 11.0 (0.67) | 1.0 (0.82) | 13.0 (1) |
| 2000 | 61 | 41/20 | 13.0 (0.995) | 12.0, 59/61 (0.97) | 7.0 (1.0) | -5.0 (1) | 13.0 (1) |
| 2100 | 69 | 44/25 | 13.0 (0.994) | 12.0, 61/69 (0.93) | 8.0 (0.99) | -2.0 (1) | 13.0 (1) |
| 2001 | 34 | 20/14 | 17.0 (0.89) | 13.0, 32/34 (0.88) | 9.0 (0.98) | -10.0 (1) | 8.0 (1) |

At matched steps 1111 beats classic on (a) (point null, a_all and a_her 0.026; raw 0.040) and 1021
on a_all (0.048); no language beats classic on (b), so none qualifies under section 5 on this axis
either. Fine copy is below classic on (a) at matched steps (half the generations). Its worlds are
mostly replicator-dominated at 2M steps (2000 41/20, 2100 44/25, 2001 20/14) and mostly not at its
generation-matched horizon (10/22, 14/24, 8/10), a shift towards exactly copied but not self-viable
dominants with time (different survivor sets: the extra deaths after 2M are not separated from it).

## Main comparison: replicator regime only, Holm across 7 (David, 13 Dec 2026; `holm.py l2r3 MODE`)

Each language vs 1010 within the replicator regime, one-sided MW, Holm across the 7 comparisons of
each readout; (a) against the point-mutation null, (b) against its own null; raw (a) also tested.
Regime split reported separately; no-replicator worlds described, not ranked.

Matched generations (primary): no language beats classic on any readout after Holm. Smallest:
a_all 1021 0.033 -> 0.234 (n 7), 2100 0.089 -> 0.533; a_her 1021 0.101 -> 0.706; b_all and b_her
every language below classic (raw p >= 0.94; classic b_all diff +9, b_her +66, others b_all -5 to
-58, b_her +18 to +42). Matched steps: likewise none (smallest a_all 1021 0.068 -> 0.479, 1111
0.136 -> 0.819; (b) raw p >= 0.97).

(14 Dec 2026: rerun with the viable-share regime rule, `RULE=vshare holm.py`: still no language
beats classic, gen or steps; see "Regime by viable share" below.)

Regime split (replicator / no-replicator among survivors), gen: 1010 21/7, 1111 14/8, 2010 3/23,
1021 7/21, 1120 9/21, 2000 10/22, 2100 14/24, 2001 8/10; steps: 1010 21/7, 1111 14/6, 2010 5/22,
1021 7/22, 1120 9/22, 2000 41/20, 2100 44/25, 2001 20/14.

No-replicator worlds are of two kinds. Collapsed copying (1010 n 7: exact share 0.19, 49 late A_w
species; 2010 n 23: 0.12, 17): little novelty, below the point null (a_all 7 vs 13; 1 vs 12).
Exactly copied but not self-viable dominants (label 0/2 languages: exact 0.92-0.96 in 1021, 2000,
2100; 0.66-0.73 in 1120, 2001; viable share 0; 200-460 late A_w species; 1111 n 8, viable 0.35):
a_all 15-26 against null 2-4, i.e. high sequence turnover among species that cannot copy
themselves (presumably partner-copied; not checked).

## L3 deferred (David, 13 Dec 2026)

No language qualified for L3 under section 5: none beats classic on both (a) and (b). In the main
comparison (replicator regime, one-sided MW vs 1010, Holm across 7) none beats classic on any
readout, at matched generations or matched steps; on (b) every language is below classic (raw
p >= 0.94). Before the regime split and Holm, only 1021 beat classic on (a) (point null, a_all,
p 0.036), never on (b).

The fallback in section 5 (continue classic, the York point 2010 and the top 2 by (b) to 10M "so
the conclusion rests on 10M as Part B's rule requires") was not run: L3 is deferred by David's
decision of 13 Dec 2026. This departs from the spec, which runs the fallback whenever no language
qualifies. The L2 conclusion therefore rests on the matched-generation horizon (classic 2M steps,
fine copy ~4.45-4.64M), not on 10M. Reason for deferring (David): No language met section 5's rule
(beat classic on both (a) and (b) within the replicator regime, after Holm). The fallback run would
only have confirmed that negative. The main new result, cross-family hypercycle networks in
label-0/2 languages, isn't what L3 was designed to test, so a follow-up should target it directly.
Which (b) would rank the fallback's top 2 also stays open (b_her: 1111, 1021; b_all: 1021, 1120).

## Who copies whom in the label 0/2 no-replicator worlds (13 Dec 2026; `roles.py`, `xfam.py`)

Late window at matched generations, placed copies (copies.tsv) of the abundant (late A_w) species,
credited to the active species whose code made them (the copied species is the template in 96-99%
of copies). Same family = copier within normalized edit distance 0.25 of the copied species. Copy
graph: edge Y -> X if Y made >= 5% of X's copies; cycles = strongly connected components >= 2.
The no-replicator worlds are of three kinds (medians):

| lang | kind | n | self | same family | other family | rare copier | exact share | largest cycle | reciprocal pairs |
|---|---|---|---|---|---|---|---|---|---|
| 1021 | network | 12 | 0.00 | 0.00 | 0.91 | 0.09 | 0.96 | 44 | 58 |
| 1021 | small | 9 | 0.07 | 0.01 | 0.01 | 0.52 | 0.10 | 2 | 1 |
| 1120 | network | 9 | 0.01 | 0.00 | 0.90 | 0.09 | 0.96 | 28 | 56 |
| 1120 | small | 9 | 0.33 | 0.13 | 0.06 | 0.20 | 0.15 | 0 | 0 |
| 1120 | fragmented | 3 | - | - | - | - | 0.07 | - | - |
| 2000 | network | 15 | 0.00 | 0.00 | 0.89 | 0.09 | 0.95 | 34 | 69 |
| 2000 | small | 5 | 0.36 | 0.39 | 0.02 | 0.18 | 0.38 | 0 | 0 |
| 2000 | fragmented | 2 | - | - | - | - | 0.09 | - | - |
| 2100 | network | 13 | 0.00 | 0.00 | 0.86 | 0.10 | 0.95 | 47 | 70 |
| 2100 | small | 8 | 0.35 | 0.20 | 0.02 | 0.42 | 0.28 | 1 | 3 |
| 2100 | fragmented | 3 | - | - | - | - | 0.08 | - | - |
| 2001 | network | 5 | 0.00 | 0.00 | 0.82 | 0.09 | 0.95 | 29 | 54 |
| 2001 | small | 4 | 0.32 | 0.23 | 0.03 | 0.42 | 0.33 | 2 | 6 |
| 2001 | fragmented | 1 | - | - | - | - | 0.08 | - | - |

The "largest cycle" and "reciprocal pairs" columns count species, from all placed copies pooled over
the late window. (**Corrected 14 Dec 2026:** species-level; at the family level the cycle is two families: see "Networks at the family level" below.)

- Network worlds (>= 200 abundant species; 54 of the 98): no self-copying; 82-91% of copies made by
  an abundant species of another family; every world but one has a copy cycle, the largest
  28-47 species, with 54-70 reciprocal pairs (**Corrected 14 Dec 2026:** species-level; at the family level the cycle is two families: see "Networks at the family level" below.) Copying is exact (0.95-0.96). These are cross-family
  copying networks: the dominants are copied by partners, not by themselves.
- Small worlds (< 200): inexact copying (exact 0.10-0.38), self and same-family copying and rare
  copiers, few cycles: partial collapse, as in classic's and 2010's no-replicator worlds.
- Fragmented worlds (9): no species reaches the A_w threshold in the late window (~3M placed
  products, exact share 0.07-0.09): collapsed copying; regime "no-replicator" by default (no top
  species). The earlier description of label 0/2 no-replicator worlds as "exactly copied, not
  self-viable" holds for the network kind only.

Example, 2100 w229 (network; 422 abundant species): two families copy each other. A long family
(58-59 symbols, `HHSLZUEUW...J>P$=+J+P?W>$$...OYHOB`) and a short one (46-49 symbols,
`UUEYPGRH...J>P$=+J+P?>$BLUBO%}POYHOB`); each top species gets 70-90% of its copies from members of
the other family (edit distance 21-23), none from itself. The second most abundant species is
`$OYHOB` (6 symbols), copied by both families (a parasite). Largest cycle 47 species, holding 46% of
the copies; 55 reciprocal pairs. At the family level (exact copies, late window at matched
generations): one reciprocal pair of families, a 2-family cycle of 12 species holding 79% of the
abundant molecules.

## Network as a third regime (David, 13 Dec 2026; `classify.py`, `track.py`, `regab.py`; `~/gpuruns/lang/{regime,track}`)

Regimes of surviving worlds, matched generations, late window (thresholds mine, fixed before
looking at (a)/(b)): **replicator** = top late species viable (as before); **network** = not
replicator, exact-copy share >= 0.5 and >= 50% of the copies of abundant species made by an abundant
species of another family; **collapsed** = the rest (including fragmented worlds). Same copy
crediting as `roles.py` (all surviving worlds, 1010 and 1111 included).

Regime split, replicator / network / collapsed:

| 1010 | 1111 | 2010 | 1021 | 1120 | 2000 | 2100 | 2001 |
|---|---|---|---|---|---|---|---|
| 21/0/7 | 14/1/7 | 3/1/22 | 7/12/9 | 9/10/11 | 10/13/9 | 14/12/12 | 8/4/6 |
| 22/0/6 | 16/1/5 | 3/1/22 | 7/13/8 | 7/11/12 | 10/13/9 | 12/12/14 | 6/4/8 | (viable-share rule, 14 Dec 2026; below)

- **Classic forms no networks** (0 of 28); 1111 and 2010 one each (1111 w30, 2010 w59). Networks are
  a label-0/2 phenomenon: 51 of the 53 network worlds. Network medians: 320-390 abundant species,
  self-copying 0.00-0.01, other-family copies 0.84-0.91, exact 0.95-0.97, largest cycle 27-48,
  54-76 reciprocal pairs (**Corrected 14 Dec 2026:** species-level; at the family level the cycle is two families: see "Networks at the family level" below.) (Network counts differ by 1-2 from the `roles.py` table above, which
  used >= 200 abundant species instead of the copy-share rule.)
- **Caveat on "collapsed":** it is not homogeneous. 11 worlds in it copy exactly (share >= 0.9) with
  substantial self-copying (0.18-0.64) but a non-viable top species: 1010 w40, 1021 w91, 1111 w3, w5,
  w27, w48, w50, 2000 w71, w182, 2001 w48, 2100 w243 (5 of 1111's 7). Another 11 have exact share
  0.5-0.9. These are mixed self- and cross-copying worlds, not collapse; the label is kept as fixed
  and flagged rather than redefined after seeing (a)/(b). (14 Dec 2026: under the viable-share rule
  below, 6 of the 11 become replicator worlds: 1010 w40, 1021 w91, 1111 w3, w48, 2000 w71, 2001 w48.)

**(a) and (b) by regime** (matched generations, point-mutation null for (a); median real / null /
per-world diff, worlds above null; Wilcoxon real vs null where n >= 5):

| lang | regime | n | a_all | a_her | b_all | b_her |
|---|---|---|---|---|---|---|
| 1021 | network | 12 | 47/1 +45, 12/12 | 39.5/1 +35.5, 12/12 | 29/11.5 +17, 11/12 | 24/0 +24, 12/12 |
| 1120 | network | 10 | 34.5/1.5 +33, 9/10 | 25.5/1.5 +23, 9/10 | 25.5/9.5 +18, 9/10 | 22/0 +22, 9/10 |
| 2000 | network | 13 | 28/2 +24, 13/13 | 20/2 +19, 13/13 | 12/12 +2, 9/13 (p 0.37) | 10/0 +10, 13/13 |
| 2100 | network | 12 | 30.5/2 +27, 12/12 | 23.5/2 +22.5, 12/12 | 14.5/11 +4.5, 7/12 (p 0.23) | 11.5/0 +11, 12/12 |
| 2001 | network | 4 | 29.5/1.5 +27.5, 4/4 | 22/1.5 +20.5, 4/4 | 7.5/6 +0, 2/4 | 6/0 +6, 4/4 |
| 1111 | network | 1 | 28/8 +20 | 17/8 +9 | 8/13 -5 | 7/2 +5 |
| 2010 | network | 1 | 45/9 +36 | 29/9 +20 | 2/14 -12 | 1/0 +1 |
| 1010 | replicator | 21 | 24/3 +22, 21/21 | 21/3 +19, 21/21 | 73/69 +9, 12/21 (p 0.31) | 73/13 +66, 21/21 |
| others | replicator | 3-14 | 21-36 / 0-3, all above but 1 (1111) | 16-27 / 0-3, likewise | 24-45 / 53-98, -5 to -58 | 20-45 / 4-13, +18 to +42 |
| all | collapsed | 6-22 | mostly below null (1111: 15/3 +9) | below | ~null | +0.5 to +18 |

Network worlds score high on (a) (a_all 28-47, all above the point null; median diff above classic's
replicator +22 in every label-0/2 language with n >= 10) and above their own null on b_her
(+10 to +24, every world but one), with b_all above null in 1021 and 1120 (p <= 0.004) and near null
in 2000 and 2100. Their (b) nulls are low (b_all null 6-12 against 53-98 for replicator worlds)
because the (b) null scales with L_w and G_w. Not ranked against classic (described, not ranked, as
decided for no-replicator worlds); a ranking would also face the heterogeneity of "collapsed" above.

**Is it a hypercycle?** 2100 w229, `smol-react --lang 2100`, 10 seeds, mutation off: two long-family
(s157166, s120143, 58 symbols) and three short-family species (s145228, s176470, s100739, 47-48),
every ordered pair and each with itself. Every long x short pair copies its partner exactly, both
ways, 10/10; every same-family pair and every self-pair unbinds after 6 steps with no product, 0/10.
By Stepney & Hickinbotham (2021) each cross pair is a mutual pair, neither member self-replicating:
a two-member hypercycle, and at the family level a two-family hypercycle. Part B's F2 removal test
not done.

**When it forms and whether it persists** (`track.py`, 50k bins; "two-family" bin = top two families
hold >= 50% of abundant molecules and >= 50% of copies are cross-family; onset = first of 4
consecutive two-family bins):

| world | onset | two-family after onset | before onset |
|---|---|---|---|
| 1021 w34 | 400k | 33 of 35 bins | self-copying 0.4-0.5 until 300k, then 0 |
| 1120 w163 | 500k | 32 of 35 bins | self-copying 0.3-0.7 until 500k |
| 2000 w174 | 1.45M | 58 of 68 bins (to 4.8M) | self-copying 0.4-0.7 until 1.4M |
| 2100 w229 | 1.95M | 51 of 58 bins (to 4.8M) | self-copying 0.4-0.7 until 2.05M |

In all four the world starts with self-copying (the seed's lineage: leaders `WWGEWLHHHRLU...`, then
`HHHRLUEUWJJ...`), and the network forms when self-copying drops to 0, abruptly (within 1-3 bins). It
then persists with brief dips, while the families' leading sequences keep changing (turnover inside
a stable two-family structure, consistent with the high (a)). One exception: 1120 w163 reverts at
2.1M (just past its matched horizon, 2.07M): self-copying 0.46-0.55, cross 0.04-0.20, two families
of one lineage (`EWLHHREWWKR...`, 27-30 and 82-83 symbols). So a network can be replaced by a
self-copier; 1 of 4 within the tracked span.

### Sensitivity: viability of the exact-copying "collapsed" worlds (13 Dec 2026; `viasens.py`, `~/gpuruns/lang/viasens`)

The 11 worlds above (exact share >= 0.9, non-viable top species), top 3 late species (late A_w
molecules summed over windows n-5..n-1, as in `ab`), each reacted with itself, mutation off, seeds
1-10 (`smol-react --self`); a pass is the viability rule per reaction (ends normally, an exact copy,
>= 3 exact molecules out); viable = >= 8 of 10. No relabelling: sensitivity only.

- **None reclassifies:** the top species fails 0/10 in all 11 (every result is 0/10 or 10/10).
- But in all 11 a species passing 10/10 is 2nd or 3rd (3.6-12.4% of late abundant molecules, close
  to the top's 4.4-12.8%; e.g. 1010 w40: top `$U?>DCK=^A` 0.128, 2nd, viable, 0.124). The tops are
  mostly short (3-15 symbols in 7 of 11, e.g. `$=?>$`) or non-viable relatives of the replicator
  (29-41 symbols). These are replicator worlds whose most abundant species is a parasite or a
  non-viable mutant; under a "viable species among the top 3" rule all 11 would be replicator worlds
  (1111's split would become 19/1/2).

### Just before onset: self-copiers fall first, or cross-copiers rise first? (13 Dec 2026; `preonset.py`, `~/gpuruns/lang/preonset`)

10k bins over onset - 300k to onset + 150k: absolute copies of abundant species by copier, and molecules
of self-copied vs cross-copied abundant species (>= 50% of their copies in the bin by themselves / by
another family). Change points read by eye.

| world | cross-copying rises | self-copying falls | order |
|---|---|---|---|
| 1021 w34 | ~2k -> 4-7k copies/bin at 220-230k, 11k by 270k | ~10k -> 6k at 250k, 3k at 260k, ~0 by 300k | cross first (~30k earlier) |
| 1120 w163 | ~4-5k -> 8.5k at 360k, 11.5k at 400k | 11-15k -> 5-6k over 280-320k (with a same-family phase, 2.5-6.6k/bin, 290-350k), 0 at 540k | self first (~80k earlier) |
| 2000 w174 | 2.6k -> 5.0k at 1.21M | 3.8k -> 1.5k at 1.22M, 0 at 1.36M | together (one bin) |
| 2100 w229 | 1.3k -> 2.6k at 1.83M, 5.6k at 1.91M | 7k -> 4.6k at 1.81M, 3.5k at 1.82M, 0 at 2.06M | together (self ~20k earlier) |

No single order: 1 cross-first, 1 self-first, 2 within 1-2 bins. Common to all four: (i) cross-family
copying is present well before onset (13-35% of copies for 100k+ steps; in 2000 w174 cross-copied
molecules already match self-copied ones 300k before onset); (ii) the population never collapses
(2.3-9k molecules per bin throughout): the cross-copied families replace the self-copier molecule
for molecule, not by refilling an emptied world; (iii) after the switch, self-copying lingers at low
levels for 50-200k steps before reaching 0.

## Regime by viable share, as T2 (David, 14 Dec 2026; `reclass.py`, `holm.py RULE=vshare`; `~/gpuruns/lang/regime2`)

Both experiments now use one rule, adopted in T2 after Gemini's review of its batch-1 analysis:
**replicator** if >= 50% of the late A_w molecules belong to viable species. That is `ab.tsv`'s
`viable_share`, lang_readouts' abundance-weighted share, with smol-screen --viability in the world's
language. It was "the single most abundant late species is viable". Network and collapsed are
unchanged (classify.py's copy shares). No new reactions were needed.

- **Gen pass:** 15 of 222 surviving worlds change regime. Replicator 86 -> 83, network 53 -> 55,
  collapsed 83 -> 84. Per language (replicator/network/collapsed): 1010 22/0/6, 1111 16/1/5,
  2010 3/1/22, 1021 7/13/8, 1120 7/11/12, 2000 10/13/9, 2100 12/12/14, 2001 6/4/8.
  - Into replicator: 1010 w40, 1111 w3, w48, 1021 w91, 2000 w71, 2001 w48 (the exact-copying
    "collapsed" worlds of the caveat above, viable share 0.52-0.63).
  - Out of replicator: 1021 w118 and 1120 w63 become networks (viable share 0.33). 1120 w220,
    2000 w130, 2100 w269, w317, 2001 w34, w44, w56 become collapsed (viable share 0.46-0.49:
    tops viable, but most molecules not).
- **Steps pass** (replicator or not only; classify.py's copy shares exist for gen only): 26 worlds
  change. Replicators 161 -> 153.
- **Main comparison unchanged:** within the replicator regime no language beats classic on any
  readout after Holm, gen or steps.
  - Smallest gen: a_all 2001 0.034 -> 0.239 (n 6), 2100 0.063 -> 0.376. Before: 1021 0.033 -> 0.234.
  - Steps: 1111 a_her 0.094 -> 0.658.
  - (b): every language below classic, as before.
  - `regime2/holm_vshare_{gen,steps}.txt`.
- **(a)/(b) by regime** (`regab.py regime2/gen l2r3` -> `regime2/regab_vshare.txt`): the network
  rows barely move (1021 n 13: a_all 46/1 +44, 13/13; 1120 n 11: 34/2 +33, 10/11; others as above).
  The "collapsed" group is now more uniformly collapsed. 1111's collapsed n is 5; 1010's 6 sit
  below the point null (4.5 vs 22.5).

## Networks at the family level (14 Dec 2026; `experiments/tango/net_family.py` and `net_track.py` on main; `~/gpuruns/tango/t2net`)

This corrects the species-level cycle sizes above (28-47 species, 54-76 reciprocal pairs, and the
w229 example).

**Method** (fixed before looking; the same code as T2's R0 networks):
- Copy graph between families (single linkage at 0.25) of the abundant species.
- Exact copies only: product identical to a reactant. copies.tsv does not say which strand R read.
- Measured at three single time points spanning the late window at matched generations: b[n-5],
  the midpoint, and b[n]. The copy window is 2% of the late window (10k steps for classic-speed
  languages, about 23k for fine copy).
- Edge F -> G if F made >= 5% of G's exact copies; median over the three points.
- A first pass measured every world at T2's 1.5M/1.75M/2M steps instead. That is before the late
  window for the fine-copy languages, whose networks often form after 2M (2100 w229 at 1.95M), and
  it reported only 36/53 worlds with a cycle. It is superseded.

**The 55 network worlds** (viable-share rule; 53 under the old rule):

| measure | L2 networks (55) | T2 R0 networks (42) | p (MW) |
|---|---|---|---|
| largest cycle, families | 2 [2, 2]; 53/55 >= 2, 1 >= 3 | 2 [2, 3]; 39/42 >= 2, 14 >= 3 | 0.0014 |
| its species / molecule share | 10 [8, 13] / 0.64 | 12.5 [9, 17] / 0.55 | 0.024 / 0.013 |
| reciprocal family pairs | 1 [1, 1] | 1 [1, 2] | 6e-5 |
| families among abundant species | 7 | 6 | 0.92 |
| exact share of copies / cross-family share of exact copies | 0.995 / 0.79 | 0.999 / 0.49 | 0.46 / 7e-10 |
| abundant species | 359 | 180 | 8e-15 |
| a_all - point null | 31 [23, 39] | 2.5 [0, 7] | 8e-16 |

- **Every L2 network is a two-family hypercycle at the family level**, as found by hand for 2100
  w229. Exceptions: 1021 w9 has 3 families; 2001 w63 has no family cycle at these points (cross
  share 0.34); 2000 w211 forms its 2-family cycle between the first and second points (no popdy sample at its b[n]).
- The species-level "cycles of 28-47" are the members of the two families copying each other.
- **Formation** (`net_track.py`, L2's 50k-bin rules over the whole run; 55 worlds):
  - Onset in all 55 (median 1.1M steps).
  - Self-copying is high until the network appears: median 0.48 over the 4 bins before cross
    copying passes 0.5. Cross copying then takes over within a bin: cross first 32, together 12,
    self first 11.
  - The population dips below half in 10.
  - T2's R0 networks differ. Self-copying has usually gone before the network forms (median 0.04;
    self first 18/42, Fisher p 0.024 against L2). Only 24/42 reach onset, and the population hardly
    dips. Same two-family structure, a different route. Details in `experiments/tango/TANGO_PLAN.md`
    on main.
