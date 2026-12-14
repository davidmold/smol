# What we've learned

In roughly the order it was found, each section kept as written, with later corrections added
and dated rather than overwritten. The current verdicts are in `docs/README.md`. "Survival" means
still alive at 1M steps unless stated.
Most batches use the same 40 seeds (RANDSEED 18018, 19019, ... 57057) on a 125x100 grid.

## The chemistry in brief

- 33 symbols: 26 letters (no-ops; runs of them are labels) and 7 opcodes `$ % ^ ? } > =`.
  A letter's complement is 13 places on (A<->N, B<->O, ..., R<->E, F<->S). Opcodes are their
  own complements.
- Two neighbours bind with a probability set by a Smith-Waterman alignment of one's complement
  against the other; in practice everything binds through 2-5-symbol matches, and short exact
  matches bind with probability 1. The molecule whose aligned region starts later becomes the
  **active** and runs its code from the alignment start; the other is the **passive**.
- Pointers I (instruction), R (read), W (write), F (flow), each on either string.
  `^X` toggles a pointer's string (A=I, B=R, C=W, otherwise F); `>X` moves a pointer to F;
  `$label` searches; `?` tests; `=` copies one symbol (with mutation); `%` cuts; `}` ends.
- Grid cells hold one molecule; molecules never move; copies go to a random empty neighbour
  or are lost. Decay 0.0005 per step; a bound pair dies together (old rule, kept).
- Full rules: the specification document (see README).

## 1. The baseline over its first 1M steps (Oct 16-17)

- **One sequence transition, then parasite turnover (to 1M).** In every run the 64-symbol seed replicase is replaced by
  one shorter family of 27-32 symbols (between 29k and 259k steps), which holds to the end.
  After that almost every new family is a parasite (1-16 symbols, copied by others, copying
  nobody). A second replicator family is rare and late (731k, 884k, 971k in 3 of 6 runs,
  never above 11%).
- **Novelty against drift: the original conclusion does not survive the corrected null.**
  Rechecked 24 Oct (`experiments/novelty/`) on the 24 surviving baseline runs, rerun to 1M with
  placement logging (identical runs: same seeds, byte-identical population files). The null
  calibrated from *placed* new species has about a third of the old null's rate of new
  sequences, and then real runs produce **more** new families than drift, not fewer (new
  families per window from 400k-1M: real 4.7-6.7, placed-calibrated null 2.2-3.1, old
  registered-births null 5.1-11.9). Families present: real 12.6-14.7, placed null 13.7-14.3. So
  the drift comparison depends entirely on calibrating the supply of new sequences, and with the
  correct calibration selection *raises* family turnover in these runs (consistent with
  replicator-parasite churn) rather than suppressing it. The old text follows for the record.
  Sequence-family novelty per 100k-step window, against a
  neutral drift null with the same population, turnover and rate of new sequences:
  new families fall 6.4 -> 2.8 in the real runs while the null rises 3.2 -> 11.5; families
  present fall 14.1 -> 10.3 against 11.8 -> 27.7. Families = edit distance <= 0.25.
- **Families are functional.** Reaction-probe profiles overlap 0.59-0.86 within a family,
  0.15-0.38 between families.
- **Survival is close to a coin flip**, 50-60% whatever the rules (baseline `pr0`: 24 of 40).
  Any comparison needs 40 or more seeds.
- **Replicators live on a knife edge over interruption.** A 30-symbol copy takes ~90 steps.
  Independent decay (each partner rolls separately, so reactions break twice as often) killed
  16 of 17 seeds.
- **Binding is not where parasites win.** Replicators copy parasites almost as readily as kin
  (33% vs 38% exact-copy rate). The template has no moves, so no arms race can start.
- **A mechanism can be real and not matter.** The old code's partner-choice bias and turn rule
  caused a dramatic collapse in one seed but made no difference to survival across 114 seeds.
- **Classify by function, not shape**: roles come from the copy log and the reaction probe.

## 2. Strand displacement (Oct 18): harmful as built

A free molecule may break into a reaction (`DISPLACE`). Survival fell as the rate rose:
15-16, 11, 8-10, 0-1, 0 of 40 at rates 0.01, 0.03, 0.1, 0.3, 1.0 (baseline 24). Survivors were
no more novel. `DISPLACE_RESTORE` (undo what the abandoned reaction wrote) separated the
causes: copies were written onto the copier's own tail, so break-ins left it damaged. Restore
lifted survival at 300k from 0 to 8 of 20 at rate 0.3 and 0 to 3 of 20 at 1.0. Damage dominates
at moderate rates, interruption at high rates.

## 3. Binding rule (Oct 18): no clear effect

`BIND_T 3` (P = 1 - exp(-score/3), so longer matches bind more strongly): 17 of 40 survived
against the baseline's 24, within the run-to-run noise at 40 seeds, and replicators still
shrank (`bindT3`, run on chasca). `BINDLEN` lowers binding about equally for every pair.

## 4. Two-sided reactions (Oct 18): deadlock

With `TWOSIDED` both partners run code. Two replicators each copy the other's string onto
their own tail, so each string grows exactly as fast as it is read; reactions run to the
2,000-symbol limit with no product and the grid dies out. Same root cause as displacement.

## 5. Copy strand (Oct 18): robust but more convergent

`STRANDCOPY`: copies are built on a separate nascent strand; the template must be the partner;
`%` releases the strand. New seed `RERERERE^BQQ$=?>%}` (18 symbols).
- `strand0`: 27 of 40 survived. `strandTS` (with TWOSIDED, deadlock gone): 40 of 40.
- Evolution became *more* convergent: last-window novelty 0.6 and 0.2 new families against
  drift nulls of 3.7 and 3.1. Replicators shrank to a median 13 (strand0) and 9 (strandTS).
- `strand0` is the baseline for every copy-strand experiment.

## 6. Evolved seeds and the cross pair (Oct 18)

Seeding with replicators evolved in the baseline: `evo57` (code-first, 26 symbols) 34 of 40,
`evo21` (letter prefix, 28 symbols) 24 of 40, against the baseline's 24. A designed
**cross-replicating pair** (A copies only B, B copies only A; `designs/cross.txt`) survived
**40 of 40** and kept its length (median 38 vs 39 at the start), with both types in the top
three at 1M in 32 of 40. Its novelty was lower than the baseline's (2.4 vs 4.7 new families).
The only design so far that held its length.

## 7. Spontaneous partnerships (Oct 19-20)

Obligate mutualisms evolve on their own in the copy-strand chemistry (cf. Barricelli's
symbiogenesis). These obligate partnerships are two-member hypercycles in the York terminology
(Stepney & Hickinbotham 2021, ALife: mutual replicators, neither of which replicates itself).
- In small `strand0` runs: **borrowers** with no `=` of their own, which use `^A` to run the
  partner's code. Present in 27 of 27 survivors, established at a median of ~160k steps,
  arising from a truncated fragment plus a `^B`->`^A` mutation. Tool: `tools/partners.py`.
- In `big/strand_400x300`: **complementary-prefix twins**, e.g. `RE^BQQ$=?>G}` <-> `ER^BQQ$=G?>G}`:
  zero self-copies, ~80-90k copies each way per 20k steps. ER-ER can't bind; RE-RE gets stuck.
- By 0.9M steps in the same run: 65% of exact copies happen inside two-way pairs, only 3% are
  self-copies. Top pair `S^BO$=J?>G}` <-> `F^O>` (~2.1M copies each way, no self-copies):
  `^O` moves the flow pointer to the partner and `>` jumps into its code. Nearly half the
  copy-strand population lacks `=`, and most of those are partners, not passengers.
- The pair together is ~15 symbols, no longer than the seed: a cheaper division of labour,
  not added complexity.

## 8. Gene and machine: a von Neumann constructor (Oct 19)

`TRANSLATE`: with `^C` toggling the unused W pointer, `=` reads letter pairs through a balanced
676->33 codon table and writes the translated symbol (opcodes pass through). Seed: gene G
(100 letters, does nothing as code) + machine M (42 symbols) that copies G blind and
translates G into a new M. Tool: `smol-codon` (encode/decode/table). Design files
`designs/gm.py`, `gm.txt`, `gm.conf`.
- `gm` (G+M alone): survived 40 of 40, G length stable (94-102 letters).
- `gmc` (G+M with 25 plain copiers 36 cells away): G+M survived in 0 of 40. Copiers win on
  speed and space.
- Seed 28028 crash: a `^S$S` parasite exploited mid-code binding plus opcode passthrough in
  translation; a `^F`->`^L` resistance mutation then evolved. `TRANSLATE_STOP` (a non-pair is a
  stop codon) closes the passthrough; a 40-seed run with it has not been done.

## 9. Damage and "cells" (Oct 19)

`DAMAGE`: each symbol of every molecule is replaced at random with a small chance per step
(an environmental hazard). The idea: in biology the machine's robustness, not its speed, is
its advantage. Then a "cell": a cell-cycle machine M (`designs/cell.py`, 44 symbols) that holds
its gene G while copying and translating it, with `DAMAGE_SHIELD_BOUND` protecting molecules
inside a reaction.
- Plain copiers tolerate damage up to ~3e-4; shielded cells die at 1e-4.
- The cell lost to copiers at every damage rate tried (`dmg/`, `cell/`, `cellhi/`).
- David's steer at this point: having copiers is fine; the goal is open-endedness, not making a
  chosen design win. Fewer, bigger, longer runs with a live viewer.

## 10. Big worlds (Oct 20)

One run each on 400x300 (120,000 cells, 9.6x the area), still running.
- **Sturdier, not more inventive.** Classic at 1M: 8,992 species alive, 365 effective species
  (inverse Simpson), top species 1.5%, against 200-900, 10-40 and 10-30% in small runs. No crash
  so far, against ~40% extinction in small worlds. But the families are the ones small runs
  produced.
- **Novelty per area is unchanged.** Scored per 100x100 block (about one small world),
  counting a family as new only if unlike anything abundant anywhere in the grid 100k steps
  earlier: 1.8-4.0 new families per block per 100k, against 2.1-3.1 per small run scored the
  same way. Whole grid ~30 per 100k, about 12 small worlds' worth. Only 800k-1.2M could be
  scored per block (positions come from checkpoints, of which 5 are kept).
- **The novelty metric is not scale-free.** At 60k-100k molecules no species in the drift null
  reaches the 1% bar, so the whole-grid null is empty after 300k. Big worlds need per-block
  scoring.
- **Chemistries diverge.** Classic stays with self-copiers (53% of copies; 3% go to code-less
  molecules; mean length ~28). Copy strand goes to partnerships (65% of copies in two-way pairs;
  mean length ~10). The gradient run has fewer pairs (41%), more self-copying (18%) and about a
  third of the uniform run's effective diversity; copy code is least common in the warm middle.
- The classic chemistry needs the original 65-symbol replicase; the short copy-strand seed
  dies within 15k steps without `STRANDCOPY`.
- Taken together: the "bigger worlds" leg of the clean negative, supporting the
  expensive-ratchet view (one run per condition).

### 10b. The big runs to ~10M steps (analysed 24 Oct; `experiments/big/`)

Copy logs in these runs are attempts (they predate `OFFSPRINGLOG`). Measures: `copy_mix.py`
(exact copies by kind, 20k-step window before each 0.5M), `length_traj.py`, `assay.py` (top 12
species reacted pairwise every 1M).

- **Copy strand, uniform:** the partnership ecology persists for all 10M steps. Mutual copying is
  52-71% of exact copies throughout; one-way copying (templates copied but not copying back) falls
  from ~30% to ~15%; templates without copy code fall from ~50% to ~25-30%; self-copying rises
  from ~3% to 20-29% after 2M. Among the top species, parasitic cross-pairs fall from 0.51 at 1M
  to 0-0.12 from 6M. Lengths stay ~8-10 (median).
- **Copy strand, gradient:** similar but more parasitic: mutual 55-68%, one-way ~30%, self 5-15%;
  median length drifts down from 11 to 5-6.
- **Classic: a late transition to longer, processive replicators.** Until ~3M the classic world is
  as before (self-copying 55-62%, one-way ~31-35%, median length ~30). Between 3M and 4.5M copying
  collapses and recovers, and from 4.5M on: self-copying 94-96%, one-way 4-6%, mutual ~0; median
  length rises from ~30 to 60-75 (90th percentile 100-260); the population is extremely diverse
  (top 12 species are 3-4% of molecules). The new replicators (e.g.
  `EKM>BHCOM^$EOC>C%M$==C=?H>PFYPBXCOPB$E>`, ~40 symbols) **do not finish their reactions**: in the
  probe one binding makes copy after copy of the partner (46 exact copies in 5,000 steps, about
  one per 110 steps) and is still running at the step limit. This processive (amplifying) mode of
  reproduction did not appear in any small run or in the published runs, and it is the first
  sustained increase in molecule length we have seen. One run.
- **How it arose** (`mix_classic_100k.txt`, `top_classic.txt`: top species every 100-500k,
  self-reacted in the probe):
  1. To ~3.0M the world is ~26-symbol self-replicators (`??>C$BU^BQ>C$=?W>F$B%R}XHO`): one copy
     per ~100-step reaction.
  2. 3.1-4.0M, a crisis: a family ending `...^B>C%T$==?>` (doubled `=`, often with tandem repeats,
     31-63 symbols) takes over, together with the fragment `%T$==?>`. None of them makes an exact
     copy of itself in the probe. Exact copying falls ~20-fold (2.1M to ~0.1M per 20k steps) and
     98-99% of what remains is one-way: templates copied by species they don't copy back.
  3. From ~4.15M, molecules from that family with a tripled copy (`...?Q>C%FTB$===?>^B...`,
     68-74 symbols) appear that copy processively (26-30 exact copies per 5,000-step reaction). By
     4.5-5.0M they and relatives (42-74 symbols) are among the top species, self-copying recovers
     to 0.8-0.95 of exact copies, and one-way copying drops to 2-6%.
  So the processive replicators came out of the parasitic family that had displaced the old
  replicators, not from the old replicators directly. This is the first observed case of a
  transition after the initial one, but it is a single run.

## 11. Side-on worlds: towards trees (Oct 20, exploratory)

`VERTICAL`: x is horizontal, y is height with the ground at the bottom; a copy can only go on
the ground or on top of an occupied cell; when a molecule decays, the column above falls by
one. Light makes reactions faster higher up (`RATE_MIN`/`RATE_MAX` by height) or comes from
exposure (`SHADE`: rate x0.5 per molecule stacked above). `DECAY_CHEM 10`: each symbol has a
random fixed stability weight (0.07-4.5 with seed 1; tough: J G ? C > =, fragile: F U } ^) and a
molecule decays at DECAY times the mean weight of its symbols. `DEPTH n`: n slices side by side.
All copy-strand chemistry.
- Without falling, column bases decayed and left a floating canopy. With falling, a 120x60
  world stayed a turf ~4 high, never used the light, and died at 547k.
- 400x12 (light spans reachable height): fills up, survives; the winner `SFSF^B$=?>}` is
  *fragile* (decay weight 1.78).
- With shading: in one seed of three the surface was stable junk (`RER`, weight ~0.45, capping
  155 of 400 columns) shading the copiers underneath, which keep copying it on top of
  themselves: a smothering lid, not a tree. Other seeds uniform. 400x12 shading run died at 379k.
- 5-slice slab with shading: spreads through all slices; one of three test seeds died; fragile
  molecules (weight 1.5-1.7) dominate again.
- Diagnosis: nothing yet rewards a molecule for what its copies do. A copier gains nothing from
  where its copies land and will copy whatever is next to it, including the lid.

## 12. The published runs, analysed with our tools (Oct 20)

The authors' archive has full snapshots every 20k steps of their 8 surviving 2M-step runs, and
their configs. Runs 1-4 use exactly our baseline config (125x100, 121 seeds in a block, DECAY
0.0005, MUTATE 0.0002). Details and numbers: `experiments/published/`.
- **Our reaction probe reproduces their reported reaction times** on their own evolved strings
  (run 2, self-reaction of the top species): 184, 263 and 225 steps at 600k, 680k and 1.5M
  against their 183, 262 and 224. Their parasitic share reaching ~0 at 1.5M in run 2 also shows.
  So the chemistry matches at the reaction level.
- **Over the first 1M, their runs and ours look the same** (medians across runs): 5-8k
  molecules, median length falling from 64 to ~25-30, top species ~26-35 symbols, 80-90% of
  same-species pairs self-replicating, 60-75% of productive cross-species pairs parasitic,
  reaction times 130-170 steps.
- **The change is in their second million, and it is in interactions, not length.** Parasitic
  share falls from ~0.7 to 0.31-0.55 (0.31 at 2M), mutual copying rises from ~0.3 to 0.45-0.69,
  reaction time rises from ~140 to 180-205 steps, and population from ~7k to ~10k. Median and top
  lengths do not rise (22-30).
- **Our runs past 1M (21 Oct).** The 24 baseline survivors continued to 2.5M (`runs/pr0x`):
  18 reached it, 6 died after 1M. The published configs rerun with the old rules (`runs/pub`,
  5 seeds each): 5 of 15 reached 2M (box 1/5, random pairs 3/5, slot 1/5; they had 8 of 20).
  Both show a **weaker version** of the published shift (medians across survivors):

  | | parasitic share | mutual share | reaction time | N |
  |---|---|---|---|---|
  | published, 1.0-1.1M -> 1.9-2.0M | 0.71-0.79 -> 0.31-0.56 | 0.21-0.29 -> 0.43-0.69 | 167-188 -> 162-184 (peak 205) | 8k -> 10k |
  | our baseline rules, 1.1M -> 2.4-2.5M | 0.70-0.78 -> 0.60-0.66 | 0.22-0.30 -> 0.34-0.40 | 136-184, no trend | 7.5k -> 10.7k |
  | published configs, old rules, 1.0-1.2M -> 1.9-2.0M | 0.66-0.78 -> 0.61-0.62 (0.44-0.47 at 1.5M, 1.8M) | 0.23-0.34 -> 0.38-0.39 | ~150 -> 178-206 | 9-10k -> 10.3k |

  Mutual copying rises and parasitism falls in all three, but less in ours, and reaction time
  rises only with the old rules. Length does not rise in any of them. Small numbers of
  surviving runs (5-18), so this is a direction, not a measured difference. Rechecked with
  COMPAT_DELETION in section 29: still no significant difference, still a weaker shift.
- Caveat: "parasitic" and "mutual" here are weighted by abundance and binding probability over
  the top 12 species (`tools/assay.py`); the paper's percentage is over observed reactions.

## 13. Partnership isolation (Oct 21-22)

Four obligate pairs from the big runs (`experiments/partners/pairs.txt`; in the probe neither
member binds its own kind and each copies the other), copy-strand chemistry, 125x100.
Batch 1 (`agg1.txt`, 256 runs, 200k steps) and batch 2 (`agg2.txt`, 464 runs).

- **Members alone die out** (0 of 16 runs); the pair alone fills the grid (40/40).
- **Mutation off, the pair is a stable ecology.** Beside an equal block of the plain copier, three
  pairs exclude it completely and g1 coexists (copier 15%). With a parasite the pair holds ~30%
  of the grid against ~70% parasite in all 40 runs.
- **Mutation on (200k), the original pairs become a minority** (4-27% of molecules), replaced by
  short fragments (s1-s3) or newly evolved ~15-symbol self-copiers (g1, and where the copier was
  present). 117 of 120 worlds survive. Whether descendants keep the partnership is not yet
  measured.
- **Invasion of a resident copier world from rarity is chemistry-specific.** s1 and g1 never
  establish (0/40): the copier can't bind s1, and copier-g1 complexes stall. s2 and s3 take
  over from 20 molecules (10/10, 8/10), the copier going extinct, but the invasion often crashes
  the whole world first (from 2 molecules: 5/10 and 8/10 worlds died). In the probe s2A is copied
  by the copier without copying back, and copier-s3A reactions never end, so copiers are
  parasitised or locked up. The copier never invades a pair world (0/40).
- **Bottlenecks:** cut to 1%, pair worlds survive 35/40 against the copier's 10/10; cut to 0.1%,
  4/40 against 1/10. Obligate pairs are only slightly more fragile.
- **Rescue:** with one partner removed, adding 20 back after 0, 2k or 5k steps restores the pair
  in 60/60 runs; after 10k in 5/20; after 20k in 0/20 (the remaining partner has died out).
- **Accessibility vs introduction** in evolving communities (strand0 replays, MUTATE 0.0002,
  150k steps after the checkpoint). A partnership counts as established if, in some 10k window,
  at least 30% of placed exact copies happen in mutual cross-species pairs (counts at a 10%
  threshold are in agg2.txt and are higher):

  | seed (orig. establishment) | checkpoint | replays establishing | own pair introduced | foreign s1 introduced |
  |---|---|---|---|---|
  | 18018 (110k) | 30k / 60k / 90k | 5/10, 6/10, 10/10 | 2/3, 2/3, 3/3 | 3/3, 3/3, 3/3 |
  | 20020 (70k) | 20k / 40k / 60k | 1/10, 4/10, 10/10 | 3/3, 3/3, 3/3 | 2/3, 2/3, 3/3 |
  | 23023 (100k) | 30k / 60k / 90k | 3/10, 2/10, 7/10 | 3/3, 3/3, 3/3 | 3/3, 3/3, 3/3 |

  Provisional reading: supplying pairs makes substantial mutual copying easier to obtain in the
  three tested communities, and spontaneous establishment becomes likelier as the community ages.
  That supports an accessibility limitation; it does not exclude establishment or persistence
  barriers, because the criterion counts any reciprocal pair reaching the threshold in one 10k
  window, not the introduced partnership persisting (the introduced sequences were still present
  at the end in 42 of 54 intro runs, but presence is not continued mutual dependence). 3 seeds.
- **What replaces the original pairs (24 Oct; `lineage_agg.txt`, `dep_agg.txt`).** Each species
  is assigned to the founder it descends from through template ancestry (`lineage.py`).
  - In the mutation-on runs at 200k, **the partnership persists through descendants**: in 90 of
    117 surviving runs at least half of all placed exact copies are made between the A and B
    lineages in both directions; same-species self-copies are ~0 for s1-s3. The molecules I had
    called "other" are mostly the borrower's own descendants: mutants that lost the jump (e.g.
    `F^OQ`, `F^OR`, `F^O` from `F^O>`), copied by the A lineage and making nothing (44-86% of the
    B lineage). The working core is carried by 1-5 effective species pairs. Exceptions: g1 is
    mixed (some autonomous copying), s2 with its parasite is dominated by the parasite lineage,
    and where the plain copier was present it persists alongside (15-36%).
  - **Removal tests on the evolved communities** (from 200k, mutation on, 50k more steps):

    | pair | unchanged | B lineage removed | A lineage removed | B removed, 20 of an evolved B added |
    |---|---|---|---|---|
    | s1 | 10/10 | 0/10 | 0/10 | 10/10 |
    | s2 | 10/10 | 7/10 | 0/10 | 9/10 |
    | s3 | 10/10 | 2/10 | 0/10 | 10/10 |
    | g1 | 6/8 | 4/8 | 0/8 | 5/5 |

    The B lineage is entirely dependent on A. The A lineage still depends on B in s1 and mostly
    in s3; in s2 and g1 it often survives B's removal, either by self-copying variants
    (`S^OF^B$=?L>}` in g1, `>$$^BQQ$=?>H}` in s2) or by a **new partnership inside the A
    lineage** (s3: `SE^BQ$=I?>G}` <-> `FS^BQ$=I?>G}`, complementary prefixes, zero self-copies).
    An evolved B descendant restores the partnership in 34 of 35 runs.
  - So under mutation the organisation is maintained by descendants rather than by the
    original sequences, with a fringe of passengers shed by the borrower lineage; the copier
    lineage sometimes carries standing variation that can replace its partner, either by
    becoming autonomous or by re-forming a partnership with itself.
- **Against the three possibilities** (hard to reach, can't invade, can't persist): for
  the tested pairs form self-maintaining, mutually dependent ecologies; mutual copying is
  provisionally easier to obtain when supplied (accessibility); against a resident autonomous
  copier, invasion depends on the chemistry of the encounter; under mutation the *original
  sequences* become a minority, but whether the *partnership* persists through their descendants
  is not yet established (next: ancestry plus removal tests on descendants). Whether
  partnerships accumulate further organisation is the open question.

## 14. Processive replicators: detection, screen, transplants, long small runs (Oct 24-25)

**Definition** (`tools/transition_scan.py`). A species is *processive* if, in a probe
self-reaction (mutation off, 5,000-step limit, `smol-react --self`), it binds itself and makes at
least 3 exact copies of itself in that one reaction; reaching the step limit alone does not
count. *Detection*: the first sampled step with a processive species of >= 20 molecules.
*Establishment*: processive species hold >= 10% of molecules for >= 3 consecutive samples. Every
species with >= 5 molecules is probed (up to 4,000 per sample), not just the most abundant; the
scan also reports cumulative placed (or attempted) copies, so emergence can be set against
reproductive activity as well as elapsed steps.

- **Validation on the big classic run** (every 500k, species >= 20 molecules): detection at
  3.0M (2 processive species, 0.1% of molecules: a `...%T$==?>` family member, i.e. the precursor
  was already present, rare, before the crisis), 0.7% at 4.0M, establishment at 4.5M (21%), and
  59-64% of all molecules from 6M on.
- **Screen of existing histories** (every 100k, species >= 5 molecules): no processive species
  in any of 87 runs: our 40 small baseline runs (0-1M), the 24 survivors continued to 2.5M, the
  15 old-rules reruns of the published configs (to 2M) and the 8 published runs (to 2M). All of
  these stop before the 3M at which the big world first showed them, so this is not evidence of
  a size requirement (time confound).
- **Transplants** (`experiments/processive/`, 123 runs of 300k steps, mutation on, 3 replicates;
  20 molecules in a cleared 5x5 patch; `tp_agg.txt`). Sequences: early processive E1, E2 (from
  5.0M; 42 and 50 symbols; 45 and 34 copies per reaction), mature M1, M2 (9.8M; 40 and 61
  symbols; 46 and 34), and an ordinary pre-transition replicator ORD (2.8M; 26 symbols; 1 copy).

  | recipient | E1 | E2 | M1 | M2 | ORD | resident only |
  |---|---|---|---|---|---|---|
  | empty 125x100 world | 3/3 (0.84) | 3/3 (0.80) | 3/3 (0.75) | 3/3 (0.87) | 0/3 | - |
  | 5 evolved communities (seeds 29029, 36036, 40040, 47047, 56056) | 15/15 | 14/15 | 15/15 | 15/15 | 0/15 | 0/15 |
  | evolved community seed21021 | 1/3 | 0/3 | 3/3 (0.42) | 1/3 | 0/3 | 0/3 |

  Cells: runs with processive species >= 10% of molecules at 300k (median final share). The
  communities are small classic worlds evolved for 2.5M steps (from `pr0x`). Processive
  replicators established in 64 of 72 community introductions, usually within 50-150k steps,
  reaching 42-88% of molecules; no control ever became processive. One community (seed21021)
  largely resisted (5/12). Descendants were tracked as processive species by the scan, not as
  the introduced sequence.
- **Reading:** once they exist, processive replicators need neither a big world nor an empty
  one to spread: they invade most evolved small communities from 20 molecules. So the open
  question is whether they can *arise* in small worlds and how often in big ones (below). A concrete hypothesis from the original
  history: the parasitic crisis through which they arose may usually destroy small populations.
- **Bug found and fixed:** runs resumed from an edited checkpoint with `GZIPLOGS` had two species
  files (the copied `species.tsv` and `species.tsv.gz` for new species), and the scan read only
  the first. The first transplant summary (no establishment in communities, "boom then bust")
  was an artefact of this and was withdrawn the same evening. `ckpt_edit.py` now writes the gz
  file when `GZIPLOGS` is on, and the analysis tools read both files.

- **Small worlds to 10M (25-26 Oct; `experiments/processive/scan_long/`).** Scored every 100k
  (species >= 5 molecules), from 2.5M for the survivors. All 38 runs are finished.

  | set | reached 10M | extinct (step) |
  |---|---|---|
  | `pr0xx`: 18 survivors continued 2.5M -> 10M | 13 | 5 (5.19, 5.53, 5.72, 6.08, 6.55M) |
  | `long`: 20 fresh runs 0 -> 10M | 8 | 12 (6 before 1.5M; 2.1, 3.1, 3.9, 6.0, 7.0M) |

  **No processive species reached detection (>= 20 molecules) in any run.** Processive species
  were seen below that, briefly, in three runs: long seed66066 at 3.3M (10 species, 0.7% of
  molecules), pr0xx seed44044 at 3.1M (1 species) and pr0xx seed21021 at 10M (3-7 species,
  0.3%, largest 16 molecules). The first two were gone at the next sample (100k later); the
  seed21021 sighting is the run's last observation, so its fate is unknown. That run is being
  continued to 13M with checkpoints every 50k (26 Oct). A finer scan of 9.0-10M (1,000-molecule
  samples every 20k, `scan_21021/`) shows the lineage appearing between 9.96M and 9.98M, with a
  33-molecule species at 9.98M: by the definition above that is a **detection** (>= 20
  molecules) in a small world, missed by the 100k-step scan; it is at 0.6-0.7%, far from
  establishment. **It then vanished:** 0.2% at 10.00M and none in any of the 102 samples from
  10.02M to 12.04M (`scan_21021/post10M.txt`). So the small-world lineages so far arise, reach a
  few dozen molecules at most, and are gone within ~50-100k steps.
- **Introduction size (26 Oct; all 270 runs; `experiments/processive/sizes.py`,
  `sizes_agg.txt`).** Clear the same 5x5 patch in an
  evolved community (pr0x at 2.5M), add N molecules of one sequence, run 200k steps with
  mutation; established = processive share >= 10% at the end. Cells: established / runs.

  | recipient | sequence | N = 1 | N = 2 (adjacent) | N = 5 | N = 20 |
  |---|---|---|---|---|---|
  | seed36036 (permissive) | E1 (big world, 42 symbols) | 2/12 | 10/12 | 6/6 | 3/3 |
  | | S66 (small world, 38) | 0/12 | 6/12 | 6/6 | 1/3 (3/3 persist) |
  | | S21 (small world, 95) | 0/12 | 5/12 | 4/6 | 3/3 |
  | | S44 (small world, 462) | 0/12 | 0/12 | 0/6 | 0/3 |
  | seed21021 (resistant) | E1 | 0/12 | 1/12 | 0/6 | 1/3 |
  | | S66 | 0/12 | 0/12 | 0/6 | 0/3 |
  | | S21 | 0/12 | 1/12 | 0/6 | 1/3 |
  | | S44 | 0/12 | 0/12 | 0/6 | 0/3 |

  "Established" here means a processive share >= 10% at the 200k endpoint, a looser test than
  the scan's (>= 10% for three consecutive samples); neither means takeover. S66 at N = 20
  persisted in all three permissive runs but crossed 10% in only one. Clearing alone (NONE)
  never produced processive replicators (0/6). Outcomes were mostly all or nothing: a single E1
  either took over (~87% of molecules within 40k steps; 2 runs) or was gone within 20k (10 runs).

  **Design caveat.** Every treatment clears the same 5x5 patch, so a single molecule starts
  with all eight neighbouring cells empty and must wait for residents to grow back into
  contact, while an adjacent pair has a reaction partner at once. This is a fair comparison of
  colonisation from different founding groups, but not of how a natural mutant fares: a mutant
  usually appears next to the molecules that made it. And every introduction uses the same
  location, so differences between recipients are partly differences between two local
  neighbourhoods.

  What the table supports, under this protocol:
  - **Founding group:** an adjacent pair clearly helps (E1 2/12 -> 10/12; S66 0/12 -> 6/12; S21
    0/12 -> 5/12), consistent with an encounter limit. For the small-world variants a pair
    succeeds about half the time, not usually.
  - **Genotype:** S66 and S21 can establish in a small world; S44 (462 symbols) never did. This
    does not show that length is the reason, or that S66 and S21 are as competitive as E1.
  - **Recipient:** a large difference between the two snapshots tested. seed21021 admitted 4 of
    132 introductions (4 sequences x 33; the 3 clearing-only controls aside), all E1 or S21 at
    N = 2 or 20. seed21021 at 2.5M is an ancestor of the 9.98M community in which S21's lineage
    arose and was lost, not the same ecological state.
  So these results narrow the possibilities but do not yet say why the natural seed21021 lineage
  failed in its actual surroundings. Next: introductions without clearing (replacing a resident),
  at several locations, into checkpoints near S21's emergence as well as at 2.5M, with the first
  encounters of each newcomer logged.
- **Introductions without clearing (27 Oct; `experiments/processive/natural.py`,
  `natural_agg.txt`, `natural_families.txt`).** One processive molecule replaces the resident of
  a randomly chosen occupied cell, or two replace that cell and its right-hand neighbour; nothing
  else is touched (a replaced resident's partner is freed). 16 locations per recipient, shared by
  both sequences and both N, so treatments are paired. The newcomers and their descendants are
  traced (`TRACESEQ`/`TRACEAT`). 200k steps, mutation on. Established = processive share >= 10%
  at 200k *and* the top processive species belongs to the introduced family (by its copy block:
  E1's `>C%TB$=E===?>`, S21's `>C$====?`). Cells: N = 1 / N = 2, out of 16 each.

  | recipient | E1 | S21 |
  |---|---|---|
  | seed36036 at 2.5M | 1 / 5 | 0 / 9 |
  | seed21021 at 2.5M | 3 / 4 | 2 / 3 |
  | seed21021 at 9.9M | 1 / 2 | 0 / 0 |
  | seed21021 at 10.0M | 0 / 3 | 0 / 0 |

  - **seed21021 at 2.5M is not a resistant community.** Over 16 random locations without
    clearing it admitted 12 of 64 introductions, against 15 of 64 for seed36036. The cleared
    single-location result above (4 of 132) was largely a property of that protocol and place.
  - **A second molecule helps in seed36036** (E1 1 -> 5, S21 0 -> 9) but hardly in seed21021
    at 2.5M (3 -> 4, 2 -> 3). Without clearing, E1 singletons did no better than from a cleared
    patch (1/16 here, 2/12 there), and E1 pairs worse (5/16 against 10/12).
  - **S21 never established in its own late community:** 0 of 64 at 9.9M and 10.0M, against
    6 of 64 for E1 there. Introduced singly, 13 and 12 of 16 S21 founders (9.9M, 10.0M) were
    first bound as the *passive* partner by a resident (the resident runs its code on the
    newcomer), and 8-9 of 16 had their own sequence altered by a reaction before dying. In
    seed21021 at 2.5M most founders' first reaction was instead as the *active* partner (10-11
    of 16), and few were altered (2 of 16).
  - **Native establishment in two replays.** In 2 of the 32 E1 runs from 9.9M the introduced
    lineage died out but a native S21-family processive population reached 16% and 31% by 10.1M
    (e.g. `TDNP>BO^$O%HK?>C$====?>MZ$I>`, 28 symbols, 80 self-copies per reaction): the family
    that produced S21 arose again from the same state and, this time, took hold. None arose from
    10.0M (0 of 64).
  - **Clean replays** (`replays.py`, `replays_summary.txt`; 24 reseeded 200k-step replays from
    each checkpoint, nothing introduced). From 9.9M, 1 of 24 established a native processive
    population: `Q>BO^$O%H>C$===?O>A$$T$TQ>` (26 symbols), detected at 9.94M with 42 molecules
    (0.5%), 10% by 10.04M, 36% by 10.1M. Two more replays had 1-3 processive species briefly;
    the other 21 none. From 10.0M, where the original lineage was present (16 + 8 molecules),
    0 of 24 established; it was detected again in one replay (10.04M) and lost, and one ended at
    1.9%. The clean (unperturbed) rate from 9.9M is therefore 1 of 24; the other two native
    successes came in E1-introduction runs, which perturb the community, so they are not
    equivalent trials (3 of 88 counts them all). From 10.0M: 0 of 24 clean, 0 of 88 in all. The
    clean success still settles the possibility question: a small world can make the processive
    transition spontaneously, without a big world or an introduction (from one evolved state). So the original loss
    at 10.02M was the usual outcome, not bad luck: once this lineage is in this state it is
    almost always lost, while a fresh start from 9.9M occasionally succeeds.
  - **The winners are short.** All three native successes are 26-32-symbol members of the
    S21 family with one copy block (`...>BO^$O%H...>C$===?...>`), matching the second half of
    S21 itself (`...Q>BO^$P%HIL>C$====?O>AMY$Z>...`). S21, the variant that arose in the
    original run and failed (95 symbols), carries two such blocks.
  - **The short form does better where S21 failed** (28 Oct; W26 =
    `Q>BO^$O%H>C$===?O>A$$T$TQ>`, the 26-symbol replay winner, introduced exactly as above at
    the same 16 locations with the same random streams, so each W26 run is paired with an S21
    and an E1 run). Established, N = 1 / N = 2 of 16: from 9.9M W26 1 / 2, from 10.0M W26 0 / 3,
    against S21 0 / 0 at both; 6 of 64 for W26 against 0 of 64 for S21 (one-sided Fisher
    p = 0.014) and 6 of 64 introduced-E1 successes. All six W26 populations are W26-like
    (26-29 symbols, e.g. `Q>BAOW^Q$O%H>C$===?O>A$$=$TQ>`). The successes are at different
    places: only one location (9.9M, pair, rep 5) worked for both W26 and E1. W26 founders are
    treated much like S21's: first bound as the passive partner by a resident in 14-15 of 16
    singles, and 6-12 per group altered. So the late community uses newcomers as templates
    whatever they are; what differs is that W26 sometimes comes through it and S21 never did.
    This is a genotype difference; it does not yet say whether length, the second copy block or
    susceptibility to resident reactions is the cause (and "inert" padding would not isolate
    length cleanly, since every symbol also affects binding and search labels). Still rare (about 1 in 10), so the
    native transition there is a long-odds event either way.
  - **How founders failed** (all 512 founders; `natural_agg.txt`). Few decayed without ever
    binding (0-3 per group). A common end is the first reaction: the founder binds a resident
    and both die in that reaction with no product, since under the old pair-decay rule a pair
    decays together (up to 16 of 32 founders in a group, e.g. S21 pairs in seed21021 at 2.5M).
    Others react repeatedly without a placed descendant (14 of 16 S21 singletons in seed36036),
    or have descendants that then die out; lineages that went extinct did so after a median of
    ~0.9-12k steps (by group). Products lost for lack of room are common (the worlds are full).
  - Checked by hand: the fates of the 15 founders of seed36036 / E1 / N = 1 read from their
    traces match the scorer's counts. A traced lineage being alive is not the same as a
    processive population: one S21 lineage in seed36036 spread to the trace limit while no
    processive species remained (its descendants had lost processivity).
  - Caveats: one 200k-step window per run, an endpoint test, 16 locations per recipient, one
    replicate set; the trace's exact-copy flag in these runs compared current strands, and the
    scorer recomputes exact copies from species ids (the simulator now does the same).
- **The small-world variants** (`seqs_sizes.json`). seed66066 at 3.3M: 38 symbols, 46 copies
  per self-reaction, and the same layout as the big-world processive replicators (a `>C%`
  copy block); 17 + 14 + 2 molecules of three variants. seed21021 at 10M: 95 symbols, 24 copies
  (16 and 8 molecules of two variants). seed44044 at 3.1M: one species of 462 symbols making
  5 copies (5 molecules).
- **A blind spot in the scan, and the check.** The default scan only probes species with >= 5
  molecules. In 7 of the 21 runs that reached 10M (long 64064, 66066, 68068; pr0xx 21021, 22022,
  29029, 44044) these cover only 0-20% of molecules for long stretches: almost every molecule is
  a unique variant. The big classic world went the same way during its crisis (cover 0.15-0.3 at
  3-4.5M), and the big replicates are mostly in that state too (cover 0.08-0.4). So a new option,
  `transition_scan.py --sample K`, probes the species of K molecules drawn at random (weighted by
  abundance), which estimates the processive share without regard to rarity
  (`experiments/processive/scan_sample/`). On the original big run it gives 0 at 3.0M (below
  the sample's resolution), 1.1% at 4.0M, 30% at 4.5M and 80% at 6.0M. That matches the
  abundance scan on the timing of the transition but not the size: the abundance scan gave
  ~21% at 4.5M and 59-64% from 6M, consistent with it missing rare processive variants. So the
  two agree on when, not on how much. With K = 300 every 100k over 2.5-10M in the 7 low-cover small runs it finds
  processive molecules only at the three sightings above (3, 4 and 1 sampled molecules: 1.0%
  at 3.3M in 66066, 1.3% at 10M in 21021, 0.3% at 3.1M in 44044, so these shares are rough) and
  none at the other 525 of 528 samples; a scan probing up to 3,000 species of any size every 500k
  (`scan_min1/`) agrees. What this rules out: a missed *established* population. With 300 draws
  and no hits, the 95% upper bound on the share at that sample is ~1% (~0.3% for the 1,000-draw
  big-world samples), assuming the probe classifies correctly; brief appearances between samples
  are not ruled out. The probe now stops on a failed `smol-react` call instead of recording a
  negative; none of the ~190k cached classifications came from a failed probe.
- **Reading, provisionally.** Processive variants do arise in some small worlds and (in all
  three cases) vanish. One hypothesis is that the barrier is getting a foothold rather than
  persisting: the transplants show that *selected big-world genotypes*, supplied as 20 adjacent
  molecules in a cleared 5x5 patch, spread in most evolved small communities. But that protocol
  supplies partners and space, and the naturally arising small-world variants may be poorer
  genotypes or a poor fit to their community, so the transplants alone don't say why they fail.
  The introduction-size results above now point to starting number (encounter) as a major
  barrier, with genotype and community as further ones. The two small cohorts (20 fresh runs; 18
  survivors continued from 2.5M) are differently selected and only 21 runs reached 10M, so they
  are kept separate in any frequency estimate.
- **Activity, not just steps.** The original big run logged only attempted copies (products,
  placed or not): 6.3 x 10^8 by its first detection at 3.0M and 1.2 x 10^9 by establishment.
  The fresh small runs that reached 10M made 1.8-3.9 x 10^8 attempts (the continued survivors
  1.2-3.9 x 10^8 over 2.5-10M alone), about a third to two thirds of the big world's activity
  before detection (`scan_long/attempts.txt`). So small worlds have been watched for three times
  the steps but somewhat less copying, and one big world is a sample of one: "not in small
  worlds" is suggestive, not yet a rate comparison. (Placed products are 14-29% of attempts in
  these runs; one run, pr0xx seed36036, places 94%.)
  Extinction is the commoner outcome (17 of 38 so far, about half of them late, after 2M).
  One late extinction looked at in detail (pr0xx seed47047, 5.19M) was not preceded by a
  parasitic crisis: exact copying held at ~1 x 10^5 per 250k, and one-way copying *fell*
  (0.36 -> 0.12 of copies) while self-copying rose (0.55 -> 0.71) just before the end.
- **Big replicates: final (29 Oct; `scan_big/`, `scan_sample/`).** None of the three 400x300
  classic replicates (seeds 19019, 20020, 21021) produced processive replicators by 10M steps:
  none in the abundance scan (species >= 20 molecules) or in random samples of 1,000 molecules,
  every 500k from 0.5M to 10M (20 samples each). The original run had detection at 3.0M,
  1.1% at 4.0M, 30% at 4.5M and ~80% from 6M. Nor is it a matter of activity: by 10M the
  replicates had made 5.0-6.3 x 10^9 attempted copies, 4-5 times the original's 1.2 x 10^9 at
  its establishment (by 3.0M they had 6.0-10.8 x 10^8 against its 6.3 x 10^8). So the original
  transition was **not reproduced in three runs**. That alone does not make it rare: even at a
  50% chance per run, three misses happen 12.5% of the time; but together with the 0 of 38
  small worlds and the 1-in-24 clean native success from the one small-world state that came
  closest (seed21021 at 9.9M), the evidence now points to a chancy event rather than a routine one at
  this scale. The replicates' histories differ from each other: seed20020 made far fewer new
  species (2.3 x 10^8 ids by 10M, against 5.0 and 5.6 x 10^8) at similar copying, and its
  cover fell from 0.77 to 0.15 over 3-4.5M, as the original's did during its crisis, without a
  transition following.
- **Runs lost to memory, and the fix (25 Oct).** The simulator kept every sequence ever made
  (including never-placed products) as a key in memory, so a small run grew to ~15 GB by 6-9M
  steps and a big one to ~13-19 GB by 2M. Five runs were killed by the out-of-memory killer
  (pr0xx 21021, 24024, 29029, 44044 and big seed21021); one more (long seed66066) was stopped
  at a checkpoint to protect the rest. All were resumed and the small ones finished. The species table is now keyed by a 128-bit hash of the
  sequence (outputs byte-identical to before on a test run), and the new switch
  `SPECIESFORGET` lets a run forget sequences absent from the world at a checkpoint (an
  extinct sequence that reappears gets a new id; the dynamics are unchanged, verified). The
  big replicates continue with it on (seed20020 from 4.9M, 19019 from 2.2M, 21021 from 1.7M);
  the small runs without it. All stopped runs resume from
  their last checkpoint after trimming their logs back to it (`tools/trim_logs.py`; a trimmed
  resume reproduces the uninterrupted logs exactly, apart from `lives.tsv`, whose per-molecule
  bookkeeping is not checkpointed).
- **A second resume bug found and fixed:** `smol resume` read only a plain `species.tsv`, so a
  GZIPLOGS run resumed with its species only in `species.tsv.gz` started with an empty table
  and gave reappearing sequences new ids. It now reads both. No reported run was affected
  (every earlier resume had a plain copy of its species file).

## 15. Disturbance: does clustered disturbance help innovations establish? (Oct 29)

**Question.** Can a genotype-blind ecological change make spontaneous innovations establish
more often? Hypothesis: occasional local openings let new reproductive strategies expand
alongside compatible neighbours before resident interactions eliminate them.

**Design** (`experiments/disturb/`). From seed21021 at 9.9M (where 1 of 24 clean replays made
the processive transition), 40 reseeded 200k-step runs per treatment, chemistry unchanged,
nothing introduced: *base*; *clustered*, every 1,000 steps remove every molecule in one random
7x7 patch; *dispersed*, every 1,000 steps remove whatever is in 49 random cells. Disturbance for
the first 150k steps, then off. Rep k shares its random stream across treatments and its
disturbance seed across the two disturbed ones. Scored with `--sample 1000` every 10k;
established = >= 10% processive for >= 3 consecutive samples. Established populations were
continued to 400k without disturbance. One schedule, chosen in advance; no sweep.

| treatment | runs | any processive seen | detected (>= 20 mol.) | established | extinct | mean molecules | placed copies (median) | removed by disturbance |
|---|---|---|---|---|---|---|---|---|
| base | 40 | 5 | 3 | 2 | 0 | 11,374 | 1.21 x 10^6 | 0 |
| clustered | 40 | 5 | 2 | 1 | 0 | 11,394 | 1.22 x 10^6 | 6,718 |
| dispersed | 40 | 6 | 2 | 0 | 0 | 11,357 | 1.21 x 10^6 | 6,703 |

(Fisher, established: clustered vs base p = 1.0; dispersed vs base p = 0.49; clustered vs
dispersed p = 1.0. `results/disturb_agg.txt`.)

- **Decision: neither disturbance improved establishment, so this hypothesis is closed** (by
  the rule set beforehand). Disturbance changed neither how often processive variants appeared
  (5-6 runs of 40 in every treatment) nor how often they established.
- **Turnover did not stand in for potential:** occupancy and placed copies were the same in all
  treatments; nothing went extinct.
- **The baseline itself is a better estimate now:** 2 of 40 clean replays from 9.9M
  established, with the earlier 1 of 24, 3 of 64 (~5%).
- **Lasting, not blooms:** all three established populations (base rep3, base rep18,
  clustered rep35) were still there at 400k with disturbance off: 50%, 43% and 19% of
  molecules (the last falling from a 48% peak). All are short S21-family replicators again
  (29-38 symbols, e.g. `$=P>BO?^$O%HK?>C$====?M>MZ$I>`). One more base run (rep6) ended at
  10.8% without meeting the three-sample rule.
- **Scope:** this tested one modest dose. 49 cells every 1,000 steps removed ~6,700 molecules
  over 150k steps, under 1% of the run's deaths (it places ~1.2 million products). "No effect"
  holds for this dose; a heavier dose would be a different question, and the rule set
  beforehand was to close rather than sweep.

## 16. What first differs between a lineage that establishes and one that disappears? (Oct 30)

From existing histories only (`experiments/whyfail/`): all 168 runs from the two seed21021 states
(120 disturbance runs and 24 replays from 9.9M, 24 replays from 10.0M). `lineages.py` probes every
species that reached 3 molecules and groups processive species into lineages by parent links (a
processive species whose parents are not processive founds a new lineage). `compare.py` compares
lineages over the 5,000 steps after each first reached 5 molecules, from `copies.tsv` (who
copied whom) and `grid.snap` (species map every 500 steps).

- **Origins.** 118 lineages got a foothold (>= 5 molecules) from 9.9M and 53 from 10.0M. Each is
  a separate origin: processive forms arise again and again from non-processive residents of
  the same family, which carry the copy core (`...BO^$O%HK?>C$====?M>MZ$I>` and relatives) behind
  long repetitive prefixes; a shortening makes them processive. No founder sequence occurred
  twice in 118, so the histories cannot compare one genotype in two places.
- **Outcomes.** From 9.9M, 3 lineages established, 3 more grew large (peak >= 500 molecules,
  e.g. disturb base rep18, which the molecule-sample scan counted as established; the lineage
  count misses its rarest variants) and 112 failed. From 10.0M (the 95-symbol S21 lineage
  present) all 53 failed.
- **Space did not differ:** 3-4% of neighbouring cells were empty for every group, and
  successful lineages were not more clustered.
- **Not obviously a better genotype:** failed founders were similar in length (median 40 vs 30)
  and made more self-copies in the probe (median 54 vs 35).
- **Later mutation is not the first difference:** in all three established lineages the form
  that came to dominate arose 42-48k steps after the foothold, but the lineages had already
  started growing (x2.0-2.4 in the first 2,000 steps; failures x0.8).
- **The first difference is who copies them.** In the first 5,000 steps successful and large
  lineages had more of their reactions with kin (0.48-0.65 vs 0.19), and when residents ran
  their code on a member, the residents were mostly relatives (non-processive residents carrying
  the founder's copy core), and 70% of those copies were new members. In the 15 most-copied failed
  lineages most such copying was by unrelated residents (2,043 of 2,683 attempts), and 15% gave members
  (`results/same_geno.txt`).
- **The same signal in the introduction runs** (`intro_neigh.py`, `intro_motif.py`; recipient
  cells from the 9.9M/10.0M checkpoints). W26's 6 successes had a larger share of neighbouring
  cells holding S21-family residents (carrying `>C$==`): 0.40-0.88 against a mean of 0.52 for
  its 58 failures (one-sided Mann-Whitney p = 0.008; pairs only p = 0.039). Among W26 pairs,
  4 of 13 established where >= 70% of neighbours were family, 1 of 10 where < 50%. **E1 at the
  same cells shows the opposite** (3 of 10 at < 50%, 1 of 13 at >= 70%; p = 0.97), so the
  effect is not that some places are generally better: it depends on the newcomer's fit to its
  neighbours. Close copies of W26's own motif did not help (none next to any success).
- Caveats: few successes (6 natural, 6 introduced); the family definition (`>C$==`) was chosen
  after looking, out of three tried; a lineage counts only species that reached 3 molecules.

**Prediction.** A new S21-family processive replicator establishes much more often when it
arrives among residents of its own broad family, which copy it faithfully into new members,
than among unrelated residents, which use it as a template and alter it; for an unrelated
replicator (E1) the same neighbourhoods should give no advantage, or the reverse.

## 17. Reaction-level equivalence with the C++ code (Nov 15)

Details: `experiments/equivalence/README.md`.

- **Test:** 23,040 reactions between the paper's own evolved molecules (top 12 species, 8 runs,
  every 100k steps, every ordered pair), about 25 million steps. Each reaction was run in the C++
  spatial code and in smol, with matching random draws, and compared step by step.
- **Current dev:** every reaction matches exactly, with mutation off and at 1%: binding
  probability, choice of active molecule, every pointer at every step, products and outcome.
  The exceptions are 17-18 reactions where a copy fills the 2,000-symbol buffer and the C++
  code writes past its end.
- **The paper's version (0.2.3.4):** the same, except 0.7% of reactions. These all hit the
  uninitialised alignment score at a `?` with the read pointer at the end of a string (fixed in
  #50), so the paper's binary was build-dependent there.
- **One rule difference found:** in the C++ code a copy-deletion also skips the next
  instruction. Now a switch, `COMPAT_DELETION`, which `pub_to_ckpt.py` turns on.
- **Not yet tested:** world-level rules (update order, partner choice, placement), which have
  only been compared statistically.

## 18. Do parasites hold the population down? (Nov 16)

The paper says evolved resistance to parasitism "explains how the population size is larger
than seen before". The premise is that parasites hold the population down. This tests it
directly.

**Method** (`experiments/parasites/`):
- Take the 8 published runs at 1M, converted with `pub_to_ckpt.py` (old rules).
- Classify every species present by what it did in the next 20k steps:
  - R: made exact copies.
  - P (parasite): never copied anything but was copied exactly.
  - N: neither.
- Parasites were 26-62% of molecules; N was 5-7% (23% in run 1).
- Treatments: remove all P; remove all N; and, as controls, remove the same number of random
  molecules (cullP, cullN), since freeing space alone lets the population regrow.
- 3 reseeds each, 100k steps, mutation on.

**Result:**
- **Removing parasites releases the population, but only for a while.**

  | Steps after the edit | 2k | 10k | 20k | 50k | 100k |
  |---|---|---|---|---|---|
  | noP minus cullP, median of 8 runs | +1,631 | +3,087 | +1,325 | -6 | +323 |
  | Runs with a positive difference | 8/8 | 8/8 | 7/8 | 4/8 | 6/8 |

  At 10k, run 3 has 11,818 molecules against 3,912 unedited.
- **Removing N does nothing** (median -430 at 10k).

**Reading:** parasites are what holds the population below a lone replicator's capacity. The
paper's premise survives a direct test. But a one-off removal is undone within about 50k steps,
presumably as parasites re-arise by mutation (not yet measured). So a lasting rise needs
something that keeps parasite load down, which is consistent with their resistance story but
does not by itself show resistance is the mechanism. Caveats:
- Only 3 seeds per treatment; the populations swing widely.
- The classification is behavioural, over smol's first 20k steps.
- In our own runs the population rose with little fall in our parasitism measure (section 12).

## 19. Time-shift swaps of replicators and parasites (Nov 16)

Details: `experiments/parasites/` (`swap.py`, `swap.sh`, `pswap.sh`, `results_swap.txt`).

**Method:**
- For each published run, take the 1M and 2M worlds (converted, old rules), classified as in
  section 18.
- Replace one class (replicators R, or parasites P) with molecules drawn by abundance from the
  same run at the other time. The control replaces that class with fresh draws from its own
  time, so the disturbance is the same.
- 8 runs x 4 swaps x 5 seeds, 100k steps, mutation on.
- Parasite share = molecules whose sequence was classed P at 1M or 2M.

**Results** (median differences from the matched control over 8 runs):

| Swap | +10k population | +100k population | +10k parasite share | +100k parasite share |
|---|---|---|---|---|
| 2M replicators into 1M worlds | +2,909 (8/8 up) | +1,745 (8/8) | -0.20 | -0.08 |
| 1M replicators into 2M worlds | -2,564 (0/8 up) | -713 (0/8) | -0.01 | -0.02 |
| 2M parasites into 1M worlds | +1,294 (5/8 up) | -117 (3/8) | -0.32 | -0.03 |
| 1M parasites into 2M worlds | +1,019 (8/8 up) | +491 (6/8) | -0.31 | -0.02 |

**Reading:**
- **Replicators improve, and the improvement lasts.** Later replicators raise the population
  of an earlier world for the whole 100k steps. Earlier replicators lower the population of a
  later world for the whole 100k steps.
- **Parasites do not improve.**
  - Moved in either direction, they do worse: their share falls by about 0.3 against the
    replicators of another time.
  - The effect fades as the share returns, presumably through fresh parasites mutated from the
    resident replicators.
  - This fits the paper's own claim that new parasites arise from mutated replicators rather
    than from evolving parasite lineages: parasites are matched to the replicators of their own
    time, not getting better.
- **The replicators' advantage is not mainly keeping parasites out.**
  - Against the older 1M parasites, the later replicators do cut the parasite share (-0.20),
    which is resistance to foreign, older parasites.
  - But in their own 2M worlds, swapping back to 1M replicators lowers the population with no
    change in parasite share.
  - Parasite share at 2M is still 31-40% in most runs (7% in run 4).
  - So most of the later replicators' advantage is tolerance (losing less to the parasites they
    have) or productivity, not resistance. "Evolved resistance explains the larger population"
    overstates it.

**Caveats:**
- 5 seeds per swap; the populations swing widely.
- The classification is behavioural, over smol's first 20k steps from each snapshot.
- These are smol runs under the old rules, not the C++ code.
- A swap breaks all reactions in the swapped class; the controls share that.

## 20. Do replicators learn to reject their own parasite mutants? (Nov 16)

Details: `experiments/parasites/mutassay.py`, results `mutassay_paper.txt`.

**Method:**
- In the 8 published runs, every 100k steps, take the top replicator: the most abundant
  species that copies itself in the probe.
- Make all of its single-symbol substitutions and deletions (about 800-2,000 mutants).
- React the replicator with each mutant, mutation off.
- Mutants that can no longer copy themselves are its would-be parasites (55-75% of mutants).

**Measures:**
- Binding: P(bind) with would-be parasites against functional mutants.
- Copying: binding-weighted share of each kind that gets copied in an encounter.
- disc = 1 - copyP/copyF.

**Result:**
- **No exclusion at binding:** P(bind) is the same for would-be parasites and functional mutants
  (about 0.62-0.65) throughout, in every run.
- **Discrimination is low and mostly flat:**
  - Median disc is 0.24-0.31 from 200k to 2M, with no trend.
  - Would-be parasites are copied in about 65-73% of encounters against about 93-96% for
    functional kin.
  - The baseline about 0.25 is present from 200k; it is presumably structural (mutations that
    break copying also break what the checks read), not an evolved improvement.
- **Two runs do improve in the second million:**
  - Run 2: disc rises from about 0.2-0.3 to 0.5-0.7 from 1.1M.
  - Run 4: disc rises from about 0.25 to 0.55-0.65 from 1.3M.
  - Run 4 is also the run whose parasite share fell most (26% at 1M to 7% at 2M). Run 2's share
    did not fall (35% to 32%).
- **More checks are not better checks:** the number of '?' tests in the top replicator rises
  from 2 to 3-5 in runs 4, 7 and 8, but discrimination rises only in run 4. In run 7 it falls
  as the checks accumulate.

**Reading:** the paper's claim holds in a minority of runs, not as a general trend:
- Explicit discrimination against near-self parasites does evolve in some runs (clearly in run 4,
  where it matches a large fall in parasites).
- Most runs keep copying their own parasite mutants about two-thirds as readily as their kin for
  the whole 2M steps.
- "Increasingly complex" mechanisms (more '?') appear without becoming more discriminating.

Caveats:
- One replicator per snapshot.
- Single-step mutants only.
- smol's reaction probe; the reactions match the C++ code (section 17).

## 21. Tolerance fingerprints and "evolution evolves", 1M vs 2M (Nov 16)

Details: `experiments/parasites/mechanisms.py`, results `mechanisms_paper.txt`. For each
published run at 1M and 2M: the top replicator S against the world's 10 commonest parasites in
the probe, the world snapshot, and the 100k-step control runs that follow.

| Measure | 1M | 2M | Runs that rose |
|---|---|---|---|
| S self-copy time (steps per copy) | 178 | 153 | 1/6 (it fell in 5) |
| Parasite time per copy / kin time per copy | 0.73 | 0.77 | 4/5 |
| Copies per self-binding | 1 | 1 | 0/6 |
| Two-way copying in S-parasite encounters | 0 | 0 | 0/5 |
| Replicator clustering (neighbours, vs random) | 1.34 | 1.24 | 2/8 |
| Copy-operator executions per product symbol | 2.01 | 2.03 | 3/6 |
| Non-exact products that are >2 edits from both reactants | 0.80 | 0.86 | 5/8 |

**Tolerance:**
- Two of the candidate mechanisms are ruled out: no run makes more than one copy per binding,
  and replicators are never copied back by parasites.
- Clustering, if anything, falls. Caveat: the index's ceiling falls as the replicator share
  rises.
- Parasites keep most of their speed advantage (copied in about 75% of a kin copy's time at both
  times).
- What does change is the replicators' own speed: self-copy time falls by about 14% in 5 of 6
  runs. So the clearest difference is simply faster replicators. That is efficiency, which the
  paper set aside on the basis of Figure 5 (well-mixed, no parasites); with parasites present, a
  modest speed gain may matter more than Figure 5 suggests.
- Not yet measured: parasites trapped in long unproductive reactions, which the paper's t3
  description suggests.

**Evolution evolves:**
- Effective mutation exposure is already doubled at 1M in every run with a top replicator
  (self-scan, 2.0 copy operations per product symbol) and does not rise further.
- Of new strings made by reactions, about 80-86% differ from both reactants by more than 2
  edits: emergent rearrangements (partial copies, duplications, mis-cleaves) are by far the main
  source of new sequences, not point mutations, as the paper says. Their share rises only
  slightly (5/8 runs).
- So the phenomena are real, but they are established early. There is no evidence here of
  evolvability itself increasing over the second million.

## 22. Runs with parasites suppressed from the start (Nov 16)

Details: `experiments/parasites/suppress.py`, results `suppress_*.txt`.

**Method:**
- 30 runs from the seed replicators (the paper's box config, old rules, COMPAT_DELETION), 2M
  steps each, in 5k-step chunks.
- After each chunk: P arm removes every species that was copied exactly but never copied
  anything and is at least 5k steps old. The cull arm removes the same number at random. The
  none arm only restarts.
- 10 seeds each.

**Survival to 2M:**
- none: 4/10.
- P: 8/10 (deaths at 0.69M and 1.29M).
- cull: 3/10, plus one still running.

**How much parasitism the P arm removes:**
- Established parasite share at chunk ends after 1M (medians): none 0.30, P 0.08 (regrown
  within 5k steps), cull 0.16.
- Parasites younger than 5k steps are never removed or counted. So the P arm reduces parasitism
  a lot but does not remove it, and fresh mutant parasites, the kind that matter most (sections
  19-20), are still present.

**Results** (top replicator, medians across surviving runs):
- **Shortening:** length falls from about 60 to 25-30 by 300k in every arm, with or without
  parasites.
- **Self-scan:** 2 copy operations per product symbol appears without parasites. At 2M, 6 of 8
  P-arm runs are self-scanning (`suppress_expo.txt`), as are the none runs. Self-scan is not
  driven by persistent parasites.
- **Checks and discrimination:**
  - The '?' count is 2 in every arm from 200-300k. These are largely the copy loop's own test,
    so the count is a weak measure of discrimination.
  - Mutant discrimination is about 0.15-0.25 in the P arm and 0.2-0.35 in the none arm:
    slightly higher with parasites late on.
- **Second million:**
  - Without established parasites, replicators keep getting shorter (about 20) and faster
    (self-reaction about 120-140 steps).
  - With parasites (only 3 surviving none runs), they stay longer (30-33), slower (about
    210-250 steps), and gain a third or fourth '?' in some runs.

**Reading:**
- The main changes the paper attributes to parasitism (shortening, self-scan, the basic check
  structure) evolve just the same when established parasites are kept below about 8%.
- Parasitism is associated only with some late extra length, slowness and checks, in 3 runs.
- Without parasites the system ends simpler and faster, and survives far more often.
- Caveat: fresh parasites remain in the P arm. A stronger suppression is needed before
  concluding that parasitism plays no part in self-scan.

## 23. PARASITEFREE: no string is placed unless it can copy itself (Nov 16)

Details: `experiments/parasites/pfree_*.txt`.

**Method:**
- 20 runs from the seed replicators (box config, old rules, COMPAT_DELETION), 2M steps:
  10 with PARASITEFREE 1 (pf), 10 identical controls (ctl).
- PARASITEFREE blocks about 340-870 products per 1000 steps once the grid is full.

**Survival and population:**
- pf: 10/10 survive and hold a full grid (about 12,200 molecules) from 100k on.
- ctl: 5/10 survive (deaths at 73k-306k; two survivors still running at writing), 6-11k molecules.

**Results** (top replicator, medians):

| | pf | ctl |
|---|---|---|
| Length at 200k | 60 | 31 |
| Length at 1M | 42 | 28 |
| Length at 2M | 38 | 28 |
| '?' tests | 1 throughout | 2 from 200k |
| Self-reaction steps | 215 -> 105-135, falling steadily | 170-230 |
| Self-scan (copy ops per product symbol) | 1.00 in 28 of 29 snapshots | 2.0 in every survivor from 300k |

- **Self-scan:** the one pf exception is run 210 at 2M (2.00).
- **Shape of the replicators:**
  - pf replicators keep much of the seed's long non-coding head and shorten only slowly.
  - ctl replicators lose it by 200k and duplicate the copy-loop motif (`$=?>...^B$=?>`), which is
    the self-scan.
- The mutant-discrimination numbers are not comparable: in pf the top replicator rarely copies
  even functional mutants when bound to them, because it is usually the passive partner.

**Reading:**
- With parasites impossible, the changes the paper attributes to parasitism mostly do not
  happen: the fast collapse to short replicators, self-scan (and with it the doubled mutation
  exposure), and the second loop test.
- The replicators instead get steadily faster while staying long.
- Section 22's tentative conclusion (self-scan evolves without parasites) was wrong: there, fresh
  parasites were never removed.

**Confound:** PARASITEFREE also blocks every product that cannot copy itself, including the
non-viable intermediates of the mutational cascades the paper shows leading to the first
self-scanning replicator (their figure 6). Self-scan may be absent because parasites are absent,
or because the route to it is blocked. The test that would separate the two: let such products
exist but never be copied.

## 24. Competition: self-scanners against their non-scanning contemporaries (Nov 16)

Details: `experiments/parasites/compete.py`, `compete_results.txt`, `compete_pairs.tsv`,
`compete_probe.txt`.

**Method:**
- The chemistry is not changed; only the starting mix is.
- For 6 published runs, take the first 20k snapshot where a self-scanning replicator (D) is
  among the top replicators, with the commonest non-scanning replicator (A) of the same
  snapshot.
- Take up to 5 of that snapshot's parasites (non-self-copiers that A or D copies).
- Fresh 125x100 world: 1000 A + 1000 D at random cells, with or without 1000 of the parasites;
  mutation off or on.
- 10 seeds per condition, 30k steps.

**Result** (share of D among A + D at 30k, median of 10 seeds):

| Run | mutation off, no parasites | mutation off, parasites | mutation on, no parasites | mutation on, parasites |
|---|---|---|---|---|
| 1 | 0.72 | 1.00 | 0.43 | 1.00 |
| 2 | 0.42 | 1.00 | 0.87 | 1.00 |
| 3 | 0.25 | 1.00 | 0.76 | 1.00 |
| 7 | 0.74 | 1.00 | 0.79 | 0.95 |
| 4 | 0.82 | 0.39 | 0.68 | 0.54 |
| 5 | 0.99 | 0.00 | 0.99 | 0.61 |

- **In 4 of 6 runs (1, 2, 3, 7) self-scan is an anti-parasite adaptation:**
  - With parasites, D takes over completely within 10-20k steps, in every seed.
  - Without parasites and with mutation off, it is neutral or worse (0.25-0.74). In run 3 it
    loses.
  - With mutation on and no added parasites, D gains in runs 2 and 3 (0.87, 0.76), as parasites
    arise from both competitors.
  - In the probe, those parasites are copied readily by A and hardly at all by D (exposure, i.e.
    P(bind) x copied: A 0.60-0.91, D 0-0.12), and D lets go of them almost at once (5-26 steps
    bound against 97-163 for A).
- **In runs 4 and 5 it is reversed:** D wins without parasites and loses with them (run 5: 0.00
  in 8 of 8 surviving seeds). D still resists those parasites better than A in the probe
  (exposure 0.16-0.25 against 0.45-0.57), and neither parasite set copies A, so the pairwise probe
  does not explain the reversal. It may be a spatial or community effect. Unexplained for now.

**Reading:**
- This is the strongest support yet for the paper's claim, and it comes without changing the
  rules. Where self-scan first appears, it is usually favoured because of parasites: it lets a
  replicator refuse and release the parasites its competitor keeps copying.
- The advantage is not universal. In 2 of 6 runs the same contrast favours the other replicator.
- Together with sections 19-23: self-scan and the early restructuring are parasite-driven, while
  later improvement is mostly tolerance and the parasites do not themselves improve.

## 25. Are parasites like defective interfering particles? Genealogy and regeneration (Nov 17)

Details: `experiments/parasites/dip.py`, `dip_regen_agg.py`, results `dip_genealogy_ctl.txt`,
`dip_regen_population.txt`, `dip_regen_genealogy.txt`.

**Genealogy** (5 surviving normal runs from section 23, 2M steps each):
- Method:
  - A successful parasite is a species copied exactly at least 20 times that never made a copy.
  - Its template parent is the nearer (edit distance) of its two parent species in species.tsv.
  - Its lineage is followed back through parasite parents to the first non-parasite ancestor.
- **Only 42-58% of parasite species are made directly from a non-parasite** (mostly a
  replicator); the rest descend from other parasites, up to hundreds of generations deep.
- Weighted by how often they are copied, **only 28-44% of parasitism comes from parasites made
  directly from replicators.**
- The largest parasite clades have 200-520 species. Parasite lineages last a median 150k-440k
  steps, against 23k-85k for replicator species.
- So the paper's "new parasite species continually arise from mutated replicators, rather than
  from evolving parasite lineages" does not hold in these runs: parasite lineages are real and
  long-lived.
- **The lineages do not get better.** P(bind) x copied by the current top replicator, for
  parasites made directly from a replicator against those descended from parasites: 0.28 vs 0.32,
  0.26 vs 0.26, 0.19 vs 0.12, 0.39 vs 0.46, 0.40 vs 0.39. No consistent difference.

**Regeneration** (3 parasite-free worlds at 2M, continued 200k steps, 5 seeds each):

| Steps after the switch | +0 | +10k | +20k | +100k | +200k |
|---|---|---|---|---|---|
| Parasites allowed, mutation on (population) | 12,235 | 11,968 | 9,817 | 8,464 | 10,362 |
| Parasites allowed, mutation off | 12,276 | | | | 12,213 |
| Still parasite-free | 12,285 | | | | 12,226 |

- With mutation on, the first successful parasite species appears within 1,000-2,000 steps in
  all 15 runs. 2 of 15 go extinct.
- With mutation off or parasites still blocked, nothing changes.
- Within 200k steps the new parasites already form lineages: 41-66% of species, and 12-67% of
  parasitism (median about 40%), descend from parasites. Exploitation by lineage depth is again
  about equal (deeper slightly higher in 9 of 15 runs, lower in 3; mostly by 0.01-0.1).

**Reading:**
- Like defective interfering particles, parasites arise de novo from the replicators almost
  immediately once mutation can make them, they need the replicators, and they suppress the
  population.
- Unlike the "regenerated each time" picture (and the paper's claim), about half of them
  propagate as parasite lineages that persist for hundreds of thousands of steps.
- Those lineages drift rather than escalate: no clear improvement in exploitation along them.
- The best description is persistent, non-escalating parasite lineages, continually topped up
  from the replicators.

## 26. Why self-scan lost in competition runs 4 and 5 (parasites adapt to the scanner; decoys protect A)

The competition (section 24) had D (self-scanner) beat A with parasites present in runs 1, 2, 3 and 7,
but lose in runs 4 and 5. Scripts and results in `experiments/parasites/`.

- **Run 5:** one fast D-specialist, `$$YHOB`. A and D bind it equally (0.80); A lets go after 8 steps
  without copying it, D copies it in 37 steps (its own copy takes 211). In the first 1,000 steps D made
  5,070 copies of it and 841 of itself.
- **Snapshot pools (`ratio.py`):** same A and D against 31 pools taken from snapshots with different
  D:A ratios (10 seeds each, mutation off). Pools from snapshots where D's family had taken over beat D
  in 11 of 13 cases; pools from before D existed beat D in 2 of 6. The original run 4 and 5 pools came
  from snapshots where D already outnumbered A by 5.7x and 4.2x (other runs 0.7-2.1x).
- **Evolved pools (`evolve.py`, causal):** parasites evolved for 150k steps in worlds of D alone or
  A alone (mutation on, 3 seeds per run), then used in the competition. D-evolved pools beat D in
  35 of 35 (median D share 0.00-0.01); A-evolved pools mostly favour D (median 0.95-0.99), beating it in
  7 of 28. 4 of 18 A-only worlds went extinct, 0 of 18 D-only.
- **Prediction (`predict.py`):** each host reacted with each parasite over 10 seeds (`smol-react --seed`,
  added for this). "The host with the fastest-growing parasite (P(bind) x success x self-copy steps /
  parasite copy steps) loses" gets the winner right in 85 of 93 pools.
- **Run 4 (`knockout.py`, `dropone.py`):** D's specialist `>$$OZHOB` matters, but the decisive members
  are *decoys*: long relatives of A that A copies but that cannot copy themselves. They bind A's
  parasites for 160-360 steps without copying them and release D's parasite within 10-45 steps (one
  also copies it). Without the decoy, the original run 4 pool goes from D share 0.39 to 1.00; without
  both decoys, the 60k pool goes from 0.00 to 1.00 (10/10 seeds). Removing members that copy other
  parasites ("alternative hosts") did not explain it.
- **Reading:** self-scan's advantage is real but temporary: it beats parasites adapted to other
  replicators and loses once parasites adapt to it, an arms race rather than steady improvement.
  Decoys are a second tolerance mechanism (besides faster self-copy); how common they are is untested.

## 27. The stepping-stone confound: PARASITEFREE 2 and the genealogy of the first self-scanner (Nov 17)

Section 23's confound: PARASITEFREE 1 blocks every product that cannot copy itself, which also
blocks the non-viable intermediates on the way to self-scan. (The test proposed there, "let such
products exist but never be copied", cannot work: a molecule that cannot copy itself only has
descendants if it is copied.) Details: `experiments/parasites/scanpath.py`, `scanpath_ctl.txt`,
`scanpath_pf2.txt`, `pfree_complexity_pf2.txt`, `pfree_expo_pf2.txt`.

**Genealogy (controls):** the first self-scanner (self-copier, copy ops per product symbol >= 1.5,
>= 20 molecules) traced back through species.tsv to the nearest non-scanning self-copier. In all 6
control runs where self-scan appeared, the path runs through 1-8 species that cannot copy
themselves, typically a long mutant with a duplicated copy loop that replicators copied (up to
hundreds of times); the self-scanner is a truncated copy of it.

**PARASITEFREE 2:** a product that cannot copy itself is placed unless it is an exact copy of
either reactant. Non-copying mutants appear (and are re-made by mutation) but never multiply.
Same 10 seeds and set-up as section 23, 2M steps.

| | ctl | pf (1) | pf2 |
|---|---|---|---|
| Survive to 2M | 5/10 | 10/10 | 9/10 (one died at 1.97M) |
| Population, median at 1M | ~10,100 | ~12,100 | ~12,200 |
| Self-scan appears (>= 20 molecules) | 6/10, 21k-182k | 1 snapshot, at 2M | 10/10, 49k-288k |
| Top replicator self-scans, 300k / 1M / 2M | every survivor | 0 / 0 / 1 | 5/10, 3/10, 5/9 |
| Top replicator length at 2M | 28 | 38 | 17 |
| '?' tests | 2 | 1 | 2 |
| Self-reaction steps at 2M | ~180 | ~120 | ~92 |

- In pf2 the paths to the first self-scanner have 1-18 non-copying intermediates, none of them ever
  copied exactly: their numbers come from recurrent mutation.
- pf2 blocks 400-1,500 exact copies per 1,000 steps: fresh non-copying mutants still waste copier
  time, but the population stays at the parasite-free level.

**Reading:** PARASITEFREE 1's result was mostly the blocked route. Shortening, the second '?' and
self-scan come from the mutational route through non-copying intermediates, not from parasite
pressure. Multiplying parasites supply selection: with them, self-scan wins and stays (every
control survivor; competition, section 24); without them it comes and goes (about half of pf2
snapshots), as in the competition without parasites, where D is roughly neutral.

## 28. How later replicators cope: stalling on parasites, not decoys (Nov 17)

Details: `experiments/parasites/decoy.py`, `decoy_survey.txt`, `swapprobe.py`,
`swapprobe_results.txt`.

**Method:** the 8 published runs at 100k and every 200k to 2M (86 snapshots). The 30 commonest
species of each snapshot are reacted pairwise (smol-react --compat, one trial). Replicator: makes
an exact copy of its partner or itself in some pair. Parasite: never does, but is copied exactly by
a replicator. (A self-copy test alone misses runs where replication is by partners, e.g. run 6
after 400k and run 1 after 1M.) Each parasite's expected bound time (parasite x partner abundance x
P(bind) x steps) is split into: copied; held >= 50 steps with no copy, by a replicator ("stalled")
or by a non-replicator ("decoy"); released sooner.

**Decoys (findings 26) are rare:** decoy molecules are 0% of the population in the median
snapshot and >= 2% in 10 of 86; decoy holding is a median 1-4% of parasite-bound time and does not
track population (Spearman -0.05).

**Stalling grows:**

| Period | Median pop | Copied | Stalled by replicators | Held by decoys |
|---|---|---|---|---|
| <= 600k (32 snapshots) | 5,754 | 0.65 | 0.08 | 0.04 |
| 0.8-1.2M (24) | 7,350 | 0.70 | 0.18 | 0.01 |
| 1.4-2M (30) | 9,462 | 0.30 | 0.59 | 0.02 |

- Stalls produce no product at all (not botched copies).
- 1M -> 2M: stalling rises and copying falls in 8 of 8 runs.
- Spearman with population: stalled +0.47, copied -0.44, parasite share of the top 30 -0.71.

**Swap (findings 20):** against the 2M parasites, the 1M top replicator copies (0.75-0.97) where
the 2M one holds them in runs 1, 3 and 5; in run 4 the 2M replicator does not bind them at all.
These are four of the five largest population drops when 1M replicators replaced 2M ones
(-6,929, -4,114, -3,309, -1,947 at +10k). Runs 2 and 8, where both hold, had the two smallest drops
(-613, -326). Run 7 (both hold, drop -3,181) is the exception; run 6 (both copy, -1,720) is middling.

**Reading:** what findings 20 called tolerance is mostly resistance by stalling on the established
parasites, not discrimination of own mutants (fresh mutants are still copied 65-73% of the time,
findings 21), which is why parasite share stays up: new parasites keep arising, and parasite
lineages adapt to the new replicators (findings 26).

**Caveats:** one trial per pair; only the 30 commonest species; the swap probe uses only the top
replicator. A direct intervention on stalling has not been done.

## 29. World-level statistical check against the paper, with COMPAT_DELETION (Nov 17)

Details: `experiments/published/cmp3.py`, `cmp3_results.txt`, `assay_pubdel.txt`,
`pooled_assay_pubdel.txt`. Runs on aida in `~/smol/runs/pubdel/`.

**Method:** the paper's three configs (box, random pairs, slot) with the old rules and
COMPAT_DELETION, 8 seeds each, 2M steps. Seeds 1101-5505 have the same starting worlds as the
October rerun (section 12); 6606-8808 are new (the random-pairs ones reuse seed 1101's layout).
`tools/assay.py` every 100k, compared over runs that survived to 2M, averaged over 1.0-1.2M and
1.9-2.0M; Mann-Whitney U against the paper's 8 runs.

| Survivors | paper (8/20) | Oct rerun, old rules (5/15) | rerun + COMPAT_DELETION (7/24) |
|---|---|---|---|
| Population, 1.9-2.0M | 10,130 | 9,690 | 9,999 |
| Parasitic share, 1.9-2.0M | 0.47 | 0.50 | 0.72 |
| Mutual share, 1.9-2.0M | 0.53 | 0.50 | 0.28 |
| Reaction time, 1.9-2.0M | 175 | 178 | 158 |
| Change in parasitic share, 1.0-1.2M -> 1.9-2.0M | -0.19 | -0.08 | -0.04 |

- Survival by config: box 3/8, random pairs 1/8, slot 3/8.
- No difference from the paper is significant (all p >= 0.06, 12 tests); ranges overlap widely
  (paper's parasitic share at 2M spans 0.17-0.89).
- Both smol reruns show a weaker second-million shift than the paper; COMPAT_DELETION does not
  close it (if anything the shift is smaller).
- Identical starting worlds diverge at once (chaos), so seeds 1101-5505 are not a paired test.

**Reading:** smol is statistically indistinguishable from the paper at n = 7-8 survivors, but a
modest difference in the second million cannot be excluded; it is not the deletion rule. Settling
it would need ~100 smol runs and fresh C++ runs (the paper's 8 runs are all there is). The
parasitism results (sections 18-28) do not depend on it: they use the paper's own worlds converted
to smol, or compare smol conditions with each other.

## 30. Dose-response: graded parasite amplification (Nov 18)

Details: `experiments/parasites/dose.sh`, `dose_summary.py`, `dose_results.txt`, `dose_*.txt`.

**Method:** PARASITEFREE 2 with `PFPROB` q: every product is placed except that an exact copy of a
non-self-copier is blocked with probability q. Mutants that cannot copy themselves always appear,
so the route to self-scan (section 27) is open at every level; only parasite amplification varies.
q = 0.25, 0.5, 0.75 run fresh; q = 0 is the section 23 controls, q = 1 the section 27 pf2 runs.
Same seeds 201-210 and set-up throughout, 2M steps. Measured share of exact copies let through:
0.75, 0.50, 0.25 (as set).

| q | 0 | 0.25 | 0.5 | 0.75 | 1 |
|---|---|---|---|---|---|
| Survive to 2M | 5/10 | 6/10 | 7/10 | 8/10 | 9/10 |
| Self-scan appears (>= 20 molecules) | 6/10 | 8/10 | 8/10 | 10/10 | 10/10 |
| Median first appearance | 122k | 125k | 114k | 76k | 83k |
| Top replicator self-scans, per-run share of snapshots (median) | 1.00 (n=4) | 0.80 (7) | 0.50 (10) | 0.40 (10) | 0.63 (10) |
| Self-reaction steps at 2M (median) | 165 | 154 | 118 | 104 | 92 |
| Length at 2M | 24 | 23 | 20 | 20 | 17 |
| Population at 2M | 9,910 | 10,402 | 10,291 | 12,086 | 12,269 |

- Spearman rho(q, per-run self-scan share) = -0.39 over 41 runs with >= 3 scored snapshots
  (t = -2.62).
- The fall is mostly between q = 0 and 0.5; from 0.5 to 1 self-scan holds the top spot about half
  the time.
- Self-reaction time, length, survival and population all move steadily with q.

**Reading:** parasite amplification selects for self-scan in a graded way, and self-scan costs
copying speed; without the pressure it is roughly neutral (comes and goes). Together with section
27: the route makes self-scan, multiplying parasites make it win.

**Caveats:** at q = 0 only 4 runs live long enough to score (survivors may be biased towards
self-scan); one trend test on 41 runs; snapshots scored every 200k.

**Added 5 Dec: what the self-copy probe costs.** Measured on these worlds (q = 0.5 and 1, three
seeds each at 100k and 2M, PHASED 1, one thread; `docs/gpu_buildout.md`, stage 3): the probe's
cache misses 0.09-2.0 times per step (0.013-0.17 per 1,000 molecule-steps), each 26-120 us,
**1-7% of the CPU time**, so PARASITEFREE barely slows a run. The lengths are skewed: the median
probe runs 120-640 interpreter steps, but 1-28% run to the 15,000-step cap (non-self-copiers
running all three trials), and single probes take up to 20-28 ms.

## 31. Time-shift matrix: parasites against host worlds from every other time (Nov 20)

Details: `experiments/parasites/timeshift.sh`, `timeshift_agg.py`, `timeshift_results.txt`. Runs on aida
in `~/smol/runs/parasites/timeshift/`.

**Method:** the 8 published runs at 200k, 400k, ..., 2M (10 times), converted and classified as
in section 18 (20k window). For every host time H and parasite time P of the same run, the H
world's parasites (class P) were replaced by parasites drawn by abundance from the P world
(`swap.py ... P`); H = P (own parasites redrawn) is the control. 3 seeds, 20k steps; 2,400 runs,
no extinctions. d = relative change in population at +10k against the control: d > 0 means the
foreign parasites are less harmful than the world's own.

| Lag (parasite time - host time) | -1.8M | -1.0M | -0.4M | -0.2M | +0.2M | +0.4M | +0.6M | +1.0M | +1.4M |
|---|---|---|---|---|---|---|---|---|---|
| median d | +0.25 | +0.12 | +0.11 | +0.08 | -0.01 | +0.04 | +0.13 | +0.36 | +0.59 |
| cells with d > 0 | 8/8 | 36/40 | 50/64 | 53/72 | 34/72 | 37/64 | 40/56 | 32/40 | 23/24 |

(+20k gives the same picture.)

- **Own-time parasites are the most harmful.** Parasites from the past are less harmful in 300 of
  360 cells (median d +0.11); from the future in 253 of 360 (+0.17). Only parasites from just
  after the host's time (+0.2M, +0.4M) are about as harmful as its own.
- **Not escalation:** under an arms race, future parasites would be more harmful than the host's
  own. They never are on median; the further in the future, the less harmful (Spearman +0.40).
- **Not cycling either:** old parasites do not regain their effect at long lags. Past
  parasites are less harmful by a roughly constant margin however old (Spearman +0.10).
- **Two phases.** Before about 1M everything changes fast (large d off the diagonal). From 1.2M
  on, parasites from 1.2-2M are interchangeable in late worlds (median d +0.02, > 0 in 99/160),
  while parasites from 1M or earlier stay less harmful there (+0.12, > 0 in 173/200).
- Runs differ: in runs 1, 3 and 5 past parasites are the less harmful; in 4, 6, 7 and 8 future
  ones.

**Reading:** parasites are adapted to their own time, and replicators move away from them for
good, but parasites do not get generally better: directional turnover (Red Queen without
recurrence), fast in the first million and nearly settled in the second. This fits the fixed-early
self-scan (section 21), the arms race of section 26 (parasites adapt to whatever replicator is
common) and the stalling of section 28, and it does not fit escalating complexity.

**Caveats:** d is relative to population, so small early worlds give large values; classes come
from one 20k window; only parasites are swapped (the replicator half was done for 1M/2M only).

## 32. QSEARCH: a "password" label test, and whether it brings escalation (Nov 21)

Details: `experiments/parasites/qsearch_summary.py`, `qsearch_summary.txt`, `timeshift_smol.sh`,
`ts_ctl.results.txt`, `ts_qsearch.results.txt`, `mutassay_qsearch.txt`. Runs on aida in
`~/smol/runs/qsearch/`, `ts_ctl/`, `ts_qsearch/`.

**Why:** section 31 found turnover, not escalation. One explanation: recognition is too narrow.
A `?` label test (2+ letters) compares its label only with the partner at the read pointer, where a
deletion-mutant parasite usually matches. Label tests do appear in the published runs (molecules
carrying one: ~0 at 100k, 15-36% by 2M in runs 1, 3, 4, 8), so evolution reaches for them.

**Switch:** `QSEARCH 1`: a `?` label test passes if its label matches anywhere in the strand under
the read pointer (best local match, same probability rule): a check that the partner carries a
tag, which tag and check can change together. With QSEARCH 0 a run is identical to before
(checked to 60k); with 1 it diverges once a label test first runs (9k in seed 201).

**Runs:** the section 23 control set-up and seeds 201-210 plus QSEARCH 1, 2M steps. Time-shift
matrices (as section 31, from smol's own checkpoints, 2 seeds, 20k steps) for these runs and for
the 10 controls.

| | ctl | QSEARCH |
|---|---|---|
| Survive to 2M | 5/10 | 7/10 |
| Molecules with a label test, median, 1.2-1.4M | 0.011-0.041 | 0.119-0.163 |
| Top species carries one | 0 of 5 throughout | 0-2 of 8 |
| Population at 2M (median) | 10,628 | 11,275 |
| Parasite share at 2M (median) | 0.27 | 0.26 |
| Own-mutant discrimination after 1.5M | ~0.25-0.32 | 0.33-0.46 (3 runs) |
| Time-shift: past parasites, median d (> 0) | +0.13 (86/105) | +0.08 (279/354) |
| Time-shift: future parasites, median d (> 0) | +0.05 (88/129) | +0.13 (255/354) |

- Escalation would make future parasites more harmful (d < 0). With QSEARCH they are less
  harmful, the more so the further ahead (+0.03 at +0.2M rising to +0.43 at +1.6M), and past
  parasites are less harmful by a near-constant margin: the same turnover as sections 31 and the
  smol controls. From about 1M the late block is nearly flat (d +0.0 to +0.15).
- Password checks spread somewhat more but stay in minor species; discrimination of own mutants
  rises a little late in the 3 runs assayed.

**Reading:** giving recognition a much larger space did not produce escalation within 2M steps.
The checks are taken up only weakly, probably because deletion-mutant parasites keep the tag and
each check costs time. So the ceiling is not (only) the narrowness of recognition.

**Caveats:** 10 runs, 2 seeds per matrix cell; the control matrix rests on the 4-5 surviving
control runs; the mutant assay covered 3 QSEARCH runs.

**Housekeeping:** the two matrices first filled aida's disk (323 GB: every swap run kept a copy of
the run's large species list). With David's OK the copies of species.tsv, copies.tsv and grid.snap
in the swap-run folders were deleted (logs, popdy, checkpoints and classes kept); both time-shift
scripts now delete them as each run finishes.

## 33. Gene and machine: does separating machinery from template bring escalation? (Nov 21)

Details: `experiments/parasites/classify_gm.py`, `gm_summary.py`, `gm_summary.txt`,
`ts_gm.results.txt`, `timeshift_extra.py`, `timeshift_extra_results.txt`. Runs on aida in
`~/smol/runs/gm/`, `ts_gm/`.

**Set-up:** the section 8 design (gene G, 100 letters, inert as code; machine M, 42 symbols, copies G
blind and translates it into a new M), with STRANDCOPY, TRANSLATE and TRANSLATE_STOP, the old
partner and turn rules and COMPAT_DELETION (as the controls), 10 seeds, 2M steps.

**Classes (`classify_gm.py`):** over a 20k window, R = makes exact copies (machines); species that
are copied but never copy are a working gene (G) if one of the three commonest machines, bound to
it, copies it and translates it into a machine that, bound to it again, copies it and makes itself;
otherwise a gene-parasite (P). A first version required genes to be all letters; evolved genes
carry the odd non-letter outside the coded part, so most working genes were classed P and the first
swap set was invalid (kept in `~/smol/runs/ts_gm_invalid/`, not deleted). The tables below are
from the corrected classification.

| Step | 200k | 600k | 1M | 1.4M | 2M |
|---|---|---|---|---|---|
| Runs alive | 10 | 10 | 10 | 10 | 10 |
| Population (median) | 9,061 | 9,336 | 9,312 | 8,720 | 9,166 |
| Machines / working genes / gene-parasites | .27/.31/.36 | .27/.44/.23 | .27/.43/.22 | .26/.40/.28 | .26/.28/.43 |
| Commonest machine length | 42 | 42 | 42 | 42 | 42 |

- All 10 runs survive (controls 5/10). The machine barely changes: 42 symbols and the same core
  in every run (e.g. run 301 at 2M: `WGXWEHHR=XEK^B?WGEW}$=?>%^F$LUBO>B^C$=?>P`).

**Time-shift matrix** (as section 32, swapping gene-parasites only; 1,000 cells, 2 seeds):

| | gene and machine | controls | QSEARCH |
|---|---|---|---|
| d by lag, all hosts: Spearman (t) | -0.15 (-4.6) | -0.12 (-1.8) | +0.10 (+2.6) |
| past / future parasites, median d | +0.030 / -0.025 | +0.128 / +0.052 | +0.083 / +0.129 |
| hosts and parasites both from 0.6M: Spearman | +0.03 | -0.18 | +0.12 |
| parasites from 0.2-0.4M vs other times, median d | +0.06 to +0.07 | +0.08 to +0.26 | +0.10 to +0.23 |
| parasites from 0.6M on vs other times, median d | -0.03 to +0.01 | +0.01 to +0.31 | +0.04 to +0.15 |

- Future gene-parasites are more harmful than a world's own (the escalation sign), but only
  because parasites from 0.2-0.4M are weaker: gene-parasites improved once, by about 0.6M.
- From 0.6M on, parasites from any time are as harmful as any other (d ~ 0, no lag trend): no
  local adaptation in time, no turnover, no further escalation.
- In the ordinary-replicator systems parasites from every other time are less harmful than a
  world's own (turnover).

**Reading:** separating machine from template removes the turnover rather than producing an arms
race. The host side (the machine) does not evolve, so gene-parasites improve once and then have
nothing to track; the system is stable (10/10 survive) and static. An arms race needs both sides to
keep changing; here the machine is frozen, probably because any change to it must come through a
translated gene mutation and the blind copier has no recognition step to improve.

**Caveats:** 10 runs, 2 seeds per cell; the 2M host row is odd (old parasites more harmful,
d -0.06 to -0.18), unexplained.

## 34. Why is the gene-and-machine machine frozen? (Nov 21)

Details: `experiments/parasites/gm_scan.py`, `gm_scan2.py`, `gm_scan3.py` (seed gene and machine,
`gm_scan*_seed.txt`), `gm_linkage.py`, `gm_linkage_results.txt`.

Section 33: the commonest machine stays at 42 symbols with the same core in all 10 runs. Three
candidate causes, tested:

**1. A fragile genetic code? No.** Every single-letter substitution in the coded part of the seed
gene (2,100), translated by the seed machine, then tested for a closed loop:
- synonymous 1.6% (the balanced random table keeps the symbol for 2.9% of single-letter codon
  changes, and the letter/opcode kind for 66.5%); a different working machine 38%; broken 60%.
  For comparison, 25-45% of an ordinary replicator's single mutants still copy themselves.
- But by position: the label head (`WGEWLHHRJXQQ`) tolerates 92-98% of substitutions; the working
  core (`^B?WGEW}$=?>%^F$LUBO>B^C$=?>%}`) tolerates 0-6% at most positions (exceptions: `}`,
  and a few symbols near the end).
- Single insertions and deletions shift the reading frame: 95% broken.
- In-frame duplications inside the core work in 19-60% of cases (2-30 letters), including
  duplications of the copy loop (e.g. `...}$=?$=?>%...`), the kind of change that built self-scan in
  ordinary replicators. So structural variation of the core is reachable.

**2. No genotype-phenotype linkage (a better machine helps all genes)? No.** Over 1-2M, each of
the 20 commonest machines copies the gene that encodes it 23-55 times (run medians) more often
than that gene's share of all gene copies would give: products are placed next to their makers,
so space links a machine to its own gene.

**3. Remaining explanation: the machine sits at an optimum.** Viable variants exist and are
linked to their genes, yet none spreads, so they are neutral (head edits, which do drift) or
worse (a longer machine translates more slowly). A blind copier has no recognition step that a
change could improve against gene-parasites (the label search is passed by any gene-parasite that
keeps the label). This is the "short and fast wins" pressure again, now on the machine.

**Reading:** a more robust codon table would not unfreeze the machine.

**4. Competition (`gm_compete.py`, `gm_compete_results.txt`, `gm_compete_probe.txt`):** the seed
pair (G0, M0) against a variant pair whose machine has a duplicated copy loop (Gv = G0's head +
encode(Mv); all three variants close the loop, taking 482-494 steps against 455). Fresh world, 500
of each of M0, G0, Mv, Gv, with or without 1,000 gene-parasites (each run's 5 commonest at 1M),
mutation off or on, 10 seeds, 30k steps. Share of Gv among both genes at 30k (0.5 = a draw):

| Variant | m0, no parasites | m0, parasites | m1, no parasites | m1, parasites |
|---|---|---|---|---|
| loop 1 duplicated `}$=?>$=?>%` | 0.39 | 0.38 | 0.38 | 0.14 |
| loop 2 duplicated `$=?>$=?>%}` | 0.25 | 0.24 | 0.24 | 0.07 |
| half loop `}$=?$=?>%` | 0.39 | 0.40 | 0.41 | 0.15 |

- Every machine, seed or variant, copies every gene-parasite it binds, for the same time (probe:
  copied share 1.00, bound time x P(bind) 220-223): a duplicated loop does not change how a blind
  copier treats parasites, unlike in ordinary replicators where it made the self-scan.
- So the variants only pay the cost (slower) and lose in every condition; parasites give them no
  edge. With mutation and parasites together they lose further (unexplained).

**Conclusion:** the machine is frozen because it is at an optimum: reachable changes are neutral
or costly, and a blind copier has nothing that a change could improve against gene-parasites. A
machine would need a recognition step on the gene before parasites could select for change.

## 35. Gene and machine with a recognition step: a possible continuing escalation (Nov 22; not confirmed, see section 36)

Details: `experiments/parasites/gm_parasites.py` (`gm_parasites_results.txt`), `gmt_setup.py`,
`gmt_pipeline.sh`, `gmt_mech.py` (`gmt_mech_results.txt`, `gm_mech_compare.txt`),
`{gmt,gmq}_summary.txt`, `ts_{gmt,gmq}.results.txt`, `ts_{gmt,gmq}.extra.txt`. Runs on aida in
`~/smol/runs/gmt/`, `gmq/`, `ts_gmt/`, `ts_gmq/`.

**What gene-parasites look like (section 33 runs):** against the commonest working gene of the same
window, 63% are shorter (median 1 letter), 69% keep the head tag the seed machine's `?WGEW` test
checks, but 70% have a different tail (last 6 letters). The tail encodes the machine's end.

**Design:** the tail-check machine MT = seed + `?OMSJ}` after the head test: the gene must carry
`BZFW` (its tail tag) or the reaction ends; with QSEARCH the test searches the whole gene, and a
partial match passes with lower probability. Gene GT = seed head + encode(MT). MT closes the loop
with GT in 510 steps (seed 455) and, against real gene-parasites from the section 33 runs, copies
28% of the bound ones (median over 10 pools; seed machine 98%).

**Runs:** gmt = MT/GT, QSEARCH 1; control gmq = seed pair, QSEARCH 1; both 10 seeds (301-310, the
section 33 layout), 2M steps. All 20 survive. Time-shift matrices as section 33 (gene-parasites
swapped; classify_gm with --qsearch).

| | gm (section 33) | gmq (QSEARCH) | gmt (QSEARCH + tail check) |
|---|---|---|---|
| Gene-parasite share, 200k -> 2M (median) | .36 -> .43 | .26 -> .28 | .28 -> .19 |
| Working genes at 2M | .28 | .27 | .45 |
| Time shift, d by lag, all hosts: Spearman (t) | -0.15 (-4.6) | +0.16 (+4.8) | -0.38 (-12.4) |
| ... hosts and parasites both from 0.6M | +0.03 | +0.21 | -0.39 (-10.0) |
| Past / future parasites, median d | +.030 / -.025 | +.011 / +.007 | +.007 / -.043 |
| Future parasites less harmful than own (d > 0) | 177/450 | -- | 109/450 |

- gmt: future parasites are increasingly harmful (median d -0.007 at +0.2M down to -0.121 at
  +1.8M); parasites from 1.4-2M are more harmful than the host's own in 65-72 of 90 cells. It does
  not stop after an early step (unlike gm), and the hosts keep up: parasite share falls.
- gmq (same rules, no tail check): no escalation; if anything the opposite sign.
- The tail check stays in the commonest machine in 10/10 gmt runs (48 symbols).

**Mechanism (`gmt_mech.py`, 2x2: machine of time A vs parasites of time B, share copied):**

| | gm | gmq | gmt |
|---|---|---|---|
| machine 200k vs parasites 200k | 0.58 | 0.52 | 0.28 |
| machine 200k vs parasites 2M | 1.00 | 0.91 | 1.00 |
| machine 2M vs parasites 200k | 0.00 | 0.00 | 0.00 |
| machine 2M vs parasites 2M | 0.40 | 0.33 | 1.00 |

- In all three sets machines change a password, the translation-start label (`$LUBO` in the
  seed: changed in 6/10, 7/10 and 6/10 runs), and late machines are immune to early parasites.
- The tail check does not cause that turnover; it changes the parasites. Those that pass it (99%
  carry the tag) are complete mimics, fully exploit their contemporary machines (1.00 against
  0.33-0.40) and keep improving.

**Reading:** a machine with a real recognition step (one that excludes most current parasites)
turns password turnover into a continuing arms race: hosts change the password, parasites become
ever better mimics of the current gene, and both sides keep moving through 2M steps. Neither
recognition alone (QSEARCH on ordinary replicators, section 32) nor separating gene from machine
alone (section 33) did this.

**Caveats:** 10 runs per set, 2 seeds per matrix cell; the mechanism probe uses only the top
machine and 5 parasites per window; the tail check was designed in, not evolved; whether the race
continues past 2M is untested.

**Re-analysis with runs as the units (Nov 22, later; `confirm_stats.py`, `confirm_existing.txt`).**
The rho and t above pool all 900 off-diagonal cells as if independent; cells of one run share a
world and each row shares a baseline, so t overstates the evidence. Per run (Spearman of d with
lag over that run's cells):

| | runs escalating (rho_run < 0) | median rho_run | within-set p (sign / Wilcoxon) |
|---|---|---|---|
| gmt | 9/10 | -0.60 | 0.02 / 0.05 |
| gmq | 3/10 | +0.30 | 0.34 / 0.51 |
| gm (section 33) | 6/10 | -0.20 | 0.75 / 0.39 |

gmt vs gmq: Mann-Whitney p = 0.06; gmt vs gm: p = 0.5 (gm runs s301 and s307 escalate as strongly
as any gmt run). Separating the two sides (least squares of log population on host time and
parasite time): in gmt later hosts do better (beta_H > 0 in 9/10) and later parasites hurt more
(beta_P < 0 in 8/10), both in 8/10 runs, against 3/10 in gmq and 5/10 in gm.

So the escalation within gmt is clear, but that the tail check causes it is not yet shown, and MT
is longer and slower than the seed machine (510 steps per copy against 455). A confirmation round
with tests fixed in advance followed (`experiments/parasites/CONFIRM_PLAN.md`); it did not
confirm the result (section 36).

**Wider mechanism assay on the original sets (Nov 22, after an outside review; `mech2.py`,
`mech2_existing.txt`).** Machines, parasites and genes covering 80% of each class, all 10 x 10
window times. Per run, mean Spearman trends of share copied (median over runs; runs with the
arms-race sign):

| | host trend (later machines vs fixed parasites) | parasite trend (later parasites vs fixed machines) | gene trend (later machines vs fixed genes) | specificity trend (genes minus parasites) |
|---|---|---|---|---|
| gmt | -0.38 (10/10) | +0.76 (10/10) | -0.43 (6/10) | +0.29 (7/10) |
| gmq | -0.85 (10/10) | +0.29 (7/10) | -0.75 (10/10) | -0.21 (4/10) |
| gm | -0.60 (9/10) | +0.72 (9/10) | -0.53 (9/10) | -0.06 (3/10) |

In all three sets later machines resist earlier parasites, but in gmq and gm mostly because they
no longer copy earlier genes either: a password change, not a defence. In gmt the resistance is
more parasite-specific (specificity trend gmt vs gmq p = 0.026, vs gm p = 0.12) and parasites
improve more consistently (gmt vs gmq p = 0.04). Suggestive of reciprocal, parasite-directed
adaptation in gmt only; the confirmation runs test it (plan addendum).

## 36. Confirmation round: the tail-check arms race is not confirmed (Nov 23)

Plan and tests fixed before the runs: `experiments/parasites/CONFIRM_PLAN.md` (with its dated
addendum). Scripts: `confirm_setup.py`, `confirm_pipeline.sh`, `confirm_after.sh`,
`confirm_check.py`, `confirm_stats.py`, `mech2.py`. Results: `confirm_primary.txt`,
`confirm_gmd_alone.txt`, `confirm_long.txt`, `mech2_confirm.txt`, `mech2_long.txt`,
`cf_*_summary.txt`, `cf_*_mech.txt`, `ts_cf_*.results.txt`, `ts_gm?6.results.txt`. Runs on aida in
`~/smol/runs/cf_gmt`, `cf_gmq`, `cf_gmd`, `gmt6`, `gmq6` and the matching `ts_*`.

**Data.** 30 new seeds (311-340) each of cf_gmt (tail check), cf_gmq (same rules, no extra test)
and cf_gmd (dummy check: same length and copying time as the tail check, excludes nothing new);
the 10 original gmt and gmq runs continued to 6M. All 110 runs survived; the completeness check
found no gaps (6,000 swaps per new set, 1,620 per extension set, both seeds in every cell, no
assay extinctions, every window with parasites).

**Primary tests (rho_run = per-run Spearman of d with the lag; negative = escalation):**

| | median rho_run [95% CI] | runs escalating | Wilcoxon p |
|---|---|---|---|
| cf_gmt | -0.46 [-0.57, -0.07] | 20/30 | 0.077 |
| cf_gmq | -0.27 [-0.69, -0.12] | 22/30 | 0.013 |
| cf_gmd | -0.16 [-0.56, +0.13] | 18/30 | 0.088 |

- P1 (cf_gmt escalates, p < 0.01): **fails** (p = 0.077).
- P2 (cf_gmt vs cf_gmq, p < 0.025): **fails**: Mann-Whitney p = 0.76, rank-biserial -0.05.
- P3 (cf_gmt vs cf_gmd, p < 0.025): **fails**: p = 0.82, rank-biserial +0.04.

No difference between the sets was detected on this measure; that is not equivalence (the CIs are
wide). The control without the check escalates on it at least as clearly as the tail check:
original gmq's 3/10 was a small sample.

**Direct mechanism assay (addendum point 1; per-run mean Spearman trends, median over runs):**

| | host trend | parasite trend | gene trend | specificity trend |
|---|---|---|---|---|
| cf_gmt | -0.68 (28/30) | +0.51 (26/30) | -0.67 (27/30) | -0.21 (9/30 positive) |
| cf_gmq | -0.72 (29/30) | +0.70 (26/30) | -0.45 (25/30) | -0.04 (13/30) |
| cf_gmd | -0.70 (27/30) | +0.54 (27/30) | -0.61 (28/30) | +0.16 (24/30) |

In all three sets later machines resist earlier parasites and later parasites exploit earlier
machines, but later machines also lose the ability to copy earlier genes. The results are
consistent with compatibility turnover rather than progressively improving discrimination.
Whether parasites select for that turnover (a password change can be adaptive escape even though
it also breaks compatibility with ancestral genes) is untested; the specificity comparison is an
operational criterion for this experiment, not a general definition of coevolution. The addendum's arms-race condition (cf_gmt specificity trend > 0 and higher than both
controls) **fails, reversed**: cf_gmt has the lowest specificity trend (vs cf_gmq p = 0.026, vs
cf_gmd p = 0.0014, both in the wrong direction). The section 35 hint (gmt 7/10) does not
replicate.

**Continuation, 2-6M (S2):** gmt6 median rho_run -0.29 [-0.57, +0.25], 6/10 escalating (Wilcoxon
p = 0.38); gmq6 +0.52 [+0.19, +0.72], future parasites less harmful (turnover, as in the
published runs). gmt6 vs gmq6 p = 0.014. No continuing escalation is demonstrated in gmt after 2M, but
the CI still allows substantial negative trends, so it is not shown to have stopped either.
Paired per run (`confirm_paired.py`, `confirm_paired.txt`; exploratory, suggested after the
results): rho_run is less negative late in 7/10 gmt runs, median change +0.50 [95% CI -0.14,
+0.81], Wilcoxon p = 0.19: no decline demonstrated. gmq: median change -0.03, p = 0.56.

**Exploratory (not in the plan; `confirm_pshare.py`):** gene-parasite molecule share falls from
0.2M to 2M in cf_gmt (0.31 -> 0.21, 22/30 runs, Wilcoxon p = 0.009), not in cf_gmq (0.29 -> 0.28)
and rises in cf_gmd (0.18 -> 0.24). At 2M the three sets do not differ (cf_gmt vs cf_gmq p = 0.18,
vs cf_gmd p = 0.72). The sets start at different parasite levels and end at similar ones; whatever the tail check does
to parasite numbers, it is a population effect, not an arms race.

**Reading (by the readings fixed in advance):** P1 fails, so section 35's claim is withdrawn.
The confirmation round did not support a tail-check-specific arms race. All three designs show
changing host-parasite compatibility (machines move to a new translation-start password, later
parasites match later machines); cumulative improvement of defence was not shown, and what
drives the turnover (selection by parasites, or something else) is unresolved. The sets are not
identical: the mechanism assay separates them on specificity, and 2-6M differs between gmt6 and
gmq6 (p = 0.014). The section 35 result came from 10 runs per set, a pooled statistic that
treated matrix cells as independent, and a control that came out flat by chance.

*Files:* the time-shift summaries `ts_cf_*.results.txt`, `ts_cf_*.extra.txt` and
`ts_gm?6.results.txt` first contained only a missing-script error (the pipeline called
`timeshift_agg.py` from a path where it did not exist); they were regenerated on Nov 23. The
primary analysis (`confirm_stats.py`) reads the simulation logs directly and was not affected.

## 37. What drives the password turnover? Contests and lineage replays (Nov 24-25)

**In brief (added 29 Nov; the section grew in stages, each kept as written).** Later
machine-gene pairs beat earlier ones without parasites (+0.21 gene share from an equal start).
The translation-start label that changed with them is close to neutral on both backgrounds
(round 2), usually silent in translation (readout), and matters mainly when its length changes
(per-transition view). Most "transitions" are shifts between long-coexisting branches (ancestry).
In lineage replays in the earlier worlds, the evolved background helps a rare founder establish
whichever label it carries. So the labels hitchhike on better machine-gene pairs; any parasite
part is at most a few percent and unresolved. Round 1's weak escape signal was partly an artefact
of contaminated parasite pools, and the first scoring of the replays undercounted lineages; both
were found and fixed, and the superseded results are kept.

Proposed by an outside review of section 36. Scripts: `pw_scan.py` (`pw_scan.txt`),
`pw_compete.py`, `pw_pipeline.sh`; results `pwc_find.txt`, `pwc_transitions.json`,
`pwc_score.txt`. Runs on aida in `~/smol/runs/pwc/`. Exploratory: no thresholds were fixed in
advance; p values are uncorrected.

**Transitions.** The password is the label after `^F$` in the machine (`LUBO` in the seed); the
machine starts translating where the gene carries its complement. Across the 90 confirmation runs
the commonest machine's password changed 136 times between consecutive windows, often back and
forth. Taking, per run, the first change whose new password was still on top at the next window,
and whose before and after machines each close a loop with a working gene of their time: 50
independent transitions (13 cf_gmt, 18 cf_gmq, 19 cf_gmd; 36 candidates dropped because the new
password did not persist, 16 because a pair did not close a loop). Correction (review, Nov 24):
5 of the 50 end at 2M, where there is no later window, so their persistence was not checked.

**Contests.** Fresh 125 x 100 worlds with the run's rules, mutation off, 30k steps: 500 old
machines + 500 old genes against 500 new machines + 500 new genes, at random cells; with no
parasites (p0), 1,000 gene-parasites from before the transition (pB) or from after it (pA); 4
assay seeds. For 18 transitions a **hybrid** could also be built: the old machine and gene with
only the password changed (label, complement tag and the label's codons), tested the same way
against the old pair. Score: the new side's share of genes at 30k (mean of the seeds); each
transition is one replicate. All 816 runs completed.

| contest | p0 | pB | pA | pB - p0 | pA - pB |
|---|---|---|---|---|---|
| evolved pairs (50) | 0.65 (47/50 ahead) | 0.71 (48/50) | 0.68 (47/50) | +0.011 (30/50, p = 0.058) | -0.006 (21/50 positive, p = 0.053) |
| password alone (18) | 0.52 (13/18, p = 0.08) | 0.54 (13/18) | 0.52 (10/18) | +0.025 (14/18, p = 0.043) | -0.014 (6/18 positive, p = 0.15) |

(Shares are medians over transitions; p from Wilcoxon signed-rank. By set, evolved pairs in
p0: cf_gmt 0.90, cf_gmq 0.58, cf_gmd 0.58.)

**Contamination found by review (Nov 24).** In 5 of the 50 transitions a parasite-pool sequence
was identical to a competing gene: two before-pools added 149 and 155 extra copies of the new gene,
three after-pools 69-120 extra copies of the old gene, biasing pB and pA in the directions
predicted for escape and erosion (p0 unaffected). Rescored without them (45 transitions; hybrids
14): evolved pairs pB - p0 +0.007 (26/45, p = 0.095), pA - pB -0.008 (18/45 positive, p = 0.028);
password alone pB - p0 +0.023 (11/14, p = 0.12), pA - pB -0.008 (5/14 positive, p = 0.39). The
escape signal of the password alone is not significant once they are removed. A second round with
the pools cleaned, a reciprocal swap and more seeds followed (`pw_compete2.py`; "Round 2" below).

**Also:** evolved genes rarely carry the exact complement of their machine's password; the label
test aligns, so a partial match finds the start. "Password" is a loose term for a label whose
matching is approximate.

**Terms.** From here, "label change" means the sequence observation (the letters after `^F$` in
the commonest machine changed); "change in recognition" is kept for a measured change in what the
`$` search does. The search aligns the complemented label to the gene (Smith-Waterman) and, with a
success probability computed from the alignment, moves the flow pointer to the alignment's end;
the `?` tail check is a separate instruction.

**Readout: does a label change change translation? (`smol-search`, a new binary that does the
`$` instruction's own computation; `pw_readout.py`, `pwc2_readout.txt`).** For each of the 50
transitions, old and new labels on the old and the new gene:
- **Silent in 30/50 on both genes** (same start position, success probability within 0.05): the
  label changed but translation starts in the same place as reliably. 33/50 silent on the old
  gene, 37/50 on the new.
- In the other 20 the change is behavioural on at least one gene: the start moves (e.g. LUBO ->
  LHBO moves it from position 16 to 6 in three independent runs) or becomes less reliable (success
  0.36-0.92 instead of 1.0). Even so, every old and new pair, and nearly every swapped pair, still
  makes its working machine: old 49/50 and new 49/50 pairs in all 10 trials; forward swaps 30/32,
  reciprocal 17/19 (one swapped pair in each direction at 0.7).
- Exact complement of the label in its own gene: 18/50 old pairs, 1/50 new pairs. Round 1's
  forward hybrids needed it, so its 18 hybrids are exactly the exact-match old pairs: its small
  effect describes that subset.
- Swap construction: forward 18 exact + 14 by codons; 14 had no unique codons for the label; 4
  were built but did not close a loop (disruptive edits the contests leave out). Reciprocal 1 exact
  + 18 by codons; 28 no unique codons; 3 did not close a loop.

So most label changes leave translation function intact, which is how a label can travel with a
fitter lineage at little cost. Whether chance, linkage or weak direct selection drove a given
label's spread is a separate inference.

**Reading.**
- Later machine-gene pairs usually retain an advantage **without parasites**. A contest of two
  common types from 50:50 in a fresh world is not the same as a rare variant establishing in its
  own neighbourhood, so this shows an advantage, not how the replacement happened. But the evolved pairs differ in more than
  the password (200k steps of other changes), so this does not say the password change itself
  is advantageous.
- The password change on its own is close to **neutral without parasites** (0.52) and gives a
  **small advantage against earlier parasites** that later parasites partly remove (+0.025, then
  -0.014): the pattern of parasite-driven escape, but small, marginal (p = 0.04 and 0.15, 18
  transitions, uncorrected) and from the subset of transitions where a clean swap was possible.
- So: later machine-gene pairs usually retained a competitive advantage without parasites;
  isolated password substitutions had small median effects on the ancestral backgrounds tested.
  This is consistent with passwords hitchhiking during adaptation, while the contribution of
  parasite-mediated selection remains unresolved.

**Wider mechanism assay (`mech2.py`, caps raised to 25 machines / 50 parasites / 15 genes;
`mech2_confirm_wide.txt`).** With the original caps the assay covered only 35-55% of each class's
molecules (`mech2_confirm_v2.txt`); with wider caps it covers 56-80%. The section 36 results are
unchanged (host trend -0.69 in all three sets; specificity trend cf_gmt -0.20, cf_gmq -0.02,
cf_gmd +0.10; cf_gmt vs cf_gmd p = 0.002). Binding, now reported separately, falls with machine
time for parasites and genes alike (binding trend -0.56 to -0.79 in all sets, 28-30/30 runs): the
loss of binding is also a compatibility change, not one aimed at parasites.

**Round 2 (Nov 24; `pw_compete2.py`, `pw_pipeline2.sh`, `pwc2_score.txt`,
`pwc2_transitions.json`).** Parasite pools cleaned of competitor sequences and rescaled; 6 assay
seeds; forward swaps (new label on the old pair) for 32 transitions, reciprocal swaps (old label
on the new pair) for 19; 1,818 runs, none missing or extinct. Focal share of genes at 30k minus
0.5, mean over transitions [bootstrap 95% CI]:

| contest | p0 | pB - p0 | pA - pB |
|---|---|---|---|
| main: new pair vs old pair (50) | +0.21 [+0.15, +0.27], 44/50 | +0.024 [-0.004, +0.050], p = 0.03 | -0.020 [-0.045, +0.003], p = 0.10 |
| forward: new label on old pair vs old pair (32) | -0.03 [-0.08, +0.02], 17/32 | +0.027 [+0.008, +0.048], p = 0.054 | -0.008 [-0.029, +0.011], p = 0.88 |
| reciprocal: new pair vs old label on new pair (19) | +0.03 [-0.03, +0.09], 11/19 | +0.007 [-0.012, +0.026], p = 0.52 | -0.001 [-0.017, +0.016], p = 0.83 |

(p: Wilcoxon signed-rank. The 45 transitions with verified persistence give the same picture:
main p0 +0.21, forward -0.03, reciprocal +0.03.)

- **The later pair's advantage without parasites is about +0.21; the label accounts for little
  of it.** Moving the new label onto the old pair gains nothing (-0.03), and taking it off the
  new pair costs little (+0.03, upper limit +0.09). So the later pairs win mainly through the
  rest of what changed, and the label is close to neutral on both backgrounds tested. This is
  the pattern hitchhiking predicts.
- **Parasite-specific effects are small and inconsistent.** Against earlier parasites the new
  label gains about 2-3 points on the old background (CI excludes 0, Wilcoxon p = 0.054) but
  not on the new background (+0.007); later parasites do not measurably erode it. On the whole
  pair the pB - p0 gain is +0.024 (p = 0.03, CI touching 0).

**Reading for section 37 as a whole.** Later machine-gene pairs usually retained a competitive
advantage without parasites (about +0.21 in gene share from an equal start). Label changes are
mostly silent in translation (30/50 on both genes), and isolated label substitutions had small
effects on both the ancestral and the later backgrounds tested (-0.03 and +0.03 in gene share).
These results are consistent with labels hitchhiking during adaptation of the machine-gene pair.
A parasite-mediated component is at most a few points of gene share and was not consistent across
contests; its contribution to the historical turnover remains unresolved. These are 30k-step
contests from an equal start in fresh worlds, not the establishment of a rare variant in its
original neighbourhood; uncorrected p values; exploratory throughout.


**Per-transition view and ancestry (Nov 24, after a second review; `pw_plot.py` ->
`pw_transitions.png`, `pw_ancestry.py` -> `pwc2_ancestry.txt`).**
- Only 13 transitions have both swaps, and they are enriched for silent label changes (10/13 silent
  on both genes; reciprocal swaps 15/19, against 30/50 overall), so "small on both backgrounds"
  rests mostly on silent changes.
- Within the 13: the whole later pair wins by +0.4 to +0.5 in 7, with both swaps near zero in 5 of
  those 7. The exceptions are **label-length changes**: LUBO -> LUB gains +0.22 / +0.24 (forward /
  reciprocal) and LUBO -> OUB +0.08 / +0.07, while LUB -> LUBO costs -0.36 / -0.23 (yet that later
  pair still wins, +0.17, so its background more than pays for its label). One behaviour-changing
  case (LUBO -> LTBO, start reliability 0.61) is strongly background-dependent: -0.46 forward,
  +0.46 reciprocal, i.e. each label works only on the gene it evolved with. Across all swaps,
  same-length label changes have median effects near 0 (forward +0.004, n = 28; reciprocal +0.002,
  n = 16, with one outlier each), while a shorter label helps (+0.08 to +0.24, n = 4) and a longer
  one hurts (-0.23 to -0.48, n = 3): the label's length (and so the machine's) matters, its
  letters mostly do not.
- **Ancestry** (species.tsv records each new species' template, so a gene's ancestry is its chain
  of templates). Of the 13, only 3 are one lineage (the old gene an ancestor of the new); in 10 the
  old and new genes are on competing branches, whose common ancestor is often the seed itself (4
  cases) or was born 0.05-0.5M steps earlier. The new label usually arose long before the
  "transition" between windows (e.g. at 42k for a change seen at 0.8-1M). So most transitions are
  shifts between coexisting branches, not new mutations sweeping, and the replays need to start
  where the label arose on its branch.

**Lineage replays (Nov 25; `pw_replay.py`, `pw_replay.sh`; results `pwr_score.txt`,
`pwr_cases.json`).** Proposed by the second review: does a rare founder leave a lineage that
establishes in the earlier, evolving world, and is that down to its background or its label? For
each of the 13 transitions with all four reconstructed pairs, the run's own checkpoint at the
earlier window (old pair dominant), mutation on, 50k steps; founders: 5 machine-gene pairs at 5
matched sites, each founder gene carrying a synonymous marker (one codon swapped for another coding
the same symbol; translation and loop closure checked) so it is a new species even where its
sequence lives in the world; the lineage is everything whose template chain reaches the founder
gene, mutants included. Established: >= 20 lineage gene-like molecules (>= 90% of the founder's
length) at +50k; 20 replicates per type; 1,040 replays. A mutation-off validation run found the
lineage to be exactly the marked founder, as it must be.

*Scoring bug, fixed before these results:* the first scoring counted only letter-only strands as
gene-like, but evolved genes can carry non-letter symbols, so many lineages were undercounted (one
founder's own gene grew from 23 to 165 copies yet scored 0). Gene-like is now decided by length;
the flawed first scores are kept as `pwr_score_v1_lettersonly.txt`.

Share of replicates established (paired by transition, 13 transitions):

| comparison | mean difference | positive / zero | Wilcoxon p |
|---|---|---|---|
| evolved vs ancestral background, new label | +0.24 | 12/13, 1 zero | 0.0005 |
| evolved vs ancestral background, old label | +0.12 | 7/13, 1 zero | 0.21 |
| new vs old label, evolved background | +0.06 | 9/13, 1 zero | 0.14 |
| new vs old label, ancestral background | -0.06 | 3/13, 2 zero | 0.034 |

- **The evolved background establishes more often**, clearly with the new label and in the same
  direction with the old one. The cleanest case is a single-lineage transition (t034, LUBO -> OUBO,
  silent): the evolved background establishes in 20/20 and 19/20 replicates with the new and the
  old label, the ancestral one in 3/20 and 2/20 - the telling hitchhiking result. t017 (competing
  branches, silent) is similar: 11/20 and 8/20 against 1/20 and 1/20.
- **The label's effect depends on the background**: the new label helps slightly on the evolved
  background and hurts slightly on the ancestral one (each label fits the genome it evolved with).
  Label-length cases behave as in the contests: in t001 the shorter old label (LUB) establishes
  more often on both backgrounds (12/20 vs 5/20 evolved, 6/20 vs 1/20 ancestral). t022 is an
  exception among silent changes: on the evolved background the new label establishes in 10/20, the
  old one in 2/20.
- **Lineages establish with the label they started with**: the share of lineage gene-like
  molecules still carrying the founder's label codons is 0.93-1.00 in every type.
- One-lineage cases: t034 as above; t032 rarely establishes in any type (1/20 each); t041 (the
  behaviour-changing label) at most 4/20 in any type.
- Rates are informative (mostly 0.05-0.55, with t034 near 1 for the evolved background), not all 0
  or 1.

**Reading.** In the lineage replays, the evolved machine-gene background helped rare founders
establish in the earlier world, with either label in the clearest cases; the label's own effect
was smaller and depended on the background it was paired with, except where it changed length.
Together with the contests and the translation readout, this is direct support for hitchhiking in
these cases: the label rose because it was linked to a background that establishes better, not
because of what the label itself does. What made those backgrounds better was not identified, and
the role of parasites remains unresolved (they are present in these worlds but were not varied).
Exploratory; uncorrected p values; 13 transitions.

## 38. Test of the findings-16 prediction: neighbourhood x genotype (Nov 29-30)

Plan, tests and readings fixed before the runs: `experiments/whyfail/F16_TEST_PLAN.md` (commit
991ea0f). Script `f16_test.py`, `f16_pipeline.sh`; sites `f16_sites.json`; results
`f16_score.txt`, `f16_results.json`. Runs on aida in `~/smol/runs/f16/`.

**Scope.** This is about the barrier to *entering* the processive state (why spontaneous
processive lineages usually fail on arrival), not about whether anything lies beyond it.

**Design.** seed21021 at 9.9M, chemistry and mutation unchanged. An adjacent pair of W26 (S21
family) or of E1 (unrelated processive) replaced the residents at 60 family sites (>= 70% of the
10 neighbouring cells carry the `>C$==` copy core; median 0.75) and 60 non-family sites (< 30%;
median 0.08), drawn at random with Chebyshev spacing >= 4 between any two sites; W26 and E1 at the
same site share their random streams. 240 runs of 200k steps, lineage traced; all completed.

**Establishment** (processive share >= 10% at 200k and the introduced lineage alive or spread):

| | family sites | non-family sites | family advantage |
|---|---|---|---|
| W26 | 16/60 (0.27) | 9/60 (0.15) | +0.12 |
| E1 | 8/60 (0.13) | 18/60 (0.30) | -0.17 |

- **Interaction (primary): D = +0.28, one-sided permutation p = 0.005. Passes.** W26 does better
  among its own family and E1 does worse there: the pattern predicted, including the reverse for
  E1. Which neighbourhood helps depends on the newcomer.
- W26 alone, family vs non-family: 16/60 vs 9/60, one-sided Fisher p = 0.088 (not significant on
  its own).

**Mechanistic readout** (first 5k steps: placed products of residents running their code on a
lineage member; share that are new lineage members):

| | products | pooled member share | sites with >= 5 products | median site share |
|---|---|---|---|---|
| W26 family | 329 | 0.48 | 25 | 0.40 |
| W26 non-family | 417 | 0.46 | 26 | 0.42 |
| E1 family | 416 | 0.39 | 30 | 0.39 |
| E1 non-family | 260 | 0.43 | 16 | 0.43 |

- W26 site share, family vs non-family: medians 0.40 vs 0.42 (difference 95% CI -0.18 to +0.28),
  one-sided Mann-Whitney p = 0.40. Interaction on site shares (17 sites with both genotypes
  qualifying): D = +0.27, p = 0.097.
- The pooled shares lean the predicted way for both genotypes (W26 +0.03 at family sites, E1
  -0.04), but the differences are small and not significant. The faithful-copying mechanism
  findings 16 proposed (residents of the newcomer's own family copying it into new members) is
  not shown by this readout. The number of resident-on-member products also runs the other way
  for each genotype: fewer at W26's family sites (5.5 per site against 7.0) and more at E1's
  (6.9 against 4.3), i.e. newcomers are used as templates less often among compatible residents.

**Reading, by the readings fixed in advance.** Neither "supported" (establishment interaction
significant *and* mechanistic readout agreeing) nor "mechanism real, effect smaller" (the reverse)
applies, and the account is not "wrong" (W26 does better at family sites, E1 worse, and the
interaction is significant). By the plan this is **inconclusive overall**, with a clear split:
the neighbourhood x genotype interaction on establishment is **confirmed on new, well-spaced
sites**, while the specific copy-fidelity mechanism is **not supported** by the first-5k-step
readout. What the data suggest instead (not tested in advance): compatible neighbours help
mainly by exploiting the newcomer less (fewer resident-run copies of it), not by copying it more
faithfully. Caveats: few copy events per site (median about 5), so the mechanistic readout has
less power than planned; one world state (seed21021 at 9.9M); two genotypes.

## 39. Does a processive ecology transition again? Continuations (Nov 30 - Dec 1)

Plan and criteria fixed before the results: `experiments/continue/CONT_PLAN.md` (commit 4bec08a).
Scripts `cont_setup.py`, `cont_scan.py`, `cont_pipeline.sh`, `restore_classic.sh`; results
`cont_summary_small.txt`, `cont_small_scans.json`; exploratory `cont_motif.py` ->
`cont_motif_small.txt`. Runs on aida in `~/smol/runs/cont/`.

**Design.** The three worlds where a processive lineage established in findings 15 (base rep3,
base rep18, clustered rep35), from 10.3M, 4 reseeds each, continued 10M steps to 20.3M with
chemistry and mutation unchanged: 12 runs, all completed, none extinct. The big world
(`big/classic_400x300`, restored from S3 with its checksum verified) was continued from 9.8M to
15.0M (added below).

**The pre-registered criterion did not work as intended.** A "next transition" was defined as
novel molecules (normalised edit distance > 0.3 to every sequence of the species making up 90% of
molecules 1M steps earlier) at >= 10% for >= 3 consecutive samples, with a self-copier among them.
It is met in all 12 runs (streaks 3-45 samples), but because novel molecules are >= 10% in almost
every sample of almost every run: these processive populations are diverse and keep changing,
so within any 1M steps most molecules move more than 0.3 from the previous dominant set. The
criterion was validated only for sensitivity (it flags the original processive transition in the
disturbance run), not for specificity in an established processive world. So it cannot separate an
invasion from ongoing churn, and **no "next transition" is claimed on its basis**. The readings
fixed in advance therefore cannot be applied as intended; what happened is described instead.

**Processive state (the other pre-set criterion, share < 1% for >= 3 samples):** lost in 3 of 12
runs (base rep3 r1 and r2, base rep18 r2), all from the base worlds; a fourth (base rep3 r3) fell
from 0.75 to 0.1-0.3. All 4 clustered-rep35 reseeds kept it (0.90-0.95 at the end). So the
processive state is not stable in every world: 3 of 8 base-world reseeds lost it within 10M steps.

**What happened (descriptive):**
- **Persistence with lengthening** (6 runs: base rep18 r1, r3, r4; base rep3 r4; clustered r3,
  r4): processive share 0.79-0.93 throughout, molecule-weighted median length rising from 46-69
  to 115-169 symbols. The dominant sequences are long, diverse, with repetitive stretches; the
  copy region is still recognisable (e.g. `...>CDQHP$===?`).
- **Loss and reversion** (base rep3 r2): processive share 0.91 -> 0 by 18M, and the S21-family copy
  core `>C$==` returned to 62% of molecules: back to the non-processive resident family.
- **Sharp replacement by much shorter processive replicators** (clustered r2, and in a milder form
  r1): in r2, between 11.4M and 12M a ~16-symbol replicator (`?=?R>O>B^$O%>C^>` and relatives)
  swept from rare to dominant (novel share 0.99 at 11.4M; median length 66 -> 19 in 0.6M steps) and
  held 0.93-0.96 processive to the end, median length 16. In r1, ~30-symbol forms
  (`====T=====?X>J>B^$O%>C$$HH=V>YXX`) with the copy loop rearranged took over by 12M.
- *Exploratory motif check (added after the results):* the S21 copy-core motif `>C$==` fell from
  28-58% to about 0 in every run except base rep3 r2 (where it returned with the non-processive
  family). The motif test is crude: the copy region is usually rearranged rather than lost.

**Reading.** Within 10M steps the processive state is not an end point: it was lost in 3 of 12
runs, replaced by much shorter processive forms in 1-2, and elsewhere persisted while lengthening
two- to threefold and diversifying. Whether any of this is a transition to a new organisation
cannot be settled by the criterion we fixed (it was not specific enough). The clearest candidate,
the sweep of a ~16-symbol replicator in clustered r2, goes towards "short and fast", the same
pressure seen throughout, not towards greater complexity. The lengthening in the persisting
worlds is the more interesting open point: it echoes the big world's second transition (processive
replicators about twice as long, section 10), but whether the extra length does anything (or is
repetitive filler) was not tested.

**Addendum (Nov 30): what the lengthening is** (a separate analysis session; `cont_settle.py`,
`cont_settle_results.txt`, `cont_settle_results.json`; exploratory, checked against its own
output before adding here). Early (~11.4M) vs late (~20.2M) top replicators of each run, traced
step by step (`smol-react --steptrace`), probed pairwise, and competed 50:50 (1,000 + 1,000, 20k
steps; 3 seeds with mutation off, 2 with it on):
- **The extra length is mostly unexecuted.** In the lengthening runs opcode density falls from
  24-50% to 13-24% and the executed fraction of the string from 51-92% to 28-70% (e.g. a
  158-symbol base rep3 r3 replicator executes 28% of itself); exact self-copies per 5,000 steps
  fall from 23-40 to 16-20. Clustered r3 is the exception: its 84-symbol late form is 57%
  opcodes, executes 86% of itself and makes 31 copies per 5,000 steps.
- **Length wins by taking over relatives.** When two molecules bind, the one whose aligned region
  starts later is the active copier. In most lengthening runs the self-binding start moves right
  as filler is inserted ahead of it (e.g. base rep3 r4 39 -> 99, clustered r4 22 -> 84; base
  rep18 r1 is an exception, 70 -> 74). In the early-vs-late contests the outcome splits on
  whether the two still bind each other: where they do, the later form is always the copier and
  wins (late share 0.94, 0.59, 0.98); where they no longer bind, the shorter, faster early form
  wins (0.22, 0.06, 0.004, 0.001). So longer forms spread by hijacking shorter relatives that share
  their binding motif, and are less fit once that link is gone.
- **All three runs that lost the processive state bloated first** (median length 104-143) before
  collapsing.
- **The compact form beats the bloated ones.** The 16-symbol replicator of clustered r2 executes
  all of itself, makes 83 exact copies per 5,000 steps, beats its 69-symbol ancestor (0.91) and
  every bloated 113-129-mer tested (0.99-1.00); after it took over, novel molecules stayed rare for
  the remaining 8M steps.
- **Caveat on "the same algorithm":** copying stays processive throughout, but the analysis's own
  executed-grammar comparison marks 5 of 9 runs as a changed program (e.g. clustered r1 and r3 late
  forms copy through long repeated `=+` stretches without the early loop). The contests are small
  (3 + 2 seeds, no statistics).
- **Metric note:** global edit distance and substring containment both fire constantly here
  (median rolling distance 0.59-0.76 per 1M) because unexecuted filler drifts fast; executed
  grammar, functional mode and early-vs-late contests are what revealed the dynamics.

**Part A reading (small worlds).** In 120M small-world steps inside the processive state no new
kind of replicator appeared: populations either bloated through intra-lineage takeover (sometimes
collapsing back to a non-processive ecology) or snapped down to a compact processive optimum and
stayed there; program variations stayed within processive copying.

**Big world (added Dec 1).** `big/classic_400x300` continued from 9.8M to 15.0M (restored from
S3, checksum verified; results `cont_big_proc_scan.json`, `cont_settle_big.txt`). The rolling
novelty scan was stopped after 2.5 hours on this 116k-molecule world, since the criterion had
already proved non-specific; the processive scan and the functional census (`cont_settle.py
--checkpoints`) completed.
- Processive share 0.83-0.90 at every 200k sample from 10.0M to 15.0M, with no trend; population
  116-117k throughout.
- Functional census (200 molecules per 1M): processive self-copiers 0.54-0.57, one-copy 0.02-0.06,
  non-self-copying 0.40-0.42, unchanged; median length 50-74, no bloat. (The lower processive
  share here than in `transition_scan.py` is expected: `transition_scan.py` probes each
  molecule's canonical free sequence from `species.tsv`, whereas `--checkpoints` probes the raw
  checkpoint strand buffer, which for active molecules mid-copy includes the partial copy
  currently appended to their tail.)
- The population stays highly diverse (the commonest species is 0.3-0.5% of molecules) within one
  processive family whose copy region keeps the same arrangement (`>C%...$==..=?..>`); the dominant
  variants turned over around 12.8-13.8M (opcode-skeleton novelty 0.35-0.58 against the previous
  1M) and the novelty fell back to 0.01-0.03 afterwards, with the same functional mix.
- So the big world, which made the processive transition at 3-4.5M, shows no further transition
  in 5.2M more steps: a stable, diverse processive ecology, neither bloating nor collapsing.

**Part A reading (complete).** In 120M small-world steps and 5.2M big-world steps inside the
processive state, no new kind of replicator appeared. Small worlds either bloated through
intra-lineage takeover (and in 3 of 12 runs collapsed back to a non-processive ecology), snapped
down to a compact processive optimum, or persisted; the big world stayed a stable, diverse
processive ecology. Together with findings 14-16 and 38 (how the processive state is entered),
this closes Part A: baseline Stringmol makes one or two structural transitions, the last being the
processive one, and then settles into churn within it.

## 40. Phased grid update (PHASED, THREADS): gates, speed, validation (Dec 3)

Spec `docs/phased_update.md`; branch `phased`; plan fixed before the runs in
`experiments/phased/PLAN.md`. Scripts and outputs in `experiments/phased/` (`gates.sh` ->
`gates_results.txt`, `p5_speed.sh` -> `p5_speed.tsv`, `val_run.sh`, `val_summary.py` ->
`val_results.txt`, `snaps.py` -> `val_snaps.png`). Runs on aida in `~/smol/runs/phased/`, built
in `~/smol-phased` (`~/smol-src` untouched).

**What PHASED 1 does.** Cells get 3x3-block colours (125x100: 20 colours, 400x300: 12) so that
same-coloured cells are >= 3 apart on the torus. Each step, the colours come in a random order;
in each phase the molecules anchored on that colour act, a free molecule on its own cell and a
bound pair only on its active member's cell (the default update lets a pair act when either
member is drawn: a deliberate difference). Every action reads and writes only within radius 1 of
its anchor (audited in code, and checked on every array access in debug builds), so a phase runs
on THREADS threads. Each action has its own random stream (one world-RNG draw per step, mixed
with the anchor cell), and slot allocation, new species ids, observer calls, OFFSPRINGLOG totals,
energy-ledger sums and diagnostic log lines are applied after each phase in cell order.
Rejected: TWOSIDED, DISPLACE, VERTICAL, DEPTH > 1, TRACESEQ. STRANDCOPY/TRANSLATE are supported
(one-sided, only the active builds a nascent strand). `smol resume --set KEY=VALUE` switches it
on for an existing checkpoint.

**Gates (all pass).** P1: with PHASED off, popdy, species, copies, lives, energy logs and
checkpoints are byte-identical to main for base (seed 18018), B1 (`CELL_ENERGY 1`, `LYSIS 2`,
`E_INFLUX 0.015`; seed 21021, chosen because under PHASED it survives 100k with many stalls,
lysis and LYSIS 2 releases) and `PARASITEFREE 2` (`PFPROB 0.5`), 100k steps. P2: PHASED 1
byte-identical for THREADS 1, 2, 4, 8, same configs. P3: 50k + resume == 100k in one go (without
SPECIESFORGET and OFFSPRINGLOG, which make any resume inexact). P4: unit tests for the
colouring (9 grid sizes), thread invariance under 6 option sets, no molecule acting twice and
pairs acting as one, seeds skipping step 1 as in the default update, the B1 energy ledger
closing every step, resume, and the rejections.

**Speed (P5; 2000 steps resumed from the big worlds, aida, two big B1 worlds running alongside):**

| world | PHASED 0 | PHASED 1, THREADS 1 | 2 | 4 | 8 |
|---|---|---|---|---|---|
| classic 400x300 at 9.8M (116k molecules) | 67 | 63 | 121 | 232 | 344 |
| big_b1 at 8.1M (112k molecules) | 57 | 57 | 111 | 199 | 281 |

steps/s; 8 threads give about 5x the current update. (Prefetching the coming anchors, as the
default sweep does, was needed: without it one thread ran at 45 steps/s, `p5_speed_v1.tsv`.)

**Validation (pre-registered).** The same 30 seeds as the Part B Stage 1 base arm, PHASED 1,
2M steps, compared with that arm:

| measure | current update | PHASED 1 | p | Holm p |
|---|---|---|---|---|
| alive at 2M | 14/30 | 7/30 | 0.10 | 1 |
| median length 0.5M / 1M / 2M | 32 / 27 / 34 | 34.5 / 29.5 / 25 | 0.84 / 0.54 / 0.77 | 1 |
| molecules 1M / 2M | 9.0k / 10.9k | 9.9k / 11.5k | 0.32 / 0.056 | 1 / 0.67 |
| parasitic share 1M / 2M | 0.70 / 0.66 | 0.58 / 0.81 | 0.56 / 0.25 | 1 |
| mutual share 1M / 2M | 0.31 / 0.34 | 0.42 / 0.19 | 0.56 / 0.25 | 1 |
| self-scanner by 2M | 14/30 | 8/30 | 0.18 | 1 |
| QNN 0.1-2M (alive at 2M) | 0.38 | 0.29 | 0.17 | 1 |

No comparison differs after Holm correction, and the survival gap (23 points) is inside the
25-point limit, so by the rule fixed in advance: **no detectable difference at this sample
size.** That is not equivalence, and the margin is thin: survival halved (14 -> 7), almost all
of it from early deaths (in the PHASED arm 22 of 23 deaths came before 500k, against 13 of 16 in
the base arm), and the gap sits just inside the limit. With 30 seeds a real effect on early
survival of this size could easily be missed. Snapshots (first three survivors per arm at 0.2M,
1M, 2M, coloured by role) show the same repertoire in both arms: replicator patches with
parasites at their edges and empty space early, and in some worlds by 1-2M a dense state in
which most molecules belong to species with no role in the preceding 100k steps (grey; PHASED
s23023 is almost entirely so at 2M, base s21021 and s22022 mostly). No qualitative difference
was seen.

**Reading.** The phased update is fit for use as a faster stand-in for the current update on the
measures we use, with one flag: whether it lowers early survival needs more seeds (e.g. 100
per arm) before anything that depends on survival is run with it.

**Early-survival check (Dec 4; `PLAN_survival.md`, fixed before the runs; `surv_results.txt`).**
Both arms brought to 100 seeds (70 new seeds each, run to 500k), one pre-registered measure:
alive at 500k. Every run was checked for an extinction record or a complete 500k checkpoint.

| | current update | PHASED 1 | |
|---|---|---|---|
| **primary: all 100 seeds** | 67/100 | 59/100 | +8 points, 95% CI [-5, +21]; Fisher p = 0.31 |
| 70 new seeds, paired (replication) | 11 alive only here | 12 alive only here | exact McNemar p = 1 |
| 70 new seeds, unpaired | 50/70 | 51/70 | Fisher p = 1 |
| first 30 seeds (where the gap was seen) | 17/30 | 8/30 | Fisher p = 0.035 |

**No detectable difference in survival to 500k.** The independent 70 seeds show no gap at all
(50 vs 51 alive), so the gap in the first 30 seeds, which prompted the check, was chance.
(Survival at 100k/200k/300k over all 100 seeds: 83/75/73 vs 74/66/63; these totals include the
first 30 seeds.) The survival flag above is lifted.

**Side checks (Dec 4).** *Resume with SPECIESFORGET and OFFSPRINGLOG* (default update, base seed
18018 and B1 seed 21021, 100k in one go vs 50k + resume): the dynamics resume exactly (RNG
state, every molecule's position, string and bond, `energy.tsv`, molecules per popdy sample),
but the logs do not. Species ids diverge from the first new species after the resume: at a
checkpoint an uninterrupted run forgets only species that are absent *and* older than the
previous sweep, while a resumed run reloads only the species alive at that moment, so a
sequence that vanishes and returns gets a new id after a resume. `species.tsv`, `popdy`,
`copies` and `energy_sp.tsv` differ by that relabelling; `lives.tsv` also differs because birth
steps are not checkpointed (lifetimes of molecules alive at a resume count from the resume).
So resumed Stage 1 runs are sound for anything computed from the world state or species-blind
counts; measures keyed by species id across a resume (identity continuity, QNN at the resume
window) carry a small relabelling effect. *`tools/assay.py` early stop:* output byte-identical
before and after the change (base s21021 and PHASED s20020, 0.5M/1M/2M).

## 41. GPU spike: PHASED on CUDA (Dec 4)

Spec `docs/gpu_phased_spike.md`; branch `gpu-spike`; crate `smol-gpu/` (host in Rust with
`cudarc`, kernels in `smol-gpu/kernels/phased.cu`). Scripts and outputs in `experiments/gpu/`
(`correct.sh`, `speed.sh`, `batch64.txt`); runs on aida in `~/gpuruns/formal2/` (built in
`~/smol-gpu`; `~/smol-src` untouched). One RTX 5060 Ti used throughout.

**What was built.** The classic chemistry under `PHASED 1` on the GPU, meant to be bit-exact with
CPU `PHASED`. Molecules are stored by cell (nothing moves under PHASED), so a product is written
straight into its cell; slot indices are labels kept for the checkpoint. Per phase an act kernel
runs one thread per anchor (the same code paths as `Local::act_free`/`act_pair`, seeded as on
the CPU). Once per step a merge kernel applies the events in phase, then anchor-cell order: the
free list as the CPU's stack (Removed pushes, a placed product pops) and every species lookup
the CPU makes, logged as a 128-bit sequence key; the host assigns ids from that stream in order
(`species_of_keyed`). One merge per step gives the same result as one per phase because nothing
a merge writes is read again in the same step (products and released molecules have had their
turn). `smol-gpu resume/run` takes several inputs as one batch; `--check` compares the whole state
with the CPU world after every step.

**Correctness: all gates pass** (`correct.txt`, final build):

| gate | result |
|---|---|
| G0 branch `smol` (checkpoint writer refactored) vs main, PHASED 0 and 1, 20k steps | all logs and checkpoints identical |
| G1 big classic world 9.8M + 1000 steps | checkpoint byte-identical |
| G2 64 small classic worlds + 1000 steps, one GPU batch | 64 of 64 byte-identical |
| G3 fresh start, `designs/base.conf` + PHASED 1 | identical: seed 20020 at 100k; 8008 and 18018 die out (61,356 / 54,115) and the GPU stops at the same step |
| G4 `--check`, every step | identical: 4 worlds x 5000 steps (one with species.tsv); 2 x 1000 with every alignment cooperative, without the binding cache, and on the warp path; 1 x 1000 queued |

The speed runs' outputs were compared too: big world identical, 64 of 64 batch worlds identical.
So the PHASED validation (section 40) carries over to the GPU build.

**Speed** (`speed.tsv`; 2000 steps, aida otherwise idle; run minus 0-step resume):

| test | CPU | GPU | GPU / CPU |
|---|---|---|---|
| (a) classic 400x300 at 9.8M, steps/s | 115 (THREADS 1), 435 (THREADS 8) | 1381 | **3.18x** THREADS 8 (12x THREADS 1) |
| (b) 64 small worlds (`batch64.txt`), molecule-steps/s | 65.2M (one THREADS 1 process per world, 10 at a time) | 120.1M (one process) | **1.84x** |

The CPU baseline is higher than in section 40's P5 (435 vs 344 steps/s at THREADS 8): P5 had two
big B1 worlds running alongside. **Against the gate: go on (a) (>= 3x); (b) is in the "report
and decide" band.** (b) used one of the two cards, and leaves the CPU nearly idle.

**Where the time goes.** The step is latency-bound, not throughput-bound: a phase lasts as long
as its slowest action. Big world (nsys, warp mode): act kernel 68 us per phase (12 phases), merge
25 us per step, about 5200 actions per phase. In the small worlds the strings are long (median
raw length 281 vs 65), and alignment dominates: 2.6M DP cells per world-step vs 0.3M per step for
the whole big world, mostly binding-cache misses between long strings (about 11k cells each).
What made the difference, in order:

| change | big world steps/s | batch mol-steps/s |
|---|---|---|
| first exact version (every alignment serial on its thread) | 19 | - |
| each thread's DP row contiguous | 31 | - |
| large alignments computed by the whole warp (probe, then replay) | 270 | 29M |
| binding cache on the device (keyed by sequence; 97.5% / 98.9% hits) | 871 | 64M |
| one merge per step instead of one per phase | 1190 | 66M |
| large alignments queued and computed by blocks across the GPU, columns in registers | (warp kept: 1184 vs 1111) | 118M |

A timing-only build without alignments (wrong dynamics) ran the batch at 205M molecule-steps/s:
the ceiling for the rest of the step. What remains in (b) is the dependency chain of single
long alignments (about la + lb/4 steps), which is near the critical path of one Smith-Waterman
DP. More speed for long-string worlds would have to come from avoiding those alignments (e.g.
reusing DP rows between sequences that share a prefix), not computing them faster.

**Deviations from the spec.**
- A binding cache was added (the spec had the spike align every attempt and report the cost:
  without it the big world ran at 270 steps/s). Results do not depend on it (G4 nocache).
- One merge per step rather than per phase (exact, argued above); no CUDA graphs (launches
  take a median 2.8 us each, 13 per step for the big world).
- Two ways of computing large alignments; default warp for one world, queue for a batch (measured).
- The validation runs' configs have `SPECIESFORGET 1` and `OFFSPRINGLOG 1` (rejected on the GPU);
  both sides ran with them off (`--set`); neither changes the dynamics.
- G3 as specified used `designs/base.conf`'s seed 8008, which dies out under PHASED 1 before
  100k; 18018 does too; 20020 reaches 100k. All three are reported.

**A CPU quirk found on the way.** A product longer than MAXLEN gets the species of its whole
sequence (`place_product` keys it before `Strand::new` truncates), so a free molecule's species
does not always match its strand, and the CPU binding cache (keyed by species) is not strictly
speed-only in that case. It needs a 2001-symbol strand cut at position 0; never seen to matter.
The GPU keys its cache by the stored sequence.

**Building out would take:** periodic checkpoints and the logs (popdy, species.tsv with
parents and birth steps, copies.tsv, grid.snap, live view; mostly host work from data already on
the device or in the species stream); the options rejected now (CELL_ENERGY/LYSIS/E_STEP,
PARASITEFREE, STRANDCOPY/TRANSLATE, DECAY_CHEM, DECAY_INDEPENDENT, RATE, COMPAT_*,
ENCOUNTER_TURN, QSEARCH, BINDLEN, BIND_T, OFFSPRINGLOG, DISTURB, DAMAGE, SPECIESFORGET), each
with a `--check` run against the CPU; and both cards (one batch or one big world each).

**What it means for run lengths.** At 1381 steps/s a big classic world goes from 9.8M to 30M in
about 4 hours, a fresh one to 30M in about 6 (if the rate holds; it is measured at 9.8M, and a
long-string state would be slower, nearer the batch's ratio). CPU PHASED THREADS 8: about 19
hours; the default update: 2.5-5 days (67 steps/s in P5 with other runs alongside; idle it is
probably near PHASED THREADS 1's 115, not measured).

## 42. GPU build-out, stage 1: smol-gpu with smol's full output (Dec 4)

Spec `docs/gpu_buildout.md` (stage 1); branch `gpu`. Gates `experiments/gpu/buildout.sh`
(results `buildout_results.txt`), speed `experiments/gpu/speed_b5.sh` (`speed_b5.tsv`); runs on
aida in `~/gpuruns/buildout3/` and `~/gpuruns/b5final/`, built in `~/smol-gpu`.

**What was built.** `smol-gpu run/resume` now writes everything `smol ... --set PHASED=1` writes
for the classic chemistry: popdy001.dat, species.tsv (id, birth step, parents, sequence),
copies.tsv, grid.snap, live.grid/live.json, checkpoints with KEEPCKPT and CKPTKEEPEVERY, GZIPLOGS
members, SPECIESFORGET, the progress lines (identical apart from the steps/s figure), EXTINCT,
plus `--nsteps`, `--steps`, `--set`, `--reseed`. The bytes are written by the same code as the
CPU's: `src/output.rs` gained data-level entry points (`popdy_counts`, `snapshot_frame`,
`live_pick`/`live_frame`, `progress_line`, `prune_checkpoints`, `read_species`) that `smol`
itself now calls (B0 shows its output unchanged). On the device, each species lookup in the
stream is a record (key, kind, step, the bond's species handles, the sequence in a per-world
byte arena, copied when the action runs because a cut zeroes a product's bytes). Per-world
counters (summed per block) and a log of kin binds whose handles differ (resolved on the host)
give the progress line. After each drain, a resolve kernel replaces every handle in the cells by
its id, so the host keeps only one drain's ids (the spike's id table grew without bound).

**Correctness: all gates pass** (final build):

| gate | result |
|---|---|
| B0 branch `smol` vs main, PHASED 0 and 1, base.conf to 20k with every log on, and resumed 10k to 20k | every file and stdout byte-identical |
| B1a base.conf fresh, SPECIESFORGET, GZIPLOGS, COPYEVERY 1000, CKPTEVERY 50k | identical (bytes, stdout): seed 20020 to 100k; 8008 and 18018 die out at 61,356 and 54,115, at the same step on the GPU |
| B1b big world 9.8M + 20k steps, its run.conf logging, CKPTEVERY 10k | 9 files and stdout byte-identical |
| B1c 16 validation worlds as one batch, 10k steps, SPECIESFORGET, CKPTEVERY 5000 | 16 of 16 identical |
| B2 GPU to 50k then CPU to 100k, and CPU then GPU | both identical to the straight CPU run (logs decompressed) |
| B3 `--check` every step (correct.sh's G4, plus 2 worlds x 3000 with SPECIESFORGET) | identical every step |

**Speed** (`speed_b5.tsv`; 5000 steps, two repeats, loop time as reported by the binary; aida
otherwise idle):

| test | steps/s or molecule-steps/s |
|---|---|
| (a) big world 9.8M, its logging (POPDY 1000, SNAP 10000, LIVE 200) | 1224, 1220 steps/s |
| (b) the same, logging off | 1236, 1231 |
| (b) the spike's build, logging off, same session | 1325, 1322 |
| (c) (a) on both cards at once | 1217 / 1229, 1217 / 1227 (no detectable slowdown) |
| (d) 64 small worlds, one batch, their own logging (SPECIESFORGET, GZIPLOGS, POPDY 100) | 104.0M, 104.1M molecule-steps/s (spike, logging off: 120.1M) |

**Against the target (90% of the spike's 1381 steps/s on the big world): not met as stated.**
With logging the big world runs at 88% of 1381, and at 92% of the spike measured in the same
session (the spike itself gave 1322-1325 here, not 1381). Logging costs about 1% (a vs b); the rest
is the larger event records and arena copies in the act kernel and the drain's host work (the
kernel counters cost about 0.3%, measured by compiling them out). What brought it from 1173 to 1220:
one download of the drain's small values instead of six, counters read only for progress lines,
fast hash maps for the host's species map and copies.tsv's counts (the big world makes ~336
products per step), the drain interval raised from 100 to the smallest output interval, each
batch's outputs written while the GPU runs the next, and the live view not sorting 116k
molecules. For the batch, the first version ran at 71M: per-world host work (mostly
gzip-compressing long new-species lines) ran serially for 64 worlds; it now runs on all cores.

**Deviations from the spec.**
- Drains happen at every output step and at most every smallest-output-interval steps (100 for
  small worlds, 200 for the big one); there is no "near full" drain. The buffers hold 0.1
  lookups per cell per step (seen: about 0.003) and 32 bytes of sequence per lookup on average.
  An overflow stops the run with an error naming `--drain`.
- B1b runs without the big world's species.tsv.gz (7.5 GB): species ids start at NEXTSPECIES with
  an empty map on both sides, as the spike's G1 did.
- B1c forces CKPTEVERY 5000 (to exercise checkpoints and SPECIESFORGET in a batch) and
  OFFSPRINGLOG 0 (stage 2) on both sides.
- B2 compares gzip logs decompressed (members split where a run stops) and checkpoints without
  their NSTEPS line (the first leg's config has NSTEPS 50000), as PHASED's P3 did.
- B5 times the step loop as reported by the binaries: subtracting a 0-step run's wall time, as
  speed.sh did, varied by up to a second here.
- smol-gpu's own messages, including its summary line, go to stderr; a batch's progress lines go
  to `log.txt` in each run directory (`--log`).
- A bug found by B1a and fixed before the final run: a fresh run's SPECIESFORGET cutoff starts at
  1 (World::new), not at NEXTSPECIES (only `smol resume` sets that); the GPU forgot an absent seed
  species one checkpoint early (visible only in the "forgot N" line).

## 43. Speed baseline: smol vs the original C++ Stringmol (Dec 4)

Plan `experiments/upstream_speed/PLAN.md` (committed before the runs), script `run.sh`, results
`results.tsv` and `log.txt`; runs on aida in `~/upspeed/r2`. Every engine starts from the same
world: run 2 of the published runs (RSOS 8:210441) at step 2,000,000, 125x100, 9,078 molecules
(1,702 free, 3,688 bound pairs mid-reaction). The C++ restarts from its own snapshot and
generator state; smol from the same snapshot converted by `tools/pub_to_ckpt.py`. Light logging
on both sides; aida otherwise idle; each run twice (the repeats agree within 4%).

| engine | rules | ms/step | steps/s | molecule-steps/s | vs C++ dev+PRs |
|---|---|---|---|---|---|
| C++ upstream `dev` (109be57) | paper | 1,537 | 0.65 | 5.9k | 0.004x |
| C++ `dev` + open PRs #55, #53, #54 | paper | 5.77 | 173 | 1.57M | 1x |
| smol, default update | paper | 0.49 | 2,030 | 18.7M | **11.7x** |
| smol, default update | smol's | 0.52 | 1,919 | 17.7M | 11.1x |
| smol PHASED, THREADS 1 | smol's | 0.57 | 1,754 | 16.0M | 10.1x |
| smol PHASED, THREADS 8 | smol's | 0.22 | 4,606 | 42.1M | 26.6x |
| smol-gpu (one RTX 5060 Ti) | smol's | 0.31 | 3,280 | 30.0M | 18.9x |

(Means of the two repeats. 50 steps for upstream `dev`, 5,000 for the rest; C++ "paper" rules are
its own; smol's paper-rules row runs COMPAT_PARTNER, ENCOUNTER_TURN and COMPAT_DELETION.)

**Checks:** C++ `dev` and `dev+PRs` give identical popdy after 50 steps; smol-gpu from this state is
identical to CPU PHASED every step for 200 steps (`--check`), and both end the timed window with
the same molecule count (9,183), as they must.

**What it says.**
- **Like for like (one core, the paper's rules), smol is about 12x faster than the C++ with the
  open PRs** at this population, and about 3,100x faster than upstream `dev` as it stands. Almost all
  of the latter is `dev` walking its agent list (PR #55); `dev+PRs` is 265x faster than `dev`.
- The rules cost little: smol's rules are 6% slower than the paper's here (not investigated).
  PHASED on one thread is
  9% slower than the default update; with 8 threads it is 2.6x faster.
- **On this world, the GPU is slower than PHASED THREADS 8** (3,280 vs 4,606 steps/s). One 125x100
  world has too little parallel work to fill a GPU: 5,390 actions per step (1,702 free molecules,
  3,688 pairs) over 20 colours, about 270 per phase, and the step is bound by latency. The GPU's gains are for big worlds (1,220 steps/s at 400x300
  with 116k molecules, findings 42, 2.8x CPU PHASED THREADS 8) and batches of small worlds (104M
  molecule-steps/s for 64 worlds). For one small world the CPU is the better tool.

**Caveats.** One state and one population size (9k molecules; strands median 23 symbols, 10th-90th
percentile 21-64, mean 39);
the ratios will differ for other populations, and especially for long strings, where alignment
dominates. The engines start from the same state but follow different trajectories (different
generators; PHASED and the GPU also update in a different order), so this compares speed over a
short window, not dynamics; the populations stayed within 4% of the start. The C++ is
single-threaded. Deviations from the plan: the first launch failed before any timing because the
C++ reports at step S only if NSTEPS > S (the script now sets NSTEPS one past the end, for the run
and its baseline alike); the second stopped at the first smol row on a directory name and the
smol rows were run on their own (`ONLY=`), appending to the same results. No numbers were
discarded.

## 44. Code review follow-up: GPU and CPU speed-ups, all output-exact (Dec 4)

A review of PHASED and smol-gpu proposed fixes and speed-ups in three phases (GPU quick wins, GPU
structure before stage 2, CPU). Each change was checked against the CPU every step (`--check`,
correct.sh's G4) and timed (`experiments/gpu/quick_bench.sh`, `experiments/perf/cpu_bench.sh`);
the GPU changes then passed the full stage 1 gates (B0-B3, `buildout_results.txt`) and B5
(`speed_b5.tsv`); the CPU change passed B0 and `experiments/perf/cpu_equiv.sh` (default update,
PHASED, TWOSIDED, STRANDCOPY, TRANSLATE, B1 energy/lysis with and without PHASED, fresh and
resumed: every file identical). Commits b6663fe (GPU), 6672a61 (CPU).

| change | effect (measured) |
|---|---|
| GPU phase 1: binding-cache inserts without duplicates; alignment without the unused match count, one gap score, complement index table; warp alignments in registers (lb <= 256) and row-per-lane (la <= 32); empty blocks leave early, one world launches only its colour's blocks; Cell 64 bytes; scratch rows sized to use | big world 1207 -> 1447 steps/s; batch unchanged (105M) |
| GPU phase 2: merge orders anchors from a bitmask (no O(n^2) sort, needed before stage 2's energy events); per-world known-species table (known releases and products skip the stream's sequences); stats arrays only with --stats | big world -> 1496; batch -> 111M |
| B5 after both (5000 steps, with the big world's logging) | **1521 steps/s** (was 1220; spike 1322 same session, 1381 formally); batch 109M molecule-steps/s (was 104M); both cards at once, no slowdown |
| CPU: the bond's TWOSIDED/STRANDCOPY state boxed, `orig` u32 (Mol 272 -> 184 bytes) | aida: big world default update 102 -> 123 steps/s, PHASED THREADS 1 113 -> 139, THREADS 8 433 -> 576; small worlds +3-6% |
| CPU: Strand len/cap u32 (Mol 184 -> 176) | no detectable change (kept: harmless) |

**Tried and dropped (measured, no gain):** a two-row CPU aligner carrying each path's start
instead of a traceback matrix. It equals the traceback version on 20,000 random pairs, but was
1-4% slower on a long-string world and no faster elsewhere (packing the start into a u32 made no
detectable difference). Reverted.

**Not done, with reasons.**
- *The binding cache's memory ordering* (volatile + fences): the fence-based pattern is sound in
  the PTX memory model; replaced by explicit acquire/release anyway, for clarity.
- *CUDA's `pow` vs glibc's (up to 2 ULP)*: it can change a `?` test only if the f32 result sits at
  a rounding boundary (about 1e-8 per call) and the draw equals that f32 value (about 6e-8),
  about 1e-16 per call. Left as is; documented.
- *A persistent CPU thread team instead of a fork-join per phase*: the per-phase overhead is real
  for small worlds (THREADS 8: parallel section 191 us/step against 540/8 = 68 ideal) but small
  worlds run 10 at a time with THREADS 1, and big worlds now go to the GPU. The commit is at most
  10% of a step (big world, THREADS 8), so one commit per step would not help. Deferred.
- *Splitting the molecules' cold fields out*: after the first shrink, a further 8 bytes made no
  detectable difference; not pursued.

**Where the batch's time goes now:** its longest alignments (up to 2000 x 2000 cells) on one
block take about 2,500 barrier rounds, about one phase's length: the row-band `block_align` the
review proposed (fewer inter-warp barriers) is the next GPU target for long-string worlds.

## 45. GPU alignment: what the row-band proposal led to (Dec 4)

Section 44 ended on the review's row-band `block_align` (fewer inter-warp barriers) as the next
target for the batch. Measured first: in the 64-world batch (nsys, 300 steps) `align_kernel`, the
queued large alignments, took **68% of GPU time** (149 us per phase on average; act 23%, replay
9%, merge 0.3%), and the batch computes only ~280k DP cells per phase: each phase waits for its
longest alignment. A microbenchmark (`smol-gpu bench-align LA LB`: one block, one alignment
version at a time on random strings, each result checked against the CPU's Aligner on 300
random pairs per size) then showed **the barrier is not the cost**: a 2000 x 2000
`block_align<512>` took 1,118 us, 447 ns per wavefront step, of which the barriers alone are
16.5 ns. So row-banding would save at most ~4%; it was not built.

The cost was instructions: about 40 per DP cell, most of them branches. The path-start
selection (`tv == 0 ? .. : tv == 1 ? ..`) compiled to divergent branches in every cell, and the
per-cell column guard (`x < nj`) to another. Both now branch-free, with the same results:

| change | 2000 x 2000 block | 300 x 300 block | 60 x 60 warp |
|---|---|---|---|
| before | 1,118 us | 142 us | 19.0 us |
| path start by selects ("the last strictly greater candidate wins", as the traceback) | 767 | 101 | 11.7 |
| no column guard (padding columns computed, excluded from the best cell; their boundary goes to a lane without columns) | 569 | 54 | 9.5 |
| row symbols staged in shared memory (groups of 128 and 512) | **512** | **46** | - |

Staging the rows alone, before the other two, saved only 2-4% (the load was not the critical
path then). Warp-sized alignments are now routed by width, by the microbenchmark: in registers
up to 256 columns (a 3 x 65 `$` search: 3.5 us, against 6.9 us by rows), by rows past that for
short labels, and the scratch-row version only for the rest (strings over 256 symbols with
labels over 32; rare). `row_align` also loads its next column's symbol a step ahead (small gain).

**Gates (final build): all pass** (B0-B3, `buildout_results.txt`; plus a 100-step big-world
`--check`). **B5** (`speed_b5.tsv`, 5000 steps, two repeats):

| test | findings 44 | now |
|---|---|---|
| big world 9.8M, its logging | 1,521 steps/s | **2,404** (1.8x the spike's 1,322 same session; 4.2x CPU PHASED THREADS 8 after the Mol shrink, 576) |
| both cards at once | 1,517 / 1,520 | 2,394 / 2,412 (no slowdown) |
| 64 small worlds, their logging | 109M molecule-steps/s | **171M** (1.57x) |

Lesson for later GPU work: look at what the compiler made of the inner loop (SASS) and time the
pieces before restructuring; both the barrier hypothesis (the review's) and the memory-latency one
(mine) were wrong here.

## 46. smol-gpu stage 2: the B1 chemistry on the GPU, byte-identical (Dec 4)

Stage 2 of `docs/gpu_buildout.md`: `CELL_ENERGY`, `LYSIS 1/2`, `E_STEP`, the `E_*` parameters
and `OFFSPRINGLOG` now run in `smol-gpu`, with energy.tsv, energy_sp.tsv, lives.tsv and the
placed column of copies.tsv byte-identical to `smol --set PHASED=1`.

**The one hard part: f64 sums in the CPU's order.** The per-cell energies are parallel-exact
(influx, the diffusion stencil and the cap are per cell; `--fmad=false`). But energy.tsv prints
running f64 sums the CPU adds sequentially: each step's influx and cap excess over all cells in
cell order, then every action's `EDelta` in commit order, and per species. Chosen with the user:
keep the CPU unchanged and reproduce that order exactly. The deviation from the spec's section 4:
the sums are done on the **host**, not on one GPU thread per world, because a single GPU thread
adds a dependent chain of f64s very slowly (1/64-rate FP64; big_b1 has ~120k influx terms per
step), while the host does it in the deferred-output thread, overlapped with the next batch.
The kernels log what the host needs, in order. `field_kernel` writes, per block of 256 cells,
the count of cells that took exactly `E_INFLUX`, the other nonzero influx values with their
position among those, and the cap excesses. The merge writes each action's nonzero f64 flows to
a record stream in commit order (`ED`: its own buffer, so `Ev` stays at 3 events). Zeros are left
out: adding ±0 to a sum that is never -0 changes nothing. Integer flows (stalls, copies paid,
lysis counts) are device counters, and deaths for OFFSPRINGLOG are logged unordered (integer
totals).

**Classic speed kept.** With the energy code inside the act kernel, the classic chemistry lost
7% (big world 2,237 steps/s against 2,404). The act and replay kernels are now templated on the
stage 2 code (`act_kernel` / `act_kernel_e`), and the classic path is back to stage 1's speed.

**Gates (final build): all pass** (`buildout_results.txt`). B0-B3 unchanged. **B4**: (a) a fresh
B1 small world, seed 21021, to 100k with SPECIESFORGET, OFFSPRINGLOG, GZIPLOGS: 9 files and stdout
identical; (b) big_b1 from 10.0M for 20k steps with its own logging: 12 files and stdout
identical; (c) `--check`, which now also compares the energy window's flows bit for bit, the
lives totals and the ledger's closure every step: the phased gate's B1 world from 50k (3000
steps; LYSIS 2, stalls), a dense 64x51 world with LYSIS 1, E_STEP 0.05 and little influx (4000
steps; stalls, tanks, LYSIS 1 dissolution) and big_b1 (300 steps; LYSIS 2 releases), all
identical every step. CPU smol: output identical to the stage 1 branch head (and so to main) on
`experiments/perf/cpu_equiv.sh`, B1 configs included (the energy.tsv / lives.tsv writers were
split so that smol-gpu can call them).

**B5** (`speed_b5.tsv`, 5000 steps, two repeats):

| test | stage 1 (§45) | stage 2 |
|---|---|---|
| big classic world, its logging | 2,404 steps/s | 2,394 |
| both cards at once | 2,394 / 2,412 | 2,377 / 2,398 |
| 64 small classic worlds | 317 steps/s (171M mol-steps/s) | 317 |
| **big_b1 at 10.0M, its logging** | - | **1,664** (CPU PHASED THREADS 8: 281, §40; 5.9x) |

Same session: the spike made 1,325 steps/s (§45: 1,324), so the sessions are comparable.

## 47. smol-gpu: stage 2 review follow-up, measured before changing (Dec 5)

A reviewer proposed six small changes. Profiled first (nsys on aida): big_b1 spends per step
~311 us in act, 93 us in the merge (22%), 25 us in field_kernel and 1.9 us copying ce2 to ce
(it runs without the alignment queue); the 64-world batch spends 44% in align_kernel, 38% act,
17% replay, under 1% merge. Only ~11 blocks per align launch are busy, so the longest alignment
sets its time. Kept (all byte-identical):

- **merge_kernel**: a warp-shuffle block scan (2 barriers per 1024 anchors instead of 22) and
  the free-list operations in shared memory when they fit: 93 -> 85 us. Its remaining time is
  one SM gathering the anchors' scattered `Ev`/`ED`; fusing steps 2 and 3 to load them once was
  slower (90 us: the scan's barriers stop warps overlapping chunks), so it was dropped.
- **influx_kernel**: field_kernel was FP64-bound (each cell recomputed its four neighbours'
  influx; without that it took 13.2 us instead of 24.6). Each cell's e + a is now computed once
  into ce2 (same arithmetic, same bits) and field_kernel writes ce in place: 26.5 -> 16.9 us
  with the copy gone.
- **queue 0 only for lb <= 256**: a short label against a longer strand went to row_align, ~2.7
  times as slow as block_align (bench-align 30 x 600: 58 against 22.6 us); it now goes by width
  to block_align. align_kernel 50.2 -> 47.8 us per launch.

Measured and not kept: block_align with 2 columns per thread (a wavefront step costs ~115-135 ns
with 2 or 4 columns, so it was no faster, sometimes slower; the same per-step cost is why
shuffle-based warp_align is no faster per step); queue 1 through warp_route (0-9% faster up to
64 columns, 3% slower near 128; not the longest alignments); the known-species upload's
allocation and sync (~10 us per drain). Open: big_b1's kernels take ~410 us per step but a step
~580 us, and the gap does not shrink with a longer drain, so it is per step (host-side launches
or output writing), the next lever.

**Gates: all pass** (B0-B4 as §46). **B5** (`speed_b5.tsv`): big_b1 1,719 steps/s (§46: 1,664,
+3.3%), 64 small worlds 323.5 (316.6, +2.2%), big classic 2,410 (2,395); the spike 1,326, so
the sessions are comparable.

## 48. smol-gpu: early drains instead of "log full" (Dec 6)

The B1 ensemble (`experiments/part_b/B1_ENSEMBLE_PLAN.md`) stopped in both 64-world batches at
~25-30k steps with "device error flags 0x40": the field log (each cell's influx and cap excess,
per step) was full. It was sized for 1/16 word per cell per step between drains (default
`--drain` 100 here), but a step can write up to 3 words per cell when cells sit just under
E_MAX. The gates ran one B1 world at a time and never filled it. The ensemble ran fine
relaunched with `--drain 10`.

Now every per-drain log drains itself before it can overflow: after each step, merge_kernel
checks each world's logs against the most one step can write (3 lookups and 9 energy-record
words per anchor; 3 field words, a kin pair and 2 deaths per cell; the sequence arena, without a
useful bound, at 3/4 full) and, if one might not take another step, marks the batch to stop
there. The later steps' kernels do nothing, the host drains the steps that ran and goes on with
the rng as after the last of them (the snapshots extinctions use). Each log is sized for at
least two such steps, so a batch always advances. Results do not change; stderr reports the
count (`early drains N`), and `--test-early-drain N` forces one every N steps.

**Tests:** (A) the ensemble's first 64 seeds fresh to 40k at the default drain: 404 early
drains, every output file identical to the stage 2 build at `--drain 10`, and 21% faster (643
against 529 steps/s); (B) the same 64 worlds, 6000 steps, an early drain every 7 steps against
none, and (C) big_b1, 2000 steps, an early drain every 7 steps against the stage 2 build: both
identical. **Gates B0-B4 all pass.** B5: big_b1 1,711 steps/s, 64 small worlds 322, big classic
2,414 (as §47).

## 49. B2a compartments (`VESICLES`) in smol-gpu: stage 0 gates V0-V3s (Dec 6)

`docs/b2_vesicles.md`, branch `b2`, built in smol-gpu only (`kernels/vesicles.cu`,
`src/ves.rs`; keys in `docs/switches.md`). A vesicle world's molecules sit on a virtual
(VGRIDX x V_CAP) x VGRIDY grid of cells (vesicle v's sub-slots k are cells v * V_CAP + k), so
smol-gpu's chemistry, merge, species handling and checkpoints are reused unchanged and a
checkpoint is an ordinary smol checkpoint of that grid. One GPU thread runs a vesicle's actions
in order (the warp computes large alignments together); deaths and colour-phased divisions are a
block per world; the shuffle permutes molecules through a scratch copy. `smol` refuses
`VESICLES 1`.

**Gates** (scripts and results in `experiments/b2/`, run on aida from `~/smol-b2`):
- **V0, default unchanged: PASS.** smol-gpu with VESICLES off byte-identical to main's build for
  base.conf and the B1 small world to 100k, one world and batches (8 and 4 worlds); the branch's
  smol identical to main's (PHASED 0, PHASED 1, B1).
- **V1, batch invariance and devices: PASS.** 30 worlds x 100k (every log on, OFFSPRINGLOG and
  SPECIESFORGET included): the batch on card 0 and card 1 identical world by world, and worlds
  0, 11, 29 run alone on either card identical to the batch's; with V_SHUFFLE 0 and 1300.
- **V2, resume and crash recovery: PASS.** 50k + resume to 100k identical to the straight run;
  a run killed (kill -9) after 120k, trimmed to its 100k checkpoint (`tools/trim_logs.py`, which
  now knows vesicles.tsv and vesmembers.tsv.gz) and resumed to 150k identical to the straight
  run. The shuffled arm (V_SHUFFLE 1300) the same on a shorter schedule (9k + 9k; killed after
  20k, trimmed to 18k, resumed to 27k), because shuffled worlds die out (below).
- **V3, invariants: PASS** (5 seeds x 20k, 8 x 8 vesicles, V_SHUFFLE 0 and 500).
  `check_invariants.py` replays the vesicle rules from the logged membership after the reactions
  and checks the logged end of every step, plus every spec invariant. Added to the spec's list:
  a free molecule's species label matches its sequence, hashed on the host from the strand's
  bytes (see the bug below).
- **V3s, statistics: PASS** on both arms: daughter B's share fits Binomial(40, 1/2) (p 0.41, 0.73
  over 4,814 and 1,612 divisions); placement uniform over empty neighbours (p 0.45, 0.36);
  vesicle deaths 0.000203 and 0.000209 per occupied vesicle-step, inside the 99% interval for
  0.0002; partner choice uniform over the eligible (p 0.83, 0.40, 3.4M and 21M choices).

**A bug V1 caught.** The first build failed V1: popdy/copies/lives differed between cards in 18
of 30 worlds, while checkpoints and vesmembers agreed. A division releases bound molecules; their
species lookups were deferred to the end of the step and written back by cell. A later colour
phase overwriting that vesicle, or the shuffle moving the molecule, left the write on another
molecule, and two writes to one cell raced. Dynamics were unaffected (binding is keyed by
sequence), labels were not. Fixed by logging each phase's lookups within the phase (a block scan
per colour phase, and in the shuffle before the permutation). V3 then had no species check;
the added one fails a build with the bug re-introduced (labels wrong from step 464) and passes
the fixed one.

**Where the build interprets or departs from the spec:**
- A vesicle exists while it holds a molecule: one emptied by molecule decay is gone, so the
  vesicle grid is the set of non-empty vesicles and needs no checkpoint block of its own.
- Inside a vesicle a bound pair acts when either molecule comes up in the random order (smol's
  default sweep), not only from its active's place (PHASED).
- Products go to the vesicle's lowest empty sub-slot (no draw; sub-slots carry no meaning).
- The colour order is a Fisher-Yates shuffle with the world RNG (as PHASED: colours - 1 draws,
  24 for a 20 x 20 grid), not literally one draw. The shuffle takes one extra world-RNG draw on
  its steps (as the spec says).
- A vesicle made by a division this step (a daughter B in an empty slot) does not divide again
  in the step, like an overwritten one.
- Seed molecules skip step 1 (as smol's World::new marks them).

**Observations for V4-V5 (not yet measured properly):**
- Every unshuffled 20 x 20 world in V1 (30 seeds) was alive at 100k.
- **Every shuffled world died**: 30 of 30 at V_SHUFFLE 1300 (V1's shuffled arm, by 28.6k), 500
  (the first V1 run, whose label bug does not touch dynamics; by 30k), 2000 (by 30k) and 5000
  (by 47k) (the last two an unscripted probe: V1's 30 seeds to 100k on the dev build). A shuffled world grows after each shuffle, then declines, then
  collapses. Corrupted molecule moves are excluded by V3's checks, not just argued against
  (sequences hashed from their bytes). The likely cause, untested, is that a shuffle re-seeds
  parasites into every vesicle.
- A shuffle breaks every bond, so an interval shorter than a copy cycle stops replication
  outright (V_SHUFFLE 50: no division in 3000 steps). V5's rule (a quarter of the median
  division interval) has to clear that too.
- Speed (V6 proper comes later): a batch of 30 20 x 20 worlds 830-850 steps/s at ~9,400
  molecules each; one world alone ~700 steps/s (400 threads; latency-bound).

## 50. Language search L2: no language beats classic; label-0/2 languages make two-family networks (Dec 10-14)

`docs/language_search.md`; branch `lang`. The detailed record, with every decision and table, is
`experiments/lang/LANG_PLAN.md` on that branch. Eight languages were run: classic (1010) and seven
variants picked from a 36-language screen of mutational robustness and executed variety. Each had
60 worlds on smol-gpu, compared at matched generations (classic's 2M steps; about 4.5M for the
fine-copy languages).

- **Survival at the matched horizon** (of 60): 1010 28, 2010 26, 1111 22, 2001 13, 1021 10, 1120 6,
  2000 6, 2100 4. Most variants survive worse than classic (log-rank, all 8: p 2e-8).
- **No language beats classic** within the replicator regime on (a) late new families against a
  neutral null, or on (b) new executed code, after Holm across the 7 comparisons. This holds at
  matched generations and at matched steps. On (b) every language is below classic. L3 (10M runs)
  was deferred by David. The fallback the spec prescribes was not run, so the conclusion rests on
  the matched-generation horizon, not 10M.
- **Null fix.** Classic's (a) null was about 3x every other language's. The cause was a
  drift rate calibrated from all new species, which inflated it twice over: short molecules, and
  new species that are not mutants.
  - The null now mutates a copy with probability 2 x MUTATE x L (`neutral_null.py --rpoint`).
  - Checked against observed 1-2-edit products, it matches within about 20% in typical worlds.
  - (a) was rescored with it everywhere (`l2r3`).
- **Finding: reactants changed in place become new species.** When a reaction ends, a reactant that
  the chemistry altered (overwritten, truncated, or left with a copy attached) is re-registered as
  a new species, with the pair as parents and no product (`World::release`).
  - These are 42-65% of all new species (medians per language), and only 9-21% of them are ever
    copied.
  - The old null's rate counted them as replacements.
  - Any count of "new species" from `species.tsv` includes them.
- **Regime rule (14 Dec 2026, now shared with T2):** a surviving world is a replicator world if at
  least 50% of its late abundant molecules belong to viable species. It was "the most abundant
  species is viable". This moves 15 of 222 worlds and leaves the main comparison unchanged.
- **Two-family copying networks.** In the label-0/2 languages (1021, 1120, 2000, 2100, 2001), many
  surviving worlds have no viable dominant. Instead, abundant species are copied exactly by members
  of another family (55 of 222 survivors; 0 in classic).
  - At the family level (exact copies, late window), 53 of 55 have a cycle of exactly two families
    copying each other (one has three, one none). The cycle holds about 10 species and 64% of the
    abundant molecules.
  - Earlier species-level counts ("cycles of 28-47 species, 54-76 reciprocal pairs") were these two
    families' members.
  - Reacted in vitro (2100 w229), every cross-family pair copies its partner exactly and no member
    copies itself: a two-member hypercycle.
  - These worlds score high on (a): new families 31 above the point null, against classic's
    replicator worlds' +22. They are described, not ranked.
  - The network replaces a self-copying population. Self-copying stays around 0.5 until cross copying
    takes over within one 50k bin, at a median 1.1M steps.
- **T2's R0 networks are the same shape by a different route.** In Two to Tango (pointer R fixed on
  the partner's strand; `experiments/tango/TANGO_PLAN.md`), 42 surviving I2R0 worlds also form
  two-family cycles, more often with a third family (14/42 vs 1/55). But self-copying has usually
  died out before they form, and their novelty is near the null (+2.5 vs +31).

## Caveats on the measurements (review, 20 Oct; about sections 1-16)

- **Copy attempts are not offspring.** Until `OFFSPRINGLOG`, `copies.tsv` counted a product
  (and `species.tsv` registered its species) before checking for room to place it. In a full
  copy-strand world only ~4% of attempts are placed; in a filling classic world ~39%. All copy
  counts and partnership shares in sections 7 and 10 are attempts. The drift null's rate of new
  species is calibrated from `species.tsv`, which includes never-placed products, so it is too
  high.
- **The novelty metric is narrow.** It compares each window with the previous one only, so a
  family that returns counts as new; a small sequence change with a large functional effect stays
  inside a family; the null fixes population size, has no space and uses its own mutation
  process, so real-vs-null differences are not purely selection.
- **The big runs are one run per condition.** Blocks are spatial sub-samples, not replicates.
- **"Expensive ratchet" is not yet decomposed.** Useful innovations might be hard to reach,
  reachable but unable to invade, or able to invade but unable to persist. These call for
  different experiments (replay, introduction at low abundance, persistence after invasion).
- **Run length.** Hickinbotham, Stepney & Hogeweg (2021) report replicator length and reaction
  time rising, and parasitic reactions falling to near zero by 1.5M, in the second half of 2M-step
  runs (12 of 20 runs went extinct). Most of our runs stop at 1M.

## The pattern across everything

*Written 20 October, about sections 1-16:*


Short and fast wins on length whenever nothing stops it: changes to binding, interruption,
reaction symmetry, copying mechanics, translation, damage and space all left that pressure in
place, and only the designed cross pair held its length. But length is not the whole story:
interactions keep changing after lengths settle (parasitism down, mutual copying up), and the
one new organisation that evolved by itself, obligate partnerships, forms self-maintaining
ecologies. Whether it builds on itself is the current question.

*Added 29 November, about sections 17-37:* the parasitism thread has a clear verdict. In
baseline Stringmol parasites are real and limiting, but they produce turnover, not an escalating
arms race, and no variant tried (richer recognition, gene and machine, a designed recognition
step) changed that. Where the turnover could be dissected, it is compatibility drifting with
machine-gene pairs that are better overall, which parasites, born as copies of current hosts,
inherit by descent. The verdict with its evidence is in `docs/README.md`; the summary for outside
readers is `docs/parasitism.md`.
