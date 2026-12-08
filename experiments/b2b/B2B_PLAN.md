# B2b plan: settings fixed before Stage 1 (docs/b2b_durability.md sections 3-6)

Stage 0 (`results.txt`): gates G0-G5 pass; G4 fixes **V_DECAY = 0.0005** (all six arms 10/10 alive
at 500k; no fallback to 0.0004). Stage 1 is not run until this file states the knockout window
and replicate count (section 6).

## Pilots (spec section 6; design written 8 Dec 2026, before any pilot result)

**Targets.** The spec runs the ladders "in tracked vesicles of each candidate checkpoint", but no
candidates exist before Stage 1, and the window and replicate count must be fixed before any
candidate is run. So the pilots use G4's worlds: every world of the six arms (tables 1-3,
coupled and decoupled, 10 worlds each) at its 400k and 500k checkpoints, 120 targets; each
target's tracked set is 25 occupied vesicles chosen at random (Python's random, seeded from world
and step), about the size of a B2a candidate's (median 20-30 vesicles). Copiers: species with an
exact copy in the 100k window ending at the checkpoint (as the census).

**Arms** (fillers `AA`; `keep` = the replaced molecule's weight, neutral = 1.0; in each tracked
vesicle round(d n_v), halves up, of its target molecules, at random), against the sham (the
checkpoint unchanged), 5 reseeds each, 5,000 steps, `V_DIVLOG 1`, `V_MEMBERS_EVERY 500`:
- **Copier ladder:** d = 5%, 10%, 20% of copier molecules, keep fillers (removes their chemistry,
  keeps the vesicle's weight).
- **Toughness ladder:** d = 10%, 25%, 50% of non-copier molecules, keep and neutral fillers; the
  **toughness channel** is neutral vs keep, paired by seed (the effect of those molecules'
  toughness alone).
- **Filler nulls:** 50% of the non-copier molecules of every occupied vesicle, keep and neutral,
  against the sham, read over the tracked vesicles and over all occupied vesicles; coupled and
  decoupled (the decoupled arms are also the negative control of the toughness channel: a
  vesicle's own weight does not set its own death there).

**Readout** per run and window W in {1,000, 2,500, 5,000}: **L**, the tracked-lineage vesicles alive
at the window's end (B2a's lineage replay of the division log, counted where the member log shows
the slot occupied; primary, spec section 6), and **D**, their divisions (secondary); per seed
x = log((arm + 0.5) / (reference + 0.5)).

**Rules for the choice** (spec section 6): the window is the one with the best |mean x| / SD
(SD within target) on the ladders alone, on L, in the coupled arms: the toughness channel at
d = 25% first, the copier ladder at 10% as a check. The replicate count gives 80% power at the
25% toughness dose, two-sided one-sample t, at alpha = 0.05/20 (BH with one true effect among 20
candidates), as B2a; if Stage 1 gives about 40 or more candidates, alpha = 0.05/40.

## Pilot results (8 Dec 2026, `pilot_results.txt`; 120 targets x 12 arms x 5 seeds, all runs completed)

Per seed x = log((arm + 0.5) / (reference + 0.5)); mean x, SD within target; L = tracked lineages
alive (primary), D = their divisions.

**Toughness channel (neutral vs keep fillers on random non-copier molecules), coupled, L:**
| d | 1,000 | 2,500 | 5,000 |
|---|---|---|---|
| 10% | -0.001 (SD 0.11) | -0.004 (0.28) | -0.009 (0.85) |
| 25% | +0.003 (0.19) | -0.039 (0.48) | **-0.091 (1.00)** |
| 50% | +0.014 (0.17) | -0.035 (0.43) | -0.061 (0.99) |
Decoupled (negative control): -0.005, +0.005, -0.085 at 25% (all within noise). Over 5,000 steps
the coupled 25% effect is ratio 0.91 (SE of the mean 0.058): direction as expected, far below the
noise of a single target.

**Copier ladder (keep fillers vs sham), coupled:** L at 1,000: ratio 0.92 / 0.88 / 0.79 (5/10/20%),
|m|/SD 0.26 / 0.40 / 0.59; D at 1,000: 0.93 / 0.87 / 0.76, |m|/SD 0.46 / 0.86 / 1.31 (as B2a).
L gets noisier with the window much faster than its effect grows (10% copiers: |m|/SD 0.40 at
1,000, 0.27 at 2,500, 0.25 at 5,000).

**Filler nulls:** keep and neutral on half the non-copiers, read over all vesicles: ratio
0.997-1.006 everywhere (L and D, coupled and decoupled); over the tracked vesicles, L ratio
0.96-1.02 with SE about 0.02 (coupled keep at 1,000: -0.041, about 2 SE).

**What the pre-stated rule gives:** the toughness channel at 25%, coupled, on L is best at
**5,000 steps (|m|/SD 0.092)**, and 80% power there needs **1,785 replicates per candidate at alpha
0.05/20 (1,978 at 0.05/40)**: about 3,600-4,000 runs of 5,000 steps per candidate for the toughness
channel alone. Not fixed: stopped for David's decision (the rule's outcome is impractical and the
effect it powers for is small; see the report).

## Changes after the pilots, before Stage 1 (decided 8 Dec 2026)

David's decision after the pilot report; no Stage 1 run had started. These rules replace the
toughness channel and the knockout's window/replicate rule above (spec section 6) for Stage 1.

**Why.** The toughness channel only changes weights, and weights only change the death
probability V_DECAY x w_v / w_seed, so its effect can be computed exactly from a checkpoint
instead of simulated: no knockout runs, no noise. (The pilot rule asked for 1,785 replicates per
candidate because a lineage count is a very noisy readout of a small change in a rare death rate.)

### Protective value (replaces the toughness channel)

For a candidate species s at a checkpoint: for each vesicle v holding s, w_v(actual) is v's weight
(mean molecule weight; each molecule's weight the mean table weight of its strand in the
checkpoint), and w_v(s at 1) the same with every molecule of s given weight 1.0 (the table
mean). **Protective value** PV = mean over those vesicles of 1 - w_v(actual) / w_v(s at 1): the
share of its vesicles' death rate that s's toughness removes (positive when s is tougher than the
table mean). Computed at every checkpoint of the candidate's qualifying run; the candidate's PV is
the median over those checkpoints (each reported). **A structural helper needs PV >= 10%.**

### Primary (selection) test

Worlds with at least one persistent non-copier candidate (the census candidate of spec section 4:
(1), (2) widened to products, (3), (4') per-arm null, >= 3 consecutive windows) with **PV >= 10%**,
COUPLED against DECOUPLED, pooled over the three tables (30 + 30 + 30 worlds per mode), **one-sided
Fisher exact (more when coupled), p < 0.05**; per-table counts reported; at 2M, and at 10M for the
continued worlds. Copier-derived candidates (B2a's tag) are not excluded here, since spec section 4
widened (2) so that a copier's by-product can count as a structural molecule; the counts without
them are reported alongside.

### Chemistry channel (as B2a's protocol v4)

K_keep (every molecule of the candidate replaced by AA fillers carrying their own weights: its
chemistry removed, its toughness kept) against the sham, paired by seed; readout **divisions in the
tracked lineages over the first 1,000 steps** (the copier-ladder window: in the pilot the copier
ladder is best detected on divisions at 1,000 steps, |m|/SD 0.86 at 10%); **80 replicates = 40
reseeds x 2 checkpoints** (B2a's count); two-sided one-sample t of x against mu0, BH at q = 0.05
over all candidates. mu0 = 0: the pilot's keep-filler null over the tracked vesicles, divisions at
1,000 steps, coupled, -0.019 (SE 0.010), whose 95% CI contains 0 (B2a's rule). Copier ladder (5,
10, 20% of copiers, keep fillers) as the positive control, as B2a.

### Copier weight (secondary, as spec section 5)

Mean weight of copier molecules at 2M, COUPLED vs DECOUPLED, per table (Mann-Whitney, one-sided:
lower when coupled), and its time course; toughening copiers without helpers = answer (b).

### Census and added measures (8 Dec 2026, before the 2M census was run)

`census.py` (B2a's census extended; `tests.py` for the tests). Weights are read from the
checkpoints: the model weighs a molecule's whole stored strand, and an active molecule's strand
carries the product it is writing (Stringmol writes the copy onto the active's end), so species
sequences alone give vesicle weights 0.5-1.5% low; from the checkpoint strands the census agrees
with vesicles.tsv's logged w_mean to within 0.003 (the log is taken before the step's deaths and
divisions). Copier lengths are those of the species' sequences. Added at David's request:
**vesicle division rate** (vesicles.tsv divisions over occupied vesicle-steps, the 100k window
ending at t) and **copier length** (copier molecules' mean sequence length at t), COUPLED vs
DECOUPLED per table at 2M, Mann-Whitney **two-sided** (no direction stated in advance);
time courses reported.

### Knockouts and added 10M analyses (decided 8 Dec 2026, after the 2M census, before any 10M data)

**Chemistry-channel knockouts are not run on the 2M candidates** (David): every 2M candidate is
copier-derived, so none can count as an F8 helper. **At 10M, knockouts (the chemistry channel
above) are run only for candidates that are not copier-derived and have PV >= 10%.** If there are
none, no knockouts are run.

Also reported at the 10M census:
- **Table 3's division-rate gap over time:** coupled vs decoupled division rate (census.py's
  div_rate) in every 100k window from 100k to 10M, per table (table 3 the one asked about):
  arm means, the ratio, and the per-window two-sided Mann-Whitney p (descriptive, not corrected).
- **Where in the copier toughening happened.** Copier molecules as in the census (species that
  made an exact copy in the window ending at t), each molecule's species sequence (not the
  partial product on its strand), weighted by molecule count. Symbols split into **code** (the
  operators `$ % ^ ? } > =`) and **letters** (A-Z). Per table, at 2M and 10M, coupled vs
  decoupled: (i) mean weight of code positions and of letter positions; (ii) mean weight of the
  **head** (the letters before the first `$`, the copier's binding/label region) and the
  **body** (from the first `$` on); (iii) a per-position profile, positions counted from the
  first `$` (negative for the head), mean weight and number of molecules at each position;
  (iv) per symbol, its share of copier positions, coupled vs decoupled, so that toughening is
  split into a shift of symbol use and the table weights. The per-world means of (i) and (ii)
  are compared with two-sided Mann-Whitney per table (descriptive).

### Check: observed deaths against computed rates (option 4, `deathcheck.py`, `deathcheck_results.txt`)

From the pilot runs: each tracked vesicle's death probability computed from its checkpoint weights
(decoupled: the mean weight of the other occupied vesicles), against the deaths observed while it
was exposed. Shams (independent runs; the arms of a target reuse its seeds' death rolls): 250
steps, coupled 626 observed / 625.9 computed, decoupled 723 / 700.7; by decile of computed p,
chi-square p 0.98 (coupled) and 0.58 (decoupled); 1,000 steps, 1,288 / 1,248.7 and 1,437 / 1,405.8,
deciles p 0.72 and 0.70 (the start weight drifts a little over 1,000 steps). The toughness
contrast matches its computed value: neutral vs keep fillers on 50% of non-copiers, deaths ratio
1.017 observed against 1.014 computed (1.009 / 1.005 at 25%): swapping half a vesicle's
non-copiers changes its death rate by about 1.5%, which is why the lineage-count ladder could not
see it. So PV, computed from weights, is a faithful measure of the toughness channel.

### Stage 1 runs

`s1.sh`: arms {COUPLED, DECOUPLED} x tables {1, 2, 3}, 30 worlds each (Part B seeds k = 0..29),
no mixing, V_DECAY 0.0005, V_DECAY_CHEM 10, to 2M; checkpoints and vesmembers every 100k (all
kept), V_DIVLOG 1, GZIPLOGS, SPECIESFORGET, COPYEVERY 1000. Build `~/smol-b2b` (the gated build,
smol-gpu md5 3e353741...; not rebuilt while runs use it). Disk: about 33 MB per world at 500k in
G4, so about 135 MB per world at 2M, about 24 GB for 180 worlds (224 GB free). Then: the first 10
alive per arm continued to 10M (spec section 4).

### 10M continuation (changed 8 Dec 2026, after the 2M survival count, before any 10M data)

David's decision: **all 30 worlds per arm** (all 180 alive at 2M) are continued from their 2M
checkpoints to 10M, not the first 10 alive per arm; the 10M primary test is therefore on 30 + 30
+ 30 worlds per mode, as at 2M. `s1cont.sh`: one batch of 30 per arm, three per card (as at 2M),
the same gated build, logs appended; the launcher raises the open-file limit. No code change.
Disk: about 85 GB at 10M in all (17 GB at 2M); 207 GB free at launch.
