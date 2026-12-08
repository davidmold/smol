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
