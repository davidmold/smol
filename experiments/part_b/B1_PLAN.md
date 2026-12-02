# B1 plan: energy + lysis (fixed 1 Dec, before any Stage 1 run)

Pre-registration for Stage 1 of Part B candidate B1 ([docs/part_b.md](../../docs/part_b.md),
[docs/b1_sketch.md](../../docs/b1_sketch.md)). Fixed before any Stage 1 run. Changes after
launch are added as dated addenda, never edited in.

## Stage 0 results (all on aida, 1 Dec)

- **G0, partner cuts in evolved Part A states** (`g0_summary.txt`): in 8 of 11 states (every
  processive world, the non-processive big replicate, and 3 of 6 ordinary small-world states),
  90-100% of products are released by cutting the *partner*, not the copier's own string. Only
  the seed and some early states cut their own string. So the sketch's lysis rule (dissolve every
  partner cut, now `LYSIS 1`) would dissolve the main evolved replication route. **Changed:**
  `LYSIS 2` dissolves a partner cut only if nothing has been written onto the partner beyond what
  remains of the string it had when the bond formed (tracked per side, shrinking with every cut);
  otherwise the piece is released as an ordinary product. Check: the compact processive
  replicator `?=?R>O>B^$O%>C^>` makes 85 copies per reaction in baseline, 0 under `LYSIS 1`, and
  85 under `LYSIS 2` (after first dissolving 8 symbols of its partner's tail).
- **G1** (energy off is byte-identical to the Part A binary, one- and two-sided): pass.
- **G2** (energy ledger over 100k steps): pass, worst error 4e-6 (unit tests also check it every
  step, one- and two-sided, `LYSIS 1` and `2`; a closed box never gains energy).
- **G3** (resume is byte-identical, one- and two-sided): pass.
- **G4, calibration** (10 seeds x 200k, `LYSIS 2`; `g1to4_summary.txt`):

  | E_INFLUX | survived | occupancy | prey worth (0.85 x median length) | energy in an occupied cell |
  |---|---|---|---|---|
  | 0.002 | 3/10 | 0.16 | 28 | 4.7 |
  | 0.005 | 5/10 | 0.26 | 28 | 13 |
  | 0.015 | 8/10 | 0.45 | 46 | 27 |

  Only **0.015** meets the gate (survival >= 8/10, occupancy 35-70%, stalls > 0). A prey molecule
  is worth ~1.7 times the energy in its predator's cell, and ~12 times what the cell receives over
  a typical reaction, so predation can pay. Extinctions came with almost no lysis, so they are the
  ordinary early crashes, made commoner by scarce energy.
- **G5, lysis-funded copying in a world** (20 molecules injected into 3 calibrated worlds at
  200k, mutation off, 50k steps; `g5_summary.txt`):
  - The hand-built predator (the seed with `^%` before its code) lysed 1-2k symbols and died out
    in all three worlds.
  - The compact processive replicator lysed 0.7-0.8M symbols, funded 2% of its copying from lysis
    (the rest from cells), and **took over: ~6,700 of ~12,400 molecules in each world, with total
    occupancy rising from 43-60% to 99%**.
  - So the mechanics work (G5 passes), but a short replicator is cheap enough to escape the
    energy limit: at 16 symbols a copy costs a quarter of the seed's. The "energy-limited" regime
    is energy-limited for seed-length molecules only. This is the sketch's failure mode 3 (energy
    saving by shortening) shown to be reachable, and is a prediction below.

- **Continuation check (G4 worlds at 0.015 continued 200k -> 1M, 5 worlds; `g4cont_summary.txt`).**
  Raised in review: once ordinary replicators shorten, does the energy limit still hold, or do
  the energy arms turn space-limited (baseline Stringmol) for the rest of the run? It holds.
  In four worlds the median molecule length fell from 49-61 at 200k to 14-32 by 1M, yet mean
  cell energy stayed low (5-17 at 1M, cap 80) and occupancy stayed at 26-62%. In the fifth the
  median length rose to ~69 and occupancy to ~75%, with its cells drained (mean ~3). No world
  filled with energy to spare. So the plan launches as written with no per-instruction cost. `E_STEP` (an
  energy charge per executed instruction, dissipated, paid from tank then cell, stalling if
  short; ledger term `heat_step`; tested) is implemented and off (0), held in reserve for the
  G5 risk below.

## Arms

All from `designs/base.conf` (125x100, 121 seeds, DECAY 0.0005, MUTATE 0.0002), classic chemistry,
one-sided reactions:

| arm | CELL_ENERGY | LYSIS | purpose |
|---|---|---|---|
| **base** | 0 | 0 | Part A baseline, same seeds and lengths |
| **energy** | 1 | 0 | the energy economy alone |
| **b1** | 1 | 2 | energy + lysis |

Energy parameters (both energy arms): E_INIT 80, E_MAX 80, E_INFLUX 0.015, E_DIFFUSE 0.05,
E_RETURN 0.85, E_LYSIS 0.85, E_MOL_MAX 80.

## Runs

- **Small:** 30 seeds per arm (RANDSEED 18018, 19019, ... 47047), to 2M steps.
  `SPECIESFORGET 1`, `OFFSPRINGLOG 1`, `GZIPLOGS 1`, `COPYEVERY 1000`, `CKPTEVERY 100000`,
  `CKPTKEEPEVERY 500000`.
- **Long:** the first 10 seeds per arm that are alive at 2M continue to 10M.
- **Big:** one 400x300 world for each energy arm (RANDSEED 19019, the 121 seeds at the centre as
  in Part A's big replicates), to 10M. 400x300 rather than 300x200 so the base arm is Part A's own
  four big worlds (the original and replicates 19019, 20020, 21021, all to >= 10M), which already
  exist and need not be rerun.
- Estimated compute on aida (12 cores): small runs to 2M ~1 day, the 10M subset ~1.5 days more;
  the two big worlds run alongside and take ~3 days (Part A's big baseline ran at ~36 steps/s).
  Disk: ~120 GB free, enough with gzip logs.

## Census (every 100k steps, from checkpoints and logs)

- **F0-F3** as in part_b.md, every copying class scored on net gain (`smol-react --final`),
  for each species with >= 20 molecules.
- **F4 lytic predator:** a species with >= 20 molecules whose copying in the window was >= 50%
  funded from its tank (tanks are filled only by lysis, so tank share = lysis share; from
  `energy_sp.tsv`), with lysed symbols > 0, present while its prey are. Because a diverse cloud
  of many small variants can hold a class without any one species reaching 20 molecules
  (Findings 14, 39), the census also sums, per window, all molecules of species with tank share
  >= 50% regardless of size; criterion 1 applies to that sum as well.
- **F5 scavenger / F6 defended prey:** assessed by probes (smol-react `--lysis2` against
  contemporaries and ancestors) only once an F4 class has been detected.
- Also logged per window: median length, occupancy, mean cell energy, lysis events and the
  share of all copying funded by lysis.

## Criteria (fixed now)

1. **New class:** F4-F6 at >= 5% of molecules for >= 3 consecutive 100k windows in >= 2 small
   runs of the b1 arm (or >= 10% in its big run), and in no base-arm run.
2. **Causal coupling:** for a detected F4, removing its prey class (or swapping in ancestral
   prey) in a 3-replicate intervention produces the predicted drop.
3. **Continuation:** whether a further class follows (F5/F6 after F4) by 10M.
4. **Negative:** nothing recorded as negative before the 10M subset and the big runs finish.

## Predictions (how they bear on the two explanations in part_b.md section 1)

- **Energy arm vs base:** selection for shortness strengthens (copying cost grows with length).
  Expected: shorter median length than base. A new class here would be surprising.
- **b1 arm:** lysis-funded classes (F4) appear and persist in >= 2 runs. If they do, and not in
  base, the physics explanation gains weight. If b1 matches the energy arm (no F4, same
  shortening), lysis as built does not open a niche, and the result is recorded as negative for
  B1 without bearing on evolvability yet.
- **The G5 risk:** short processive replicators escape the energy limit and fill the grid,
  reproducing the Part A attractor under a new cost. If that happens in most energy and b1 runs,
  it is recorded as the outcome, and the follow-up is a length-independent cost (e.g. a per-bind
  or per-instruction charge), not a parameter sweep.

## Stop rule

If no F4-F6 class meets criterion 1 by 10M: one 1-day diagnosis (inject the compact processive
replicator and a hand-built predator into evolved b1 worlds, as in G5, to separate accessibility
from viability), record the negative in findings.md, and move to B2.

## Addendum (2 Dec): big energy-only world relaunched

The big energy-only world (400x300, RANDSEED 19019) went extinct at step 60,417. Its loss is
kept on record. To learn how fragile the energy-only physics is at scale, a second big
energy-only world is launched with the next seed (RANDSEED 20020), otherwise identical
(`b1_stage1.sh`, directory `big_energy_s20020`). If it also dies early, that is reported as the
result for the arm, not followed by further reseeds. Nothing else in the plan changes.

## Addendum (2 Dec): criterion 1 met, criterion 2 not; F4 tightened

**Criterion 1 is met as written** by the 10M subset: lysis-funded species (tank share >= 0.5,
lysis > 0) hold >= 5% of molecules for >= 3 consecutive 100k windows in two b1 runs, s18018
(species >= 20 molecules from 3.6M, peak 14%; cloud from 1.5M, peak 38%, still 32% at 10M) and
s21021 (from 3.0M, peak 13%; cloud peak 29%; gone by 4M). `stage1_2M_summary.txt`, census.tsv.

**What the class is** (100k-step replays from kept checkpoints with `SMOL_LYSISLOG`, identical to
the original runs; `lysis_who_summary.txt`):
- s21021 at 3.0M: 53% of dissolved symbols come from the eater's own species, 36% from close
  relatives; the top eaters and the top victims are the same molecules of one family.
- s18018 at 3.6M and 6.0M: the victims are mostly the eaters' own sequence written onto a `HOB`
  fragment (e.g. `HOB` + `UBORY^R$BO>C%N$==?>$BO%ZXHOB`), so the family makes its own prey.
- In both, no species copies itself alone; the family reproduces through partners, so eaters
  and victims are both "non-copiers" in the self-probe.

**Criterion 2 is not met** (`crit2_results.txt`; 3 reseeds per arm, 100k steps). Removing the
prey species lowered the lysis-funded share against a matched random removal in 2 of 3 reseeds
in s21021 and in none in s18018 (where the prey regrow, being the eaters' own copies). Switching
lysis off left the population as large or slightly larger in both, so the world does not depend
on the eating.

**Reading:** lysis-enabled cannibalism (or recycling) within one family, not a predator class
living on separate prey. Recorded as such; not counted as a new functional class.

**Amendment (stricter, for the remaining Stage 1 scoring, the big worlds, and any later
candidate).** Criterion 1 alone no longer names an F4 class. A run that meets it is called a
predator class only if all three also hold:
1. **Different prey.** In a lysis replay from a checkpoint inside the detected window, >= 50% of
   dissolved symbols come from victims that are not the eater's family: the victim's sequence
   neither contains nor is contained in the eater's, and their normalised edit distance is >= 0.5.
2. **Prey viable alone.** The prey species (with every lysis-funded species removed) persist for
   100k steps in at least 2 of 3 reseeds.
3. **Eaters depend on prey.** Removing the prey lowers the lysis-funded share against a matched
   random removal in at least 2 of 3 reseeds, in at least 2 runs (criterion 2).
Runs meeting criterion 1 but failing (1) are recorded as lysis-enabled cannibalism. This was
written after seeing the results above; it only makes the test stricter and does not change the
outcome for s18018 or s21021: both fail (3), and the replays point the same way for (1), though
(1) has not been computed under its exact rule for them.
