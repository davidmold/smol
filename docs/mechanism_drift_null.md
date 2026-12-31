# Plan: a drift baseline for new mechanisms (exploratory)

30 Dec 2026. David agreed: drift among working copiers as primary, ZPA6 labels alongside, steps 1-3 and then stop.

**Changes made while building (before any comparison with real counts):**
- Molecules that can't copy themselves are kept as a second drifting group at its real size, not left out: the front piece of the `^A`
  handshake came from one, so without them drift would be too easy to beat. A changed copy joins whichever group it belongs to.
- The rate of change is the world's own number of new species per 1,000 steps, and each change repeats a real one from its species list
  (child and both parents), which covers strands changed inside a reaction as well as released copies.
- A copier must copy something and release a copy of itself in at least 3 of 5 replays; one that only cuts itself loose doesn't count.

## Question

In the 560 confirmatory Tango worlds, mechpilot counts 390 newly abundant mechanisms among the 367 survivors, and the design census 511 newly
abundant labels. How many would appear if no variant were better than another?

## The baseline

**Drift among working copiers** (primary). For each surviving world:

- Start from its real molecules that can copy themselves, at 500k steps. Run to 2M as `tools/neutral_null.py` does: molecules die at
  random and are replaced by copies of random survivors, with the real world's number of copiers and of births in every 1,000 steps.
- A copy is changed at the rate, and in the ways, seen in that world: single-symbol changes, cut-off pieces, and **joins** of two molecules.
  Joins matter: 21 of 24 worlds got the `^A` handshake by one. Rates come from `species.tsv` and `copies.tsv` for births from copiers.
- A changed copy is kept only if it can still copy itself (smol-mech, 5 seeds). Otherwise the parent is copied unchanged.

So being able to copy is required, but no copier is better than another. Beating this means selection *between* working copiers.

**Pure drift** (secondary): the same without the last rule. Copying should decay; it shows what the rule contributes.

Rejected: feeding each world's real new species into a neutral population (a shadow). They come from the evolved population, so
they already carry its mechanisms, and the baseline would copy the result it is meant to test.

## The measure

A drifting population has no logged reactions, so the counts we have can't be made for it. Instead, in **both** real and drift
populations: give each copier the mechanism of its own self-reaction, and take each mechanism's share of copiers per 500k window.
Same rules as before: merged mechanisms, new = first >= 1% after 500k, established = two windows in a row. ZPA6 labels likewise.

Compare within a world: real count minus the mean of its drift replicates. Then per founder and condition, tested across worlds (sign
flips, Holm over the 12), and per mechanism.

## Steps

1. **Does the simpler measure hold up?** On the real worlds, compare self-reaction counts with the published pair-based ones (390; 168 / 128 /
   94), by founder and condition. If they disagree badly, stop: the comparison would be about something else.
2. **Build and check.** No changes: mechanisms stay as they are apart from drift in share. Rates and kinds of change match the world's.
   One drift run tested against others from the same world: about 5% come out significant.
3. **Pilot:** 12 worlds, one per founder and condition, 20 replicates, both baselines. It sets the number of replicates and the run
   time. **Stop and report.**
4. **All 367 survivors**, after David confirms.

Positive control: the handshake in orig I2R2W2F2 won the takeover tests, so it should beat drift. If it doesn't, the test is too weak.

## Limits

- The self-reaction misses what a copier does with others, including parasites, which are left out.
- The baseline is well mixed; the worlds are spatial, where drift differs.
- It starts at 500k, so says nothing about what evolved before.
- Beating drift shows selection, not open-endedness.

## To decide

1. Primary baseline: drift among working copiers (recommended), or pure drift?
2. Run ZPA6 labels alongside mechanisms (recommended), or mechanisms only?
3. Start with steps 1-3 and stop?

## Step 1 result (30 Dec 2026): mixed, stopped here for David

All 367 surviving worlds (`experiments/mechpilot/selfmech.py`, `selfmech_check.py`, `selfmech_diag.py`). Copying mechanisms newly
abundant (at least 1% of a window, not in 0-500k), self-reaction measure against the pair-based one:

| groups | worlds | self | pairs | rank correlation over worlds | at a 3% threshold |
|---|---|---|---|---|---|
| I2R1 and I2R2, all founders | 275 | 251 | 264 | 0.73 | 238 / 248, 0.83 |
| I2R0 and I0R1 | 92 | 45 | 93 | 0.12 | 36 / 56, 0.28 |
| all | 367 | 296 | 357 | 0.50 | 274 / 304, 0.70 |

- 222 new mechanisms are found by both (207 in the same window), 74 by self-reactions only (57 of these were already abundant at the
  start by pairs), 135 by pairs only.
- Over the 12 groups the rank correlation of the mean per world is 0.04 at 1%, so the measure does not carry the published ordering of groups.
- Pairs-only cases are mostly small mechanisms (below 3% at their peak: sr4 I0R1, orig I2R2) or ones used almost only on a different
  partner (sr4 I2R0, orig I2R0). A drift simulation based on self-reactions can't see the second kind.
- By the stop rule, the plan as written does not go on. The split into I2R1/I2R2 and the rest, and the thresholds other than 1%, were
  looked at after seeing the disagreement.

## Pilot, as set before its results (30 Dec 2026)

David agreed to go on with the I2R1 and I2R2 groups only.

- **Worlds:** 12 over the seven groups, drawn with a fixed seed ("drift pilot 1"): two for each I2R2 group and one for each I2R1 group, plus a
  third for orig I2R2. Two of the three orig I2R2 worlds were drawn from those where the `^A` handshake reached 10% (the positive control).
  Worlds with over 1,000,000 new species from 500k to 2M were passed over for cost (two draws, both S16 I2R1), so the pilot leans to quieter worlds.
- **Replicates:** 20 viable, 10 pure, 500k to 2M. The first window (0-500k) of every replicate is the real world's.
- **Main count:** mechanisms newly abundant at 1%; 3% and newly established as checks; ZPA6 labels likewise.
- **Tests:** per world, the real count against its 20 replicates; over the 12 worlds, sign flips on real minus the mean of the replicates.
  One world per group can't support a test per group.
- **False positives:** each replicate in turn stands in for the real world against the other 19; about 5% should come out significant.

## Pilot result, drift among working copiers (30 Dec 2026)

`experiments/mechpilot/driftreport.py`, full output with pure drift in `experiments/mechpilot/drift_pilot_report.txt`. 12 worlds, 20 replicates each. Totals over the worlds:

| count | real | drift | sign flips p | false positives |
|---|---|---|---|---|
| new mechanisms at 1% (main) | 11 | 21.6 | 0.02 | 5.4% |
| at 3% | 11 | 17.5 | 0.11 | 4.3% |
| at 1%, established | 7 | 12.8 | 0.07 | 5.5% |
| ZPA6 labels at 1% | 15 | 52.4 | 0.0005 | 4.8% |
| *new at 10% / 25% / 50% (chosen after the results)* | 7 / 6 / 6 | 10.1 / 6.2 / 3.5 | 0.19 / 0.93 / 0.23 | 4.9 / 5.0 / 7.0% |

- **The real worlds have fewer new mechanisms than drift, not more** (3 worlds above their drift mean, 8 below, 1 equal). Fits selection
  among working copiers removing most variants. No single world has more than its replicates at p < 0.05.
- **ZPA6**: same direction, stronger. Labels cover 78% of copiers in the real worlds and 51% in drift, which should lower the drift
  count; with shares among labelled copiers it is 17 against 87.5 (its false positives are 8%, so that p is a little too small).
- **Handshake (positive control)**: 21% and 56% of copiers in the two worlds drawn for having it; the highest of their 40 replicates is 5.4%.
  Those worlds were chosen for the outcome, so this is not a test by itself; over all 35 surviving orig I2R2 worlds 24 reach 10% by the same measure,
  against 0 of the 60 replicates of the three pilot worlds.
- **After the results:** new mechanisms becoming the majority: 6 of 12 worlds against 3.5 expected, not significant. The mix is less diverse in the real worlds
  (-0.15, p 0.05): they mostly either change completely or hardly at all.
- **Cost:** 83 core hours for 12 worlds x 20 replicates. All 275 I2R1/I2R2 survivors: about 6.6 days on aida with 20 replicates, 1.7 with 5
  (more if the worlds passed over here for size are included). Drift sd within a world 1.18, sd of real - drift over worlds 1.05, so 5 replicates lose little.

**Decision (David, 30 Dec 2026):** step 4 is not run, with 20 or with 5 replicates. The pilot stands as the result; pure drift for the 12 pilot worlds
finishes and is added here.

**Pure drift (31 Dec 2026; 12 worlds, 10 replicates):** without the rule that copiers must keep copying, copiers fall to 2.6% of molecules on average (55% in the
real worlds and under the main baseline), as expected. New mechanisms among the few left: 33.6 at 1% (real 11, sign flips p 0.0015), 29.8 at 3%,
17.8 established. So requiring only that copiers can copy takes the count from 33.6 to 21.6, and the real worlds are lower still.
