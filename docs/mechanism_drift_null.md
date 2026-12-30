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
