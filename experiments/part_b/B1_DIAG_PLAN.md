# B1 stop-rule diagnosis: can a predator or a processive replicator take hold in evolved b1 worlds? (plan, 5 Dec)

Fixed before any run. B1_PLAN.md's stop rule: no class met criterion 1 as a predator by 10M, so
"one 1-day diagnosis (inject the compact processive replicator and a hand-built predator into
evolved b1 worlds, as in G5, to separate accessibility from viability)". G5 did this in young
calibration worlds (200k): the predator died out in all three, the processive replicator took over.

## Runs

- Worlds: the 7 b1-arm small worlds alive at 10M (`~/smol/runs/partb/b1/b1/s{18018,21021,23023,
  24024,25025,27027,29029}`), from `checkpoint_10000000`.
- Injected, 20 molecules each near the grid centre (`inject.py`, as G5): **PRED** (the seed with
  `^%` before its code: as the active it dissolves its partner) or **C16** (`?=?R>O>B^$O%>C^>`, the
  compact processive replicator).
- Mutation off (as G5: tests whether the molecule itself can persist, not what evolves from it),
  100k steps, checkpoints every 10k. Three replicates per world and molecule (`--reseed 1, 2, 3`):
  7 x 2 x 3 = 42 runs. CPU `~/smol-src` binary, default update (the worlds' own physics).
- The worlds use SPECIESFORGET, so only the species alive at 10M are carried in the run's
  species.tsv (as a resume loads them).

## Measures and reading (fixed now)

Per run: exact copies of the injected molecule alive at 10k, 50k and 100k; symbols it lysed;
share of its copying paid from its tank (lysis); its share of all molecules at 100k.

- **Predator viable** if PRED has >= 20 copies alive at 100k (at least its starting number) in
  >= 11 of the 21 runs. Then the B1 negative is about **accessibility**: a predator can live in
  these worlds but evolution did not produce one. Otherwise the negative is about **viability**:
  as built, B1 gives a predator no foothold even when one is supplied.
- **Processive replicator escapes** if C16 holds >= 10% of molecules at 100k in >= 11 of 21 runs.
  Otherwise the evolved communities resist it, unlike the young worlds of G5.
