# PHASED: scientific validation plan

Fixed 3 Dec 2026, before any validation run. Copied from `docs/phased_update.md` section 7;
the decisions below that the spec left open are marked **(decided here)**.

## Question

Does the phased update (`PHASED 1`) reproduce the behaviour of the current update? If it does
not, the differences go into `docs/findings.md` and the work stops there; the phased update is
not tuned to match.

## Comparison

`PHASED 1` against the existing Part B Stage 1 **base** arm (the current update, same binary
lineage): `designs/base.conf` (125x100, 121 seeds, `DECAY 0.0005`, `MUTATE 0.0002`), 30 seeds
`RANDSEED 18018, 19019, ... 47047`, 2M steps, runs in `~/smol/runs/partb/b1/base/`.

New arm: the same 30 seeds with `PHASED 1` (`THREADS 1`, 10 runs at a time; the output does
not depend on `THREADS`), same logging keys (`SPECIESFORGET 1`, `OFFSPRINGLOG 1`, `GZIPLOGS 1`, `COPYEVERY 1000`,
`CKPTEVERY 100000`, `CKPTKEEPEVERY 500000`), in `~/smol/runs/phased/val/s<seed>/`.
**(decided here)** `CKPTKEEPEVERY 100000` instead, as the base arm used, so that both arms have
checkpoints at every 100k for the measures and snapshots below. Logging keys do not change the
dynamics.

## Measures

Each compared between arms. "Survivors" = runs not extinct at the step in question.

1. Survival to 2M (Fisher exact, two-sided).
2. Median molecule length at 0.5M, 1M and 2M, survivors (Mann-Whitney U, two-sided)
   [`experiments/part_b/medlen.py`].
3. Population size at 1M and 2M, survivors (Mann-Whitney) **(decided here)**: molecules alive
   at that step, from `popdy001.dat.gz`.
4. Parasitic and mutual shares at 1M and 2M, survivors (Mann-Whitney) [`tools/assay.py`].
5. Runs in which a self-scanning top replicator appears by 2M (Fisher)
   [`experiments/parasites/scanpath.py` logic: a species with >= 20 molecules in a popdy sample
   that copies itself exactly in a `smol-react --self` probe and makes >= 1.5 copy operations
   per product symbol]. **(decided here)** popdy samples every 10,000 steps up to 2M (scanpath.py
   looks at every sample up to 600k).
6. QNN over 0.1-2M (Mann-Whitney) [`experiments/part_b/b1_qnn.py`].

## Decision rule

Holm correction across all comparisons (1 + 3 + 2 + 4 + 1 + 1 = 12). "Reproduces the current
behaviour" if no comparison differs at adjusted p < 0.05 **and** the survival difference is
within 25 percentage points. Reported as "no detectable difference at this sample size", not as
equivalence.

Also: grid snapshots at 0.2M, 1M and 2M from three seeds per arm **(decided here: the first
three seeds, in seed order, alive at 2M in each arm)**, for the spatial patterns (replicator
waves with parasites at their trailing edge, as in the 2021 paper's figure 3); any visible
difference is described.

## Scripts

- `val_run.sh`: sets up and runs the 30 PHASED 1 runs on aida.
- `val_summary.py`: computes the measures for both arms, the tests and the verdict;
  output in `val_results.txt`.
