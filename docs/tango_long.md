# Tango long runs: sr4 to 10M steps — pre-registration (DRAFT)

Status: draft for review. To be committed to `docs/tango_long.md` before any world is resumed past 2M.
Once committed, the hypothesis, metrics, tests and decision rule below do not change; later changes are
dated amendments made before the analysis is run, or post-hoc notes that change no decision.

## Question

Under the same founder code, does the difference in evolutionary activity between forced partner-copying
and the other two copying regimes grow with time? Specifically: do forced self-copying and unrestricted
sr4 populations settle while forced partner-copying populations keep generating activity?

Background (exploratory, from the confirmatory runs to 2M): median QNN among survivors, first half /
second half — sr4 I2R0W2F2 1.11 / 0.59, I2R2W2F2 0.68 / 0.32, I2R1W2F2 0.74 / 0.22. These motivate the
question; they are not evidence for it.

## Hypothesis

H1: For sr4, the per-world change in QNN activity from the early block (2M–4M) to the late block
(8M–10M) is larger in I2R0W2F2 (R fixed on the partner) than in I2R1W2F2 (R fixed on the own strand)
and than in I2R2W2F2 (standard).

## Design

- Founder: sr4 only (`$^$?$^$?$$$BLU>C$=?BLU>?BLU>?BLU>?BLU>$$BLU===%}OYH`).
- Arms: I2R0W2F2, I2R1W2F2, I2R2W2F2.
- Worlds: the confirmatory sr4 worlds of these three conditions (fresh seeds RANDSEED = 200003 +
  1001·k, k = 0..19; WORLD1 125×100 and WORLD3 250×50): 40 worlds per arm, matched seeds across arms.
- Every world alive at 2M is resumed from its 2M checkpoint, unchanged rules and build (smol-gpu
  adeec4b, EXECLOG on, GZIPLOGS as in the confirmatory runs), to 10,000,000 steps. No reseeding.
  Worlds extinct before 2M stay extinct and are counted in survival.
- Before resuming: verify exact resume on one world per arm (resume 2M → 2.1M and compare with a
  continuous run's output by md5), and give a disk and time estimate.
- No interim look at the tested metric. Survival and disk may be monitored.

## Metrics

- QNN, as in the report's S&H 2024 page (Stepney & Hickinbotham 2024; record points every 20k steps;
  per point, the sum over species whose share rose of the squared rise). Window activity = the sum of
  per-point values within a window.
- Early block = record points in (2M, 4M]; late block = (8M, 10M].
- Per-world change Δ = QNN(late block) − QNN(early block), for worlds alive at 10M.

## Tests and decision rule

- T1: Δ(I2R0W2F2) vs Δ(I2R1W2F2). T2: Δ(I2R0W2F2) vs Δ(I2R2W2F2).
- Effect = difference of arm means of Δ (A − B). Unpaired permutation test stratified by layout,
  weighted as in the confirmatory C2/C3 (100,000 permutations, seed fixed in the script), two-sided.
- Holm correction over T1 and T2 at family-wise α = 0.05. A test is supported if and only if its
  Holm-adjusted p < 0.05 and the effect is positive. A negative significant effect is reported as such.
- Block-bootstrap 95% intervals (resampling seed blocks within layout, 10,000 resamples) are always
  reported and never decide.
- Not testable: fewer than 10 worlds alive at 10M in either arm; enters Holm with p = 1.

## Reported alongside (descriptive, not tested)

1. Survival over time per arm and layout (alive at each 500k).
2. Window QNN in 500k windows over 0–10M, per arm, among worlds alive at each window's end, and the
   same restricted to worlds alive at 10M.
3. New families established per 500k window (families by single linkage at 0.25; a family is
   established when it first reaches ≥ 1% of molecules at a record point and stays above it at the
   next).
4. Parasitic share of exact copies by mechanism (machinery vs catalytic, from exec.tsv) per 500k window.
5. Strand use (I and R codes from exec.tsv) per 500k window.
6. QNN against a shadow driven by the real births in copies.tsv (exploratory; our construction).

## Known limitations

- Survivor selection: Δ is defined only for worlds alive at 10M. Arms with more deaths may retain
  atypical worlds. Survival over time (item 1) is reported so this can be judged.
- QNN measures activity, not complexity or novelty of kind; item 3 is the closer measure of innovation.
- sr4 has formed no copy networks in any condition to 2M, so this design addresses antagonistic, not
  cooperative, coevolution.
- One founder; results do not generalise beyond sr4 without further founders.

## Optional (not part of the test)

pi1 I2R0W2F2, where survivors form copy networks, would cover cooperative coevolution. It has no
confirmatory worlds, so it would need new runs; if run, it is exploratory and reported separately.

## Freezing

The analysis script (QNN windows, Δ, permutation and bootstrap) is written and committed, with its md5
recorded here, before any resumed world passes 4M. It is run unchanged on the final data.
