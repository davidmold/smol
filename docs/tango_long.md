# Tango long runs: sr4 to 10M steps — pre-registration

Status: frozen on commit (19 Dec 2026, commit 0910f69), before any world was resumed past 2M. Since
then, the hypothesis, metrics, tests and decision rule below do not change; later changes are dated
amendments made before the analysis is run, or post-hoc notes that change no decision.

## Amendment 1 (19 Dec 2026, David, before any world was resumed)

The original text below is left as committed. Where it differs from this amendment, the amendment
applies.

1. **Exact resume, except `lives.tsv`.** These worlds run with `OFFSPRINGLOG 1`. Birth steps are not
   checkpointed, so `lives.tsv` after a resume differs from a continuous run's: lifetimes of molecules
   alive at the resume count from the resume (`docs/findings.md`, Dec 4 side checks;
   `experiments/tango/TANGO_PLAN.md`, G4). Every other output is required to be identical. No metric
   or reported item uses `lives.tsv`.
2. **Output location.** Each world is resumed in a new directory `~/gpuruns/tango/t2long/sr4/<world>`,
   seeded with a copy of its `checkpoint_2000000.txt.gz` and `species.tsv.gz`, as in the t2x resumes
   (`experiments/tango/t2x/`). The confirmatory directories (`~/gpuruns/tango/t2c/sr4/`) are not
   touched.
3. **Test details** (as in `docs/tango_confirmatory.md`, "Contrasts, tests and effect sizes"):
   - Permutation test: 100,000 permutations, numpy default_rng(20261216).
   - Bootstrap: 10,000 resamples, default_rng(20261216). A resample in which an arm has no world
     alive at 10M in a layout is redrawn, at most 1000 times per resample; otherwise no interval is
     given.
   - The statistic is the per-layout difference of arm means. Each layout is weighted by n_A + n_B.
     A layout where either arm has no world alive at 10M is dropped.
4. **QNN across the resume.** The frozen QNN script joins each world's original popdy (0–2M, from
   `~/gpuruns/tango/t2c/sr4/<world>`) with its resumed popdy (rows after 2M). The first record point
   after the resume (2.02M) is measured against the original's 2M sample. Species ids carry over
   unchanged, because `SPECIESFORGET` is off.
5. **Descriptive items 3 and 6.**
   - Item 3, families across time. At each 20k record point, the abundant species (≥ 1% of molecules
     and ≥ 20 molecules, as `net_family.py`) are clustered by single linkage at normalised edit
     distance 0.25 (`net_family.cluster`).
     - A family at point t **continues** an earlier family if any of its species is within 0.25 of a
       species in the archive. The archive holds every species that has been abundant at any earlier
       record point.
     - Otherwise the family is **new** at t. A new family is **established** if it, or a family with
       a species within 0.25 of one of its members, is present at ≥ 5 consecutive record points
       starting at t (100k steps).
     - Each world's count of new established families per 500k window is reported.
   - Item 6, the shadow driven by the births in `copies.tsv`: this is new code, not the existing
     `qnn_shadow.py`. It is exploratory.
6. **Build.** `~/smol-execlog/target/release/smol-gpu` on aida (EXECLOG build, commit adeec4b), md5
   `465b85fc96ddb6ad313102b2cf7a6328`, as recorded in the confirmatory runs' `launch.txt`.
7. **Primary metric changed to a log ratio.**
   - Per-world Δ = log((QNN(late block) + c) / (QNN(early block) + c)), with c = 0.01, natural log.
     The blocks and the survivor rule are as before.
   - Reason: an absolute change penalises the arm that starts higher. To 2M, I2R0W2F2's survivors
     had about 1.5 times the first-half QNN of the other two arms.
   - Equal proportional settling across arms is the null.
   - H1 now reads: the per-world log ratio is larger in I2R0W2F2 than in I2R1W2F2 and than in
     I2R2W2F2.
   - T1, T2, the effect (difference of arm means of Δ, A − B), the permutation test, Holm, the decision
     rule, the not-testable rule and the bootstrap are otherwise unchanged.
8. **Cosmetic:** "(DRAFT)" removed from the title. No other wording changed.

## Terminology note (20 Dec 2026; cosmetic, not an amendment)

The text above and below is left as frozen. It changes no hypothesis, metric, test or decision. In
this document "arm" means one of the three compared conditions (I2R0W2F2, I2R1W2F2, I2R2W2F2) of
the sr4 founder, and "arm means" are the means of those groups. Elsewhere in the Tango documents the
word has been replaced by **condition** or **group** in this sense, and by **founder** or **founder
set** for one founder's set of runs.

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

### Freezing record (19 Dec 2026, before any world was resumed)

- **Analysis script:** `experiments/tango/long/long_analysis.py`, committed in 96f38f5, md5
  `97f5a3bf9a6997c46ae96ffc9767b7a3`. It covers QNN joined across the 2M resume, Δ (Amendment 1,
  item 7), T1/T2 with Holm, the bootstrap, the not-testable rule, and descriptive items 1, 2, 3 and 5.
  It also extracts item 4's data. The permutation, bootstrap and Holm code is `t2_confirm.py`'s,
  copied into the file so the file holds the whole frozen analysis.
- **Code it uses, unchanged:** `tools/families.py` (md5 `a945a559a7d073ab000858ff99776cf8`; single-linkage
  clustering for item 3). Item 4's in-vitro classification uses the parasitism card's
  `cards/parasitism/dynamics.py` (md5 `6e380bf2187319c74389e5bfecde58f1`) and `invitro.py` (md5
  `a0fc0d90e20539928be0f853c4fc64f9`).
- **Item 6** (the shadow driven by the births in `copies.tsv`) is not in the frozen script. It is new
  exploratory code (Amendment 1, item 5), to be written before the analysis runs.
- **Join test** (`experiments/tango/long/jtest.sh`, `jtest.log`; scratch data):
  - All 105 worlds alive at 2M, joined through the 2M→2.05M timing resumes: all present and alive at
    2.04M.
  - The 3 resume-check worlds, joined at 2M and run to 2.1M: QNN series and populations at every
    record point are identical to their continuous 0→2.1M runs.
  - The test stage, run on synthetic 10M data, completes.
- **Items 1 and 3 at step 0:** the step-0 population is the founder alone, as in `popdy_oe.py`.
  For item 3, the archive starts with the founder, so the founder's family is never counted as new.

**Deviation (19 Dec 2026, disclosed):** the join test printed QNN values at the five record points
2.02M–2.1M for two scratch worlds (I2R0W2F2 and I2R2W2F2, WORLD3 RND01). These points are inside the
early block. They were seen before any resume, and they say nothing about the late block or Δ. No
other QNN value after 2M has been looked at. Nothing in the hypothesis, metrics, tests or decision
rule was changed after this.
