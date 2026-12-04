# PHASED: early-survival check

Fixed 3 Dec 2026, before any of these runs. Follows the validation in `PLAN.md`, which gave
"no detectable difference" but with survival to 2M at 14/30 (current update) vs 7/30 (PHASED 1),
22 of 23 PHASED deaths before 500k (findings section 40).

## Question

Is early survival (to 500k) lower under PHASED 1 than under the current update?

## Runs

`designs/base.conf` (125x100, 121 seeds, `DECAY 0.0005`, `MUTATE 0.0002`), 500k steps. Two arms:

- **current**: PHASED off, binary `~/smol-phased` (byte-identical to main with PHASED off: gate
  P1);
- **phased**: `PHASED 1`, `THREADS 1`.

Seeds: the 30 from the validation (`RANDSEED 18018 + 1001 k`, k = 0..29) plus 70 new ones
(k = 30..99, 48048 ... 117117), so 100 per arm with the same seeds in both. For k = 0..29 the
existing runs are used (`~/smol/runs/partb/b1/base`, `~/smol/runs/phased/val`): their first 500k
steps are what a 500k run would give (NSTEPS and logging keys do not change the dynamics). New
runs in `~/smol/runs/phased/surv/{current,phased}/s<seed>/`, with lighter logging (`GZIPLOGS 1`,
`CKPTEVERY 500000`, `SNAPEVERY 10000`).

## Measure and test (the only one)

Alive at 500k = the run's `out.txt` has no `EXTINCT at step N` with N <= 500000.
Fisher exact test, two-sided, on alive / dead at 500k, current vs phased, all 100 seeds per arm.
p < 0.05: early survival differs (direction from the proportions). Otherwise: no detectable
difference at this sample size. The difference in proportions is reported with a 95% interval
(Newcombe, from Wilson intervals).

## Reported alongside (descriptive, not part of the decision)

500k was chosen after seeing the first 30 seeds (where the gap appeared), so those 30 are not
independent of the question. The same comparison on the 70 new seeds alone is reported as a
replication. Also: survival at 100k, 200k and 300k per arm.

## Added after the plan, before any result was seen (code review, 4 Dec)

- **Paired replication.** Each seed runs in both arms, so the 70 new seeds are also compared
  paired: an exact McNemar test on the seeds alive at 500k in one arm only. This is reported
  next to the primary result as the independent check of the 500k finding (500k was chosen after
  seeing the first 30 seeds). The primary test and verdict above are unchanged.
- **Run validity.** A run counts only with an `EXTINCT` record or a complete checkpoint at 500k
  (whole gzip stream readable, header, STEP and molecule count consistent);
  otherwise the summary stops and lists it (a crashed run must not count as a survivor).

## Scripts

`surv_run.sh` (runs), `surv_summary.py` (-> `surv_results.txt`).
