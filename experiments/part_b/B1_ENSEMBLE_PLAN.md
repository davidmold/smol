# B1 ensemble on the GPUs: does a predator class arise anywhere in 128 more worlds? (plan, 5 Dec)

Fixed before any run. Stage 1's b1 arm (30 small worlds to 2M, 10 continued to 10M; B1_PLAN.md
and addenda) and big_b1 produced no predator class: criterion 1 was met twice, both times by
cannibalism within a family. A rare outcome needs more tries before its absence means much. The
GPUs run the B1 chemistry exactly (smol-gpu stage 2; acceptance tests 1-4), so this repeats the
b1 arm at four times the size.

## Runs

- The b1 arm's config unchanged (`designs/base.conf` + CELL_ENERGY 1, LYSIS 2, E_INIT 80, E_MAX 80,
  E_INFLUX 0.015, E_DIFFUSE 0.05, E_RETURN 0.85, E_LYSIS 0.85, E_MOL_MAX 80; SPECIESFORGET,
  OFFSPRINGLOG, GZIPLOGS, COPYEVERY 1000, CKPTEVERY 100000, KEEPCKPT 3, CKPTKEEPEVERY 100000),
  NSTEPS 10M, plus `PHASED 1` (the GPU's update; validated against the default update, findings 40).
- 128 new seeds, RANDSEED 18018 + 1001 k for k = 30..157 (48048 ... 175175; not used for any b1 run).
- Two batches of 64 (k = 30..93 on card 0, k = 94..157 on card 1), `smol-gpu run`.
  Runs in `~/smol/runs/partb/b1ens/s<seed>/`.

## Scoring (the same as Stage 1, B1_PLAN.md as amended 2 Dec)

`b1_census.py` on every run (every 100k), then:
1. **Criterion 1** per run: lysis-funded species (tank share >= 0.5, lysed > 0, >= 20 molecules)
   at >= 5% of molecules for >= 3 consecutive 100k windows. Count the runs that meet it.
2. For each run meeting it, the amendment's three tests, in order, at a checkpoint inside the
   detected window: (1) different prey (lysis replay on the CPU with SMOL_LYSISLOG under PHASED 1:
   >= 50% of dissolved symbols from victims that are not the eater's family: neither sequence
   contains the other, normalised edit distance >= 0.5); (2) prey viable alone (prey species with
   all lysis-funded species removed persist 100k steps in >= 2 of 3 reseeds); (3) eaters depend on
   prey (removing the prey lowers the lysis-funded share against a matched random removal in >= 2
   of 3 reseeds).
3. **A predator class has arisen** if any run passes all three. Runs that meet criterion 1 and
   fail (1) are recorded as cannibalism, as in Stage 1.

Also reported: survival to 2M and 10M, median length, and the share of copiers (F0) at 10M,
beside Stage 1's b1 arm (noting the update differs).

## Addendum (5 Dec, 21:20 UTC): relaunched with --drain 10

The first launch (18:17 UTC) stopped in both batches at about step 25,000-30,000 with smol-gpu's
"device error flags 0x40" (field log full), a buffer limit not reached by the build-out gates (B4
ran one B1 small world, not a 64-world B1 batch). Nothing was scored from it; its directories are
kept as `~/smol/runs/partb/b1ens_failed1`. Relaunched at 21:17 UTC from scratch with the same
seeds and configs and `--drain 10` (drain the device logs at least every 10 steps; results do not
depend on it, docs/tools.md). Past the failure point at 70k without error.
