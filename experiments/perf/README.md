# Where smol spends its time (3 Dec)

Profiling build: `~/smol-prof` on aida (a copy of smol-src plus pprof-rs, a SIGPROF sampler,
since perf is not permitted there), gated by SMOL_PPROF / SMOL_PAIRS. Each profile is a 10k-step
resume of a big 400x300 world, run four at a time beside the two big B1 runs.

- `classic_pprof.txt`, `classic_flame.svg`: classic chemistry, `big/classic_400x300` at 9.8M.
- `b1_pprof.txt`, `b1_flame.svg`: energy + lysis, `partb/b1/big_b1` at 8.1M.
- `*_pairs.txt`: binds by (active species, passive species) over the same 10k steps.
  (The classic copy ran without its 7.5 GB species.tsv, so new products of existing species
  get new ids once: its distinct-pair count is slightly high.)

Memory check (smol-src binary, alone apart from the two big runs): a 125x100 classic world
(7.2k molecules, 12 MB resident) ran 10k steps in 3.9 s, 18.4M molecule-steps/s and 6.6M
instructions/s; the 400x300 classic world (116k molecules, 67 MB) ran 2k steps in 33.6 s,
6.9M molecule-steps/s and 3.2M instructions/s. Per molecule, the big world is ~2.7x slower:
it no longer fits in the 32 MB L3 cache.
