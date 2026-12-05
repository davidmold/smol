# smol-gpu acceptance test 1: full-length reruns of the PHASED validation (plan, 5 Dec)

Fixed before any run. The build-out gates (B0-B5, `../buildout_results.txt`) compare GPU and CPU
over windows of 20k-100k steps. This test asks the same question over the full length of real
runs, on runs we already have: the 100 `PHASED 1` runs made on the CPU for the PHASED validation
(findings 40), rerun from scratch on the GPU, every output compared.

Binary: `~/smol-gpu/target/release/smol-gpu`, built 5 Dec 14:32 UTC from branch `gpu` at
c141ff1 (sources checked against the branch by md5 before the runs).

## Runs

- **val**: the 30 seeds of `~/smol/runs/phased/val` (`designs/base.conf`, 2M steps,
  SPECIESFORGET, OFFSPRINGLOG, GZIPLOGS, COPYEVERY 1000, CKPTEVERY 100000, KEEPCKPT 3,
  CKPTKEEPEVERY 100000; 23 of the 30 went extinct). One batch of 30 on card 0.
- **surv**: the 70 seeds of `~/smol/runs/phased/surv/phased` (500k steps, lighter logging). One
  batch of 70 on card 1.
Each run gets its own directory under `~/smol/runs/gpu/accept/{val,surv}/s<seed>/` with the
reference run's `run.conf` copied unchanged; progress lines go to `out.txt` (`--log out.txt`).

## Comparison (`accept_compare.py`)

For every run, every file the reference run has (except `DONE`, `run.conf` and batch markers)
must exist in the GPU run and match: `.gz` files compared decompressed (raw gzip bytes reported
too), checkpoints included (same set of checkpoint files), `out.txt` compared with the steps/s
figure masked. The GPU run must not have extra output files beyond its own batch markers.

**Pass:** every file of all 100 runs identical (decompressed). Anything else is reported run by
run and file by file, and the first differing line is located. Speed (wall time per batch) is
reported, not tested.
