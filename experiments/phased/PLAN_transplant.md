# PHASED: speed on the processive transplant experiment (findings §14)

Fixed 4 Dec 2026, before any of these runs.

## Question

How much faster is a real experiment under PHASED 1, and does it reproduce §14's outcome?
Primarily a speed measurement; the outcome comparison is a check.

## Runs

The §14 transplant design, unchanged (`experiments/processive/transplant.py`): sequences E1, E2,
M1, M2 (processive) and ORD (ordinary replicator, control) from `experiments/processive/seqs.json`,
20 molecules into a cleared 5x5 patch of (a) an empty 125x100 world and (b) six small classic
communities evolved for 2.5M steps (`~/smol/runs/pr0x/seed{21021,29029,36036,40040,47047,56056}`,
from their 2.5M checkpoints), plus NONE (patch cleared, nothing added) in the communities;
3 replicates, 300k steps, mutation 0.0002: 123 runs per arm. Same seeds, edits and reseeds as §14.

- **current**: the current update (PHASED off), binary `~/smol-src` (main).
- **phased**: `PHASED 1`, `THREADS 1`.

Each arm runs alone on aida (nothing else running), 10 runs at a time; the arms run one after the
other. The originals were run in October with an older binary, so they are not a timing baseline.

**Single-run latency**: one transplant (M1 into seed29029, replicate 0) run alone, at the current
update and at PHASED with THREADS 1, 2, 4, 8.

## Measures

1. **Speed (primary):** wall time of each arm (throughput, 10 at a time); per-run wall time and
   steps/s; single-run wall time by THREADS.
2. **Outcome (check):** `tools/transition_scan.py --every 50000` on every run (as §14's
   `scan_tp`), summarised by `experiments/processive/tp_agg.py`. Per arm: introductions of
   processive sequences (E1, E2, M1, M2) established (>= 10% processive at 300k) in empty worlds
   and in communities; ORD and NONE established. Compared between arms (Fisher exact, two-sided,
   on established / not, pooled processive introductions into communities), and with §14
   (64/72 in communities, 12/12 empty, 0 ORD, 0 NONE).

## Expectations

Throughput: about equal (one thread of PHASED runs at about the default's speed, and the batch
already uses the cores). Single-run latency: some speed-up with threads, smaller than the ~5x on
400x300 worlds, as a 125x100 world's phases have only ~600-800 cells. Outcome: the §14 pattern
in both arms.

## Scripts

`tp_run.py` (runs, timing), `tp_latency.sh` (single-run latency), scans and `tp_agg.py` per arm;
results in `tp_results.txt`.

## Stopped (4 Dec, before any arm ran)

Stopped by decision after ~10 minutes, during the first latency run, in favour of the GPU spike
(`docs/gpu_phased_spike.md`): the corrected estimate (the evolved communities are full worlds of
~11k molecules, ~20 minutes per 300k-step run on one thread, so ~3 hours per arm) already said
what the CPU gain on this kind of experiment would be. The one measurement taken: the current
update ran M1 into seed29029 at ~260 steps/s (163k steps in 10.5 minutes, alone on aida).
