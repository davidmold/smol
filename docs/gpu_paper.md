# The 2021 paper's configurations on smol-gpu (branch gpu-paper, Dec 2026)

Task from David (11 Dec 2026): run Hickinbotham et al. 2021's parasite-paper configurations in
bulk on smol-gpu. The paper's rules in smol: `COMPAT_PARTNER 1`, `ENCOUNTER_TURN 1`,
`COMPAT_DELETION 1`, `DECAY 0.0005`, `MUTATE 0.0002`. Layouts (`~/smol/runs/observe/base/` on
aida): box.conf (125x100, 121 seeds in a block), rand.conf (100x125, 51 in random pairs),
slot.conf (250x50, 121 block); pf.conf = box + `PARASITEFREE 1`.

## Stage 1: the three switches on smol-gpu

As CPU PHASED (`src/world/phased.rs` act_free, `src/reaction.rs` copy):

- `COMPAT_PARTNER`: candidates in `World::scan_order` (dx outer, dy inner, each -1, 0, 1)
  instead of `neighbours_into` (dy outer); the first free one that has not had its turn; one
  ignored f64 draw in place of `below(n)`.
- `ENCOUNTER_TURN`: the chosen partner's turn marker is set at the encounter, bound or not.
  On the GPU it is set after the binding lookup, not before as on the CPU: an action stopped in
  probe mode for a large alignment must leave other turn markers alone, since the replay
  chooses the partner again. Nothing reads the marker in between, so the order is invisible.
- `COMPAT_DELETION`: a copy-deletion (mutation draw < m, second draw >= 0.5) also bumps I.

Per world, not per batch: `DevWorld.oldr` points at one u32 per world (`OLD_PARTNER 1`,
`OLD_TURN 2`, `OLD_DELETION 4`), null when no world of the batch uses them, so a batch can mix
rule sets and the default path reads nothing new. Rejected with `VESICLES` (no CPU version).
The binding cache is shared by the batch; it depends only on the sequences, so mixing is safe.

**Gates** (`experiments/gpu/paper_gates.sh`, results in `paper_gates_results.txt`):
P0 default unchanged (new build vs the current `~/smol-gpu`, base.conf and a box batch, all
files and stdout); P1 per layout a mixed batch of 15 (none, P, T, D, PTD x 3 seeds), 100k
steps, each world byte-identical to its CPU PHASED 1 run (popdy, species, copies, lives,
snapshots, checkpoints, progress lines); P2 the PTD worlds alone on the other card; P3 resume
(CPU->GPU, GPU->GPU, GPU->CPU at 50k vs straight CPU); P4 `--check` every step, 3 box worlds x
3000 steps from a full grid (50k); P5 slot, which fills slowly, a batch of 8 to 400k (two reach
~9.9k molecules); P6 `--drain 100` leaves the output unchanged.

**Result (11 Dec): all pass.** 45 mixed-batch worlds + 9 alone + 8 long slot worlds byte-identical
to CPU PHASED 1 (all files and progress lines); resume exact both ways (with OFFSPRINGLOG off:
lives.tsv is inexact on any resume, CPU included, findings 40); default output unchanged. The
existing sequential observe/box runs reproduce byte for byte on `~/smol-src` (seeds 18018, 19019).

**Speed** (aida, card 1, while the L2 batches ran on both cards; full-grid box worlds resumed from
sequential checkpoints at 0.3-2M with PHASED 1, `~/gpuruns/paper/timing`):

| batch | batch steps/s | molecule-steps/s | worlds/hour/card at 2M steps | GPU memory |
|---|---|---|---|---|
| 40 | 343-345 | 1.1e8 | 25 | |
| 168 | 144 | 1.9e8 | 44 | ~10 GB (drain 250) |
| 240 (72 repeated) | 115 | 2.2e8 | 50 | ~10.8 GB (drain 100) |

Worlds that die stop costing, so real batches (about half the box worlds die early) go faster.
At the default drain (1000 steps, POPDYEVERY) a 240-world batch needs ~20 GB and fails;
`--drain 100` costs nothing measurable (40 worlds: 345 vs 343).

## Stage 2: PARASITEFREE on the GPU

Not built. The cost was measured on 5 Dec (`docs/gpu_buildout.md` stage 3, step 1): probes are
long-tailed (1-28% hit the 15,000-step cap, single probes 20-28 ms of CPU), and in a batch
each of the ~20 phases waits for its slowest probe; the simulated GPU batch reaches about 1.2x
the whole 12-thread CPU at best, below the 2x bar. The pf controls stay on the CPU.

**Closed (13 Dec).** Would a per-world sequence -> result cache cut the tail? Measured with a
logging-only build (output byte-identical to the validated binary) on `runs/pfree` pf (PARASITEFREE 1)
and pfq50 (PARASITEFREE 2, PFPROB 0.5), seeds 201-203, resumed 1M -> 1.2M, plus pf s201 from 0 to 200k:

| world | calls | distinct (= misses) | repeat share | capped (% of distinct) | repeat share of calls to capped | misses/1k steps, first 10k | last 100k |
|---|---|---|---|---|---|---|---|
| pf s201 | 7.30M | 44,324 | 0.994 | 4,936 (11%) | 0.71 | 467 | 184 |
| pf s202 | 7.51M | 56,961 | 0.992 | 6,126 (11%) | 0.64 | 500 | 262 |
| pf s203 | 6.49M | 67,374 | 0.990 | 7,423 (11%) | 0.60 | 522 | 302 |
| pfq50 s201 | 3.73M | 16,252 | 0.996 | 1,812 (11%) | 0.80 | 151 | 54 |
| pfq50 s202 | 4.65M | 11,599 | 0.998 | 1,063 (9%) | 0.75 | 109 | 49 |
| pfq50 s203 | 4.97M | 29,657 | 0.994 | 3,314 (11%) | 0.80 | 291 | 140 |
| pf s201 from 0 | 4.26M | 67,976 | 0.984 | 5,484 (8%) | 0.45 | 33 | 375 |

Repeats are 98-99.8% of calls, but the CPU already caches per world (`selfcopy`), and the 5 Dec
cost counted misses only, so a cache was already assumed (without it, probe work over 200k steps
would be ~1.34G interpreter steps per pf world instead of 82-126M). The tail is new sequences
that hit the cap: ~1 in 9 distinct probes, ~90% of probe work (e.g. 74.0M of 82.5M steps in pf
s201), and a cache cannot remove them. Late miss rates (0.18-0.30 per step in pf) are inside the
5 Dec range, so its cold start did not bias it much. Worlds share 0-0.4% of probed sequences, so a
batch-wide cache would not help either. Stage 2 stays closed; PF stays on the CPU.
Loop detection was considered and not built: of 1,000 capped probes (pf s201-203 at 1M), 174 are
deterministic loops (full state repeats, no `$`/`?` in the loop; 735 with no outcome-changing draw),
but probes take only 1.2% of pf s201's wall time on the CPU (0.137 of 11.5 s, 1.0M -> 1.02M).

## Stage 3: is phased close enough to the sequential update under the old rules?

Findings section 40 compared the updates under the default rules only. Fixed before the runs:

- **Arms.** SEQ: sequential CPU (`~/smol-src` smol, PHASED 0); PH: PHASED 1 (smol-gpu; CPU
  PHASED 1 is byte-identical by the stage 1 gates). box.conf, seeds 18018 + 1001k, k = 0..39,
  2M steps. SEQ reuses `~/smol/runs/observe/box` (k = 0..9, run with these rules on the
  sequential path; reproducibility checked by rerunning one seed to 100k); the other 30 run new.
- **Measures**, each per arm with a 95% CI, and the two arms compared:
  1. alive at 2M (Wilson CIs; difference with Newcombe CI; Fisher exact; McNemar on matched seeds);
  2. extinction times (Kaplan-Meier, censored at 2M; log-rank);
  3. molecules at 0.1, 0.25, 0.5, 1, 1.5, 2M among worlds alive then (median, bootstrap CI;
     Mann-Whitney);
  4. top replicator at 1M and 2M (replicators.py's rule: made and received >= 3 exact copies in
     the 200k steps up to that point; the most abundant): length, and self-copy time
     (smol-react `--self`, mutation 0, steps to the first product, median over 20 trials);
  5. parasite share at 1M and 2M (section 18: species present at the checkpoint classed by the
     next 20k steps' copies; P = never copied, was copied exactly; share of molecules). At 1M the
     run's own copies.tsv over (1M, 1.02M]; at 2M a 20k-step resume in a separate directory
     with a copy of the run's species.tsv (without it a resume gives exact copies new species
     ids and the P share collapses: 0 instead of 0.38 on observe seed 20020 at 1M; with it the
     resumed copies.tsv equals the original run's window byte for byte).
- **Runs.** SEQ k = 10..39 launched 11 Dec (`runs/paper_box_seq`, batch.sh, 8 at a time). PH
  waits until L2 has finished and both cards are idle (David, 11 Dec), then runs as two batches
  of 20 (`runs/paper_box_ph`); `experiments/gpu/stage3.sh` does the waiting, the windows and
  the comparison unattended.
- **Verdict rule.** Holm over the 14 primary tests (Fisher for 1, log-rank for 2, 6 for 3,
  4 for 4, 2 for 5; McNemar is secondary). "Difference" if any survives Holm; otherwise "no detectable difference at
  n = 40", with the CIs stated. Not a claim of equivalence: David decides whether the GPU runs
  count as paper-equivalent.

## Stage 4: bulk launcher

`experiments/gpu/paper_launch.sh LAYOUT COND NWORLDS STEPS [--k0 K] [--devices 0,1] [--batch 240]
[--set KEY=VAL] [--desc TEXT] [--dry]` (header has the details): writes `runs/COND/seed<N>/run.conf`
(the observe base config + RANDSEED, NSTEPS, PHASED 1), adds COND to conditions.json, packs the
worlds into batches of at most 240 spread over the cards (one worker per card), raises ulimit -n,
runs with `--drain 100`, marks finished worlds `done` and logs each batch to `runs/COND/launch.txt`.
smol appends to its logs even on a fresh run, so a half-run world's files are moved to
`interrupted_<time>/` and it runs again from the start. Tested in scratch (4 worlds, 2 batches:
identical to CPU PHASED 1; rerun skips; an interrupted world reruns identically).

**Stage 3 result (12 Dec; `experiments/gpu/stage3_results.txt`).** Nothing survives Holm; the
rule fixed above gives **no detectable difference at n = 40** (not equivalence; David decides).
Alive at 2M 16/40 SEQ vs 14/40 PH (difference +0.05, 95% CI [-0.16, +0.25]; matched seeds 10 vs 8,
McNemar p = 0.82); log-rank p = 0.61 (KM medians 1158k vs 765k, deaths' medians 225k vs 137k).
Molecules, top-replicator length and self-copy steps, and section 18 parasite share all overlap;
the smallest raw p is molecules at 0.25M (7110 vs 5641, p = 0.014, Holm 0.19). Parasite share is
lower in PH at both times (0.35/0.26 at 1M, 0.25/0.18 at 2M) but with wide CIs. 7 (1M) and 10
(2M) top replicators make no exact self-copy (cross- or inexact replicators) and are left out of
the self-copy measure. The CIs are wide: survival differences up to ~20 points either way, or
population shifts of ~20%, cannot be excluded at this n.

Real batch timing (2M steps, cards otherwise idle): 20 box worlds in 1619 s (card 0) and 2393 s
(card 1), i.e. 30-44 worlds/hour/card at batch 20 (about half the worlds die early).
