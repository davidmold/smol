# Spec: GPU build-out (`smol-gpu` for real runs)

Status: stage 1 built and gated (4 Dec; findings section 42: every parity gate passes; the big
world with logging runs at 88% of 1381 steps/s, 92% of the spike measured in the same session).
Stage 2 built and gated (4 Dec; findings section 46: B0-B4 pass). Deviation from section 4,
chosen with the user: the order-sensitive f64 sums (influx, cap excess, every EDelta) are done
on the host, in the CPU's order, from logs the kernels write in that order, not on one GPU
thread per world (the host adds a dependent chain of f64s far faster). Branch: `gpu`, from
`gpu-spike`. Builds on the spike (`docs/gpu_phased_spike.md`,
`docs/findings.md` section 41) and its code (`smol-gpu/`). `CLAIM` (`docs/claim_update.md`) is
shelved: the spike showed it would not give an order of magnitude, and it would cost exactness.

## 1. Goal

Make `smol-gpu` a drop-in replacement for `smol` under `PHASED 1` for the runs we actually make:
**every file it writes is byte-identical to what `smol` writes for the same run**, so all
existing tools (dashboard, viewer, `summarise.py`, `families.py`, `replicators.py`, ...) work
unchanged, CPU and GPU runs can be mixed and resumed across each other, and the `PHASED`
validation (findings 40) keeps covering every GPU run without new science runs.

Exactness is the rule throughout: a GPU feature that cannot be made exact is left out (rejected at
load) and recorded, not approximated.

## 2. Stages

Each stage is usable on its own; build and gate them in order.

**Stage 1: classic chemistry, full output.** Everything `smol run/resume` writes for the classic
options the spike supports, plus run control:
- `popdy001.dat` (POPDYEVERY), `species.tsv` (id, born, parent ids, sequence, in creation order),
  `copies.tsv` (COPYEVERY windows), `grid.snap` (SNAPEVERY), `live.grid` and `live.json`
  (LIVEEVERY), checkpoints every CKPTEVERY with KEEPCKPT and CKPTKEEPEVERY, the final checkpoint;
- `GZIPLOGS` (one gzip member per checkpoint interval, as `output.rs`), `SPECIESFORGET` (at each
  checkpoint, as `World::forget_species`);
- stdout: the progress line every 1000 steps with all its counters (`enc bind kin ended prod
  pairdecay ... instr ...`), `EXTINCT at step`, `SPECIESFORGET` lines; identical to `smol`'s except
  the steps/s figure;
- `run` and `resume` with `--nsteps`, `--reseed`, `--set`, as `smol`; resume reads species.tsv(.gz)
  as `smol` does.

**Stage 2: the Part B B1 chemistry** (big_b1 and the B1 arms): `CELL_ENERGY`, `LYSIS 1/2`,
`E_STEP`, `E_INIT/E_MAX/E_INFLUX/E_DIFFUSE/E_RETURN/E_LYSIS/E_MOL_MAX`, and `OFFSPRINGLOG`
(`lives.tsv`, the placed column of `copies.tsv`), with `energy.tsv` and `energy_sp.tsv`.

**Stage 3 (on demand, not part of this spec's gates):** the other options PHASED supports
(`PARASITEFREE`, `STRANDCOPY`/`TRANSLATE`, `DECAY_CHEM`, `DECAY_INDEPENDENT`, `RATE_MIN/MAX`,
`COMPAT_*`, `ENCOUNTER_TURN`, `QSEARCH`, `BINDLEN`, `BIND_T`, `DISTURB`, `DAMAGE`), each only
when an experiment needs it, each with its own `--check` gate.

*Parked (Dec 5): `PARASITEFREE` (1, 2, `PFPROB`) together with the old-rules switches
(`COMPAT_PARTNER`, `ENCOUNTER_TURN`, `COMPAT_DELETION`), one piece when an experiment needs it
(likely the parasite dose series, `experiments/parasites/dose.sh`: 50 small worlds, a batch).*
The plan: (1) first measure on the CPU how often `can_self_copy` misses its cache, since a miss
is up to 3 x 5000 interpreter steps on one GPU thread (~1 ms, stalling its phase), and that rate
decides whether the GPU still pays; (2) `self_copy_probe` on the device: the interpreter
(`exec_step`, `copy`, `cleave`) made to run on two scratch strands as well as on cells, mutation
off, the product compared instead of placed, alignments inline, seeds `0x5eed + trial`; (3) a
device cache, sequence key -> result (speed only); (4) misses in queue mode go to a probe queue
and kernel, then replay (as large alignments), inline in warp mode; (5) `place_product`'s
blocking, the `PFPROB` draw (only when < 1), `dissolve_lost`, the blocked / pfpassed counters
in the Step lines; (6) gates: a probe harness (GPU against CPU `self_copy_probe` on random
sequences and real pfree species), then `--check` and byte-identity on PARASITEFREE 1, 2 with
PFPROB < 1, and the old-rules switches.

*Step (1) measured (Dec 5, CPU PHASED 1, THREADS 1, `runs/pfree` q = 0.5 and 1, 3 seeds each at
100k and 2M, 5000 steps from the checkpoint; the cache starts empty there).* Steady state: 0.09
to 2.0 misses per step (0.013 to 0.17 per 1,000 molecule-steps), 26 to 120 us of CPU per miss,
1-7% of CPU time. The lengths are skewed: median 120-640 interpreter steps, but 1-28% of probes
run to the 15,000-step cap, and single probes take up to 20-28 ms on the CPU. In a 64-world
batch each of the ~20 phases waits for its longest probe: simulated from the measured probe
streams, a GPU thread even 3x slower than a CPU core gives ~130 steps/s (1.2x the whole CPU,
12 x ~600 steps/s from the dose logs); 10x slower gives 0.5x. Without probes (old rules only)
the estimate is ~2.9x. So PARASITEFREE on the GPU does not pay as designed; not built.

## 3. Design (stage 1)

The spike's device step is unchanged. What changes is what the device records and when the host
looks.

**Species stream entries** grow from a key to a record: key; kind (product placed, product lost,
release); the step; the parents' species handles (`sp_act`, `sp_pas` of the bond, as the CPU passes
them to `species_of_keyed`); and an offset into a per-drain **byte arena** holding the sequence.
The host resolves entries in order exactly as `species_of_keyed` does and, for a new id, writes
the species.tsv line (born = step + 1, parents resolved through earlier entries). Copying every
looked-up sequence is simple and cheap (big world about 350 lookups per step); a device-side
"seen" filter is an optional optimisation, not required.

**copies.tsv** comes from the same stream: every product record (placed or lost) is one
`obs.product(sp_act, sp_pas, sp_prod, placed)` call, aggregated by the host per COPYEVERY window.

**Counters**: the device keeps per-world integer counters for every field of the progress line.
`kin` needs species ids (a restored molecule and a new product can share a sequence but not an
id), so binds are logged as handle pairs (count only) and resolved on the host.

**Drains** happen at every step that is a multiple of POPDYEVERY, SNAPEVERY, LIVEEVERY, COPYEVERY,
CKPTEVERY or 1000 (and when the stream is near full), so every handle is resolvable when an
output needs it. Popdy, snapshots and the live view download only the per-cell state, species
handles and (live view) the strands of the 40 representative molecules; checkpoints download
everything, as the spike does at the end.

**Extinction**: as the spike (the merge records the step; the host stops there with the RNG state
of that step and writes what `smol` writes on extinction).

**Two cards**: one process per card (`--device`), each running one big world or one batch. No
cross-card work. `batch.sh` gets a GPU mode: a jobs file whose lines are grouped into batches of
same-grid, same-chemistry runs.

## 4. Design (stage 2)

- **Cell energy** lives per cell on the device; influx and diffusion are one kernel before the
  phases, with the CPU's arithmetic in the CPU's order (the stencil is per cell, the caps and the
  `heat_cap` excess are sums: do the sums in the CPU's order on one thread per world, or in a
  fixed-order reduction proven identical).
- **Per-action energy flows** (`EDelta` in `phased.rs`) are recorded as events and summed in
  merge order, as `commit` does; f64 sums must be done in exactly that order (sequential per
  world in the merge kernel, or on the host).
- **LYSIS** and `orig` bookkeeping and **E_STEP** stalls follow `phased.rs`; the bond record gains
  `orig[2]` and the molecule its tank (checkpointed as now).
- **OFFSPRINGLOG**: per molecule `born`, `made`, `copied` on the device; removals carry them to
  the merge, which builds the per-species lifetime totals in order (`record_death`); the exact-copy
  credit compares the product with both parents' strands at placement time, as `place_product`.

## 5. Gates (scripted in `experiments/gpu/`, results committed)

A gate passes only if both runs exit 0 and every expected file exists and is complete on both
sides (gzip members tested, checkpoint structure checked as `experiments/phased/gates.sh`).

- **B0, CPU unchanged:** `smol` from the branch byte-identical to main (PHASED 0 and 1).
- **B1, stage 1 parity:** `smol-gpu` vs `smol --set PHASED=1`, every output file compared
  (decompressed), stdout compared with the steps/s figure masked:
  (a) `designs/base.conf` from a fresh start to 100k with a seed that survives, with the
  logging settings of the small-world experiments (GZIPLOGS, SPECIESFORGET, COPYEVERY 1000,
  CKPTEVERY 50k);
  (b) the big classic world from 9.8M for 20k steps with its own run.conf settings (POPDYEVERY
  1000, SNAPEVERY 10000, LIVEEVERY 200, CKPTEVERY 10000 for the test);
  (c) a batch of 16 small worlds, 10k steps, each compared with its own CPU run.
- **B2, crossover resume:** GPU to 50k then CPU to 100k, and CPU to 50k then GPU to 100k, each
  identical to the straight CPU run (logs as `PHASED` P3, without SPECIESFORGET/OFFSPRINGLOG, whose
  resume caveat is in findings 40).
- **B3, per-step check:** the spike's `--check` on 4 worlds x 5000 steps, still passing.
- **B4, stage 2 parity:** as B1(a) and B1(b) with the B1 settings (`big_b1` from its latest
  checkpoint for 20k steps; a fresh B1 small world, seed 21021, to 100k), including `energy.tsv`,
  `energy_sp.tsv` and `lives.tsv`; plus the energy ledger closing every step in `--check`.
- **B5, speed (reported):** steps/s with the real runs' logging settings, against the spike
  (target: at least 90% of the spike's 1381 steps/s on the big classic world), and both cards
  running at once.

## 6. Out of scope

`CLAIM`; options outside stage 1-2 unless an experiment asks; `TRACESEQ`, `TWOSIDED`, `DISPLACE`,
`VERTICAL`, `DEPTH` (rejected by `PHASED` itself); the binding-cache CPU quirk (findings 41) stays
as it is on the CPU.

## 7. Deliverables

Branch `gpu`: stage 1 and stage 2 in `smol-gpu/`; gate scripts and results in `experiments/gpu/`;
`docs/switches.md` and `docs/tools.md` entries for `smol-gpu`; a findings section with the gate
results and speed. On aida: build in `~/smol-gpu`, runs under `~/smol/runs/`, nothing running is
touched; the dashboard should show GPU runs like any other (add their conditions to
`conditions.json`).
