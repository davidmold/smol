# Spec: GPU spike for the phased update (`PHASED` on CUDA)

Status: spec for a time-boxed feasibility spike (4 Dec). Branch: `gpu-spike`. Builds on
`docs/phased_update.md` and `src/world/phased.rs`; `CLAIM` (`docs/claim_update.md`) is deferred
until this spike has answered its question.

## 1. Question and gate

Can the phased update run on aida's GPUs (2 x RTX 5060 Ti, 16 GB, CUDA 13.4) **exactly** as on
the CPU, and fast enough to be worth building out?

- **Correctness gate:** from the same checkpoint, N steps on the GPU give a checkpoint
  **byte-identical** to CPU `PHASED 1` (any `THREADS`). If this fails for a reason that cannot be
  fixed within the spike, record why and stop: an inexact port would need its own validation
  (the CPU `PHASED` validation would not carry over).
- **Speed gate:** molecule-steps per second against CPU `PHASED` with `THREADS 8` on the same
  machine. **Go** (build out the options, logging and batching) if the GPU is >= 3x faster on at
  least one of: (a) the big classic 400x300 world, (b) a batch of small 125x100 worlds, measured as
  total throughput against 10 single-thread CPU runs in parallel. **Stop** below 3x on both.
  Between, report and decide.

Why exactness matters: every check already made on `PHASED` (gates P1-P5, the 2M validation, the
100-seed survival check) then holds for the GPU build without new science runs, and the CPU build
stays a reference that any GPU result can be checked against step by step.

## 2. Why it might pay

The CPU profile (`experiments/perf/`) shows the step is memory-latency bound: ~73% of big-world
time waits on the first touch of each molecule, ~17% executes instructions, ~3% aligns. Little
arithmetic per molecule-step and many scattered reads is what a GPU tolerates well (high memory
bandwidth, tens of thousands of threads to hide latency). `PHASED` already supplies what a GPU
needs: actions in a phase are independent, each has its own random stream, and the merge after
a phase is deterministic.

The main risk is **occupancy**: a phase holds only 1/12 to 1/20 of the cells. A 400x300 world
gives ~6-10k actions per phase, too few to fill a GPU; a 125x100 world far fewer. Hence the
batch measurement (b): many small worlds in one launch, which is also how small-world experiments
are actually run (30-100 seeds). Other risks: divergence in the instruction interpreter, string
traffic, and per-phase launch and merge overhead.

## 3. Scope (spike)

**In:** the classic chemistry under `PHASED 1`: decay (pair rule), the `RATE` turn when off
(always a turn), binding (default rule: `BINDLEN 0`, `BIND_T 0`), every opcode including `$`
search, `?` test (without `QSEARCH`), `=` copy with mutation, `%` cleave, products and their
placement, release and species re-reading, the after-phase merge (slot allocation, removals,
species), `MUTATE`, `MAXLEN`. Logging off except the final checkpoint (species ids must still be
right, as they are written there).

**Out (rejected at load, built later only if the gate says go):** `CELL_ENERGY`/`LYSIS`/`E_STEP`,
`PARASITEFREE`, `STRANDCOPY`/`TRANSLATE`, `DECAY_CHEM`, `DECAY_INDEPENDENT`, `RATE_MIN`/`RATE_MAX`
other than 1, `COMPAT_PARTNER`, `ENCOUNTER_TURN`, `COMPAT_DELETION`, `QSEARCH`, `BINDLEN`,
`BIND_T`, `OFFSPRINGLOG`, `DISTURB`, `DAMAGE`, popdy/copies/snapshot logging, and the binding
cache (a speed device only: results do not depend on it; the spike aligns every attempt and
reports the cost).

## 4. Design

**Crate and toolchain.** A new crate `smol-gpu` in a Cargo workspace with `smol`: host code in
Rust using the existing library for config, checkpoint read (`World::restore`) and write
(`write_checkpoint`); kernels in CUDA C++ (`kernels/*.cu`), compiled to PTX by `nvcc` in
`build.rs` for `sm_120`, loaded with `cudarc` (driver API). Checked on 4 Dec: `cudarc` 0.19 with
features `driver`, `nvrtc`, `cuda-version-from-build-system`, `dynamic-loading` loads PTX from
`nvcc -ptx -arch=sm_120 --fmad=false` and runs it on both cards; a 64-bit integer mixing kernel
matched the CPU on 2^20 values. `nvcc` is in `/usr/local/cuda/bin` (not on aida's default PATH).

**Layout (structure of arrays, on the device).** Per molecule slot: strand bytes in a fixed slot
of `MAXLEN + 1` bytes padded to 2048 (exactly the CPU's logical buffer: zero-filled, gaps
allowed; 116k molecules = 240 MB), C-strlen, x, y, alive/free/bound state, bond (kind, partner,
four pointers with sides, species at bind), dirty flag, species key (below). Per cell: grid entry
and turn marker. The colouring's cell lists as in `phased.rs`.

**One step.** The host draws the step key and the colour order from the world RNG (as
`phased_sweep`), then per colour launches the **act** kernel (one thread per anchor cell of that
colour; the same code paths as `Local::act_free` / `act_pair`, writing events to per-anchor
buffers) and the **merge** kernel (applies the phase's events in cell order: slot allocation from
the free list, removals, product placement; a single thread or a deterministic scan, whichever
is simpler and exact). Kernel launches for a step are captured in a CUDA graph.

**Random numbers.** Xoshiro256++ seeded per action from `mix64(key ^ mix64(cell))`, identical
to the CPU; `next_f64` as on the CPU. All comparisons in the same precision as the CPU code
(`f64` draws cast to `f32` where the CPU casts). Consumer GPUs run `f64` at 1/64 rate, but there
are only a few per action.

**Alignment.** Smith-Waterman with the same `f32` score table, the same order of comparisons
(match, deletion, insertion; strict `>`) and the same row-major best-cell rule. Instead of the
traceback matrix, each cell carries its path's start (i, j) and match count forward along the
predecessor it chose, which gives the same `s1, e1, s2, e2, matches` as the traceback; one row
of state per thread. Compile without floating-point contraction (`--fmad=false`).
`label_prob` uses `pow(f64)`: the device `pow` may differ from glibc in the last bit; this is
expected to vanish in the cast to `f32` (a 1-ulp `f64` difference changes the `f32` result only
near a rounding boundary), and the per-step check below would catch it.

**Species.** On the CPU, species ids are assigned in merge order and stored in molecules and
bonds; ids do not affect the dynamics (the binding cache is speed only). On the device each
sequence is identified by a 128-bit hash of its bytes; every species lookup the CPU would make
(products, released molecules with changed strings) is logged in merge order, and once per
step the host copies the log back and assigns ids exactly as `species_of` does, keeping a key ->
id map. The host converts keys to ids when writing the checkpoint.

**Checking.** A debug mode compares the GPU state with the CPU `PHASED` world after every step
(same checkpoint, `THREADS 1`), reporting the first differing molecule or cell, so a mismatch is
found at the step and action where it starts.

## 5. Measurements

- Correctness: byte-identical checkpoints after 1,000 steps from (a) the big classic world at
  9.8M (`~/smol/runs/big/classic_400x300/checkpoint_9800000.txt.gz`) and (b) at least three small
  classic worlds (validation runs' checkpoints), plus 100k steps of one small world from a fresh
  start.
- Speed, all on aida with nothing else running: molecule-steps/s and steps/s for
  (a) the big classic world (GPU vs CPU `PHASED` at `THREADS` 1 and 8) over 2,000 steps, excluding
  load and checkpoint; (b) a batch of 64 small worlds (GPU, one process) vs the same 64 run as
  10 single-thread CPU processes at a time. Also: share of time in act, merge, alignment and
  host species work; actions per phase; launch overhead.
- If (b) needs batching support in the kernels and it is not ready in time, (b) is reported as a
  single small world and the batch gain estimated from occupancy, clearly marked as an estimate.

## 6. Deliverables

Branch `gpu-spike`: the `smol-gpu` crate, a `smol-gpu run/resume` binary for the supported
options, the per-step check, `experiments/gpu/` with the measurement scripts and results, and a
short section in `docs/findings.md`: correctness result, speed table, go/stop against the gate,
and what building out would take (options, logging, batching, binding cache).

Do not touch running experiments on aida; build in `~/smol-gpu`.
