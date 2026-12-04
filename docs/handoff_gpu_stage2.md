# Handoff: GPU build-out, stage 2 (done)

**Done 4 Dec 2026** (findings section 46): all gates B0-B4 pass, B5 in `speed_b5.tsv`. Decision 1
went to the user: sequential sums in the CPU's order, done on the host from ordered GPU logs.
Decision 2: EDelta has its own buffer (`ED`). The note below is kept as written.

Written 4 Dec 2026 at the end of the stage 1 session. The task for the next session is **stage 2 of
`docs/gpu_buildout.md`** (section 4: the Part B B1 chemistry and OFFSPRINGLOG, gate B4). Read
that spec, then this note. Supersedes `docs/handoff_gpu_buildout.md` (stage 1, done).

## Where things stand

- **Branch `gpu`** (local and on aida; **not pushed, not merged: ask before either**). Commits
  since `gpu-spike`: stage 1 (d3b0e57), the C++ speed baseline (findings 43), review follow-up
  (b6663fe GPU, 6672a61 CPU Mol shrink, findings 44), branch-free alignment (e422248, findings 45).
- **Stage 1 done:** smol-gpu writes every file smol writes under `PHASED 1` (classic chemistry),
  byte-identical, including SPECIESFORGET and GZIPLOGS; gates B0-B3 pass
  (`experiments/gpu/buildout.sh`, results `buildout_results.txt`).
- **Speed (B5, `speed_b5.tsv`):** big classic world with its logging 2,404 steps/s (spike 1,322;
  CPU PHASED THREADS 8 576); batch of 64 small worlds 171M molecule-steps/s; both cards at once,
  no slowdown. The user is content with the speed; stage 2 must not lose much of it.
- CPU smol on the branch is output-identical to main (B0, `experiments/perf/cpu_equiv.sh` over
  B1 configs too), and faster on big worlds (Mol 272 -> 176 bytes).

## The stage 2 code to mirror (CPU, `src/world/phased.rs` unless noted)

`EDelta` (l.123) and `apply` (l.147): per-action energy flows, applied in commit order;
`add_cell_energy` / `add_mol_energy` (l.754/761); `energy_pre` / `pay` / `energy_post`
(l.774-807: E_STEP and copy charges, stalls); `lyse` (l.825, LYSIS 1/2 with `orig`);
`dissolve_lost` (l.857); `place_product`'s OFFSPRINGLOG credit (l.~525) and `record_death`
(world.rs l.582); `energy_influx` (world.rs l.1354: influx, 4-neighbour diffusion, the E_MAX
cap); `total_energy` (world.rs l.1515); `output::energy_log`, `flush_lives` and their order in
`src/bin/smol.rs` (l.133-167). The checkpoint gains `e=` (tank bits), `o=` (orig) and an ENERGY
block (output.rs `write_checkpoint_text`).

## Decisions to put to the user before building (not to settle in code)

1. **Energy sums must be bit-exact to keep energy.tsv identical.** `energy_influx`'s `added` and
   diffusion `over` (and the `EDelta` sums in commit order) only feed `e_stats` -> energy.tsv,
   never the dynamics (checked 4 Dec). But energy.tsv is a gated output, and the CPU adds those
   f64s sequentially (cell order, then event order). A tree reduction gives different bits and
   would occasionally change a printed digit (energy.tsv prints `{:.6}`). Options:
   (a) a sequential sum on one GPU thread per world: exact, but ~120k dependent f64 adds per
   step for the big world (consumer Blackwell has 1/64-rate FP64; roughly 1-3 ms, several times
   today's 0.4 ms step);
   (b) change the CPU to a fixed blocked order that the GPU can reproduce in parallel: exact
   parity, but changes CPU energy.tsv output vs main (B0 for B1 configs), a deliberate,
   documented output change;
   (c) compare energy.tsv to a tolerance in B4: breaks "every file byte-identical".
   The per-cell energy values themselves (influx min/max, the stencil `up + dn + l + r` in that
   order, the cap) are per cell and parallel-exact with `--fmad=false`.
2. **`Ev` holds at most 3 events** (`kind[3]`): exact for classic, but B1 adds an energy delta
   per executing pair (and lysis events): widen it or give EDelta its own buffer.

## Already done for stage 2

- **The merge orders anchors from a per-phase bitmask** (no O(n^2) sort): with an energy event
  for most pair actions (~5,000 per phase in the big world) the old sort would have blown up.
- The bond record has room: Cell is 64 bytes with 12 spare (`pad2[3]`); `orig` is u32 on the
  CPU now.

## Things learned that apply

- **Measure before restructuring GPU code**: look at the SASS (`cuobjdump -sass`) and time the
  pieces. Both the review's barrier hypothesis and mine (memory latency) were wrong about the
  alignment; branches in the DP cell were the cost (findings 45).
  `smol-gpu bench-align LA LB` times each alignment version and checks it against the CPU.
- Exactness tools, fastest first: `bench-align` (alignments), `--check` (whole state every step;
  extend it to compare energy and the energy ledger), correct.sh G4 / `ONLY=b3 buildout.sh`,
  then the full `buildout.sh` (~30 min). Add B4 to `buildout.sh` as the spec says (big_b1 from
  its latest checkpoint for 20k; a fresh B1 small world, seed 21021, to 100k; energy.tsv,
  energy_sp.tsv, lives.tsv included).
- Deferred outputs: each batch's outputs are written while the GPU runs the next batch; anything
  that must happen before the next batch (SPECIESFORGET, the device species table) goes in
  `prepare`, not `outputs` (a hazard found the hard way, findings 44).
- B1 configs on the CPU take `OFFSPRINGLOG 1` and `SPECIESFORGET 1`; resume caveat for both in
  findings 40.

## aida practicalities

- Build in `~/smol-gpu`: tar the sources over (`src smol-gpu/src smol-gpu/kernels experiments`),
  touch the `.rs` and `.cu` files, then `PATH=/usr/local/cuda/bin:$PATH ~/.cargo/bin/cargo build
  --release --workspace`. Cannot build on WSL (cudarc needs CUDA).
- **Never rebuild while gates are running there**: they use that binary (one run was lost to
  this, findings 44).
- References: `~/smol-mainref` (main, for B0), `~/smol-gpuspike` (the spike, for speed).
- Time threaded CPU code only on aida (WSL threading makes PHASED timings meaningless).
- Tool calls time out at about 60 s: launch long work with `setsid nohup ... &` and poll with a
  monitor; stop runs by pid or process group, never `pkill -f` a pattern in your own command.

## Working conventions

Spec fixed and committed before runs; deviations recorded; gates scripted and fail loudly;
numbers reported faithfully ("no detectable difference", not "equivalent"); commit with the
attribution line; push only when asked.
