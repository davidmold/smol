# Handoff: GPU build-out, stage 1 (done 4 Dec; for stage 2 see docs/handoff_gpu_stage2.md)

Written 4 Dec 2026 at the end of the GPU spike session. The task for the next session is **stage 1
of `docs/gpu_buildout.md`** (classic chemistry, full output parity with `smol`). Read that spec
first; this note gives the state of things and what the spike taught.

## Where things stand

- **Spike done** (`docs/gpu_phased_spike.md`, findings section 41, branch `gpu-spike`, pushed).
  `smol-gpu` is bit-exact with CPU `PHASED` (gates G0-G4 in `experiments/gpu/correct.sh`, all
  pass). Speed: big classic world 1381 steps/s (3.18x CPU THREADS 8); batch of 64 long-string
  small worlds 1.84x 10 CPU processes. Results on aida in `~/gpuruns/formal2/`.
- **CLAIM is shelved** (user's decision, 4 Dec): not an order of magnitude, and it costs exactness.
- **Branch for the build-out:** `gpu`, from `gpu-spike`. `gpu-spike` is not merged into main;
  ask before merging anything.

## The code (read in this order)

1. `smol-gpu/src/main.rs`: inputs (`load`, species from species.tsv like `smol`), `supported`
   (the rejected options), `colouring` (copy of phased.rs's), `image`/`Dev::new` (device layout),
   the step loop (host draws the step key and colour order from each world's RNG, one batch of
   `--drain` steps at a time), `Dev::drain` (species stream -> ids, as `species_of_keyed`),
   `Dev::texts` (checkpoint text from device state; the final file goes text -> `World::restore`
   -> `write_checkpoint`), `--check` (CPU world stepped alongside, `checkpoint_text` compared).
2. `smol-gpu/kernels/phased.cu`: layout comment at the top; `Act` (act_free / act_pair /
   exec_step / copy / cleave / place_product, mirroring phased.rs and reaction.rs line by line);
   alignment (`align` serial, `coop_align` warp, `block_align` block, all the same arithmetic);
   the binding cache (`bc_get/bc_put`, keyed by per-cell sequence keys `skey`); `act_kernel`
   (probe, then warp replay or queue), `align_kernel` / `replay_kernel` (queue mode);
   `merge_kernel` (once per step: sort each phase's anchors, scan, species stream, free list).
3. `src/output.rs`: `checkpoint_text` (split out of `write_checkpoint` on this branch) and the
   `Output` observer: what stage 1 must reproduce, in what order.

## Things that are easy to get wrong (learned in the spike)

- Species ids never affect dynamics, but slot labels and the free list must follow the CPU's
  stack order exactly (Removed pushes, placed product pops, in phase then anchor order).
- A molecule's species handle may point into the stream (bit 31): resolve before any output.
- A product longer than MAXLEN: species of the whole piece, strand truncated (findings 41).
- Restored molecules have `dirty = 1` (`Strand::from_raw`); a bound one is rehashed on release.
- `kin` needs resolved ids (a restored molecule and a new product can share a sequence, not an id).
- Validation-run configs carry `SPECIESFORGET 1`/`OFFSPRINGLOG 1`: the spike ran them with `--set
  ...=0` on both sides; stage 1 implements SPECIESFORGET, OFFSPRINGLOG is stage 2.
- Comparing a THREADS 1 CPU checkpoint with a THREADS 8 one: the config block differs (THREADS line).
- Fresh starts of `designs/base.conf`: seeds 8008 and 18018 die out before 100k under PHASED;
  20020 survives (use it for 100k parity tests).

## aida practicalities

- Build in `~/smol-gpu`: `git archive <branch> | ssh aida 'cd ~/smol-gpu && tar -x'`, then touch
  `*.rs` and `smol-gpu/kernels/*.cu`, then `PATH=/usr/local/cuda/bin:$PATH ~/.cargo/bin/cargo
  build --release --workspace`. A plain `cargo build` builds only `smol` (the root package).
- `cudarc` needs CUDA to build, so `smol-gpu` cannot be built or type-checked on WSL; build and
  test on aida.
- `nsys` works on aida; `ncu` does not (no GPU performance-counter permission).
- `SMOL_GPU_PTX=file` loads other kernels (the `-DNOALIGN` timing build lives behind `#ifdef`).
- Every change: `smol-gpu resume ... --check` on a couple of small worlds first, then the gates.
- Tool calls time out at about 60 s: launch long work with `setsid nohup ... &` and poll; never
  `pkill -f` a pattern in your own ssh command line.

## Working conventions

Spec fixed and committed before runs; deviations recorded; gates scripted and fail loudly
(exit statuses, complete outputs on both sides); numbers reported faithfully, "no detectable
difference" rather than "equivalent"; commit with the attribution line; push only when asked.
