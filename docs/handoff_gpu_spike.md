# Handoff: GPU spike for the phased update (start here)

Written 4 Dec 2026 at the end of the session that built and validated `PHASED`. The task for the
next session is **`docs/gpu_phased_spike.md`**: read it first; this note gives the context and
the practical knowledge that the spec does not.

## Where things stand

- **`PHASED`/`THREADS` is merged into main** (merge `6f95c6f`) and approved for new runs, with
  the update named in each run's results. The CPU code is `src/world/phased.rs` (a child module of
  `world.rs`, so it sees `World`'s private fields). The default update (`World::sweep`,
  `act_free`, `act_pair` in `world.rs`) is untouched and byte-identical to before.
- **Validation is done** (`docs/findings.md` §40; `experiments/phased/`): gates P1-P5 pass from
  the committed `gates.sh`; the 2M comparison with the Part B base arm found no detectable
  difference; early survival on 100 seeds per arm found none (67/100 vs 59/100, Fisher p = 0.31;
  the 70 independent seeds 50 vs 51). Speed on 400x300: 344 steps/s with `THREADS 8` vs 67 for
  the default (~5x).
- **Deployed:** aida's `~/smol-src` is main `247245a` (verified byte-identical to the previous
  binary with PHASED off; `smol.prev` is the build the B1 big worlds ran on). `~/smol-phased` is
  the old phased branch build; don't use it for new work.
- **The CPU transplant timing experiment** (`experiments/phased/PLAN_transplant.md`) was stopped
  before its arms ran, by decision, in favour of this spike. Its trimmed community copies are in
  `~/smol/runs/phased/tp/src/` (each community's 2.5M checkpoint plus a species list cut to the
  checkpoint's species: useful small-world test inputs).
- **Unpushed local commits on main:** `de1d48e` (transplant plan note) and `1f123bd` (the spike
  spec). Ask before pushing; the user has authorised specific pushes so far, not standing ones.
- **`docs/claim_update.md`** (the user's spec for a two-pass `CLAIM` update) is deliberately
  deferred until this spike answers its question.

## The spike in one paragraph

Port the classic chemistry under `PHASED` to CUDA on aida's two RTX 5060 Ti cards, **bit-exact**
with CPU `PHASED` (so all of the validation above carries over), then measure. Go/stop gate:
>= 3x over CPU `PHASED` `THREADS 8` on the 400x300 world, or on a batch of 64 small worlds vs 10
single-thread CPU runs. Do the correctness half first: layout, act kernel, merge, and the
per-step comparison with the CPU world. Work on branch `gpu-spike`.

## What the code does, for porting (read these in this order)

1. `src/world/phased.rs`: the whole phased step. `Colouring` (3x3-block colours, extra values
   for the leftover rows/columns), `World::phased_sweep` (per step: one `rng.next_u64()` key,
   then a Fisher-Yates permutation of the colours from the world RNG, then per colour: run the
   chunks, then `commit` each chunk in order), `Local::run` (per anchor cell: skip empty, skip
   if `turn[c] >= now`, skip passives; seed the action's `Xoshiro` from
   `mix64(key ^ mix64(cell))`; `act_free` or `act_pair`), the event types (`Ev::Product`,
   `Species`, `Removed`, `Energy`, `Line`) and `World::commit`, which applies them in cell order
   (species via `species_of_keyed`, `add` pops `free_slots`, `Removed` pushes it; this
   interleaved push/pop order is what fixes slot indices, so the GPU merge must reproduce it).
2. `src/reaction.rs`: `exec_step` (the opcode interpreter), `copy` (mutation draws),
   `cleave`, `Strand` (logically a zero-filled `maxl + 1` byte buffer; only the written prefix is
   stored; `len` is C strlen; `put` handles growth and joining across gaps), `Pointers`.
3. `src/align.rs`: the Smith-Waterman (`Aligner::align`: `f32`, comparisons in the order match,
   del, ins with strict `>`, row-major best cell on strict `>`, traceback by the `t` matrix),
   `bind_prob_rule`, `search_prob`, `label_prob` (uses `f64::powf`).
4. `src/rng.rs`: `Xoshiro` (splitmix64 seeding, xoshiro256++, `next_f64` =
   `(x >> 11) * 2^-53`, `below(n)`).
5. `src/world.rs`: `World::add`, `remove`, `species_of_keyed`, `seq_key` (SipHash via
   `DefaultHasher`; the GPU should use its own 128-bit hash and let the host map hash -> id, as
   the spec says), `neighbours_into` (Moore neighbourhood order: dy outer, dx inner, each
   -1, 0, 1), `World::restore` (now validates the restored state; reuse it to load inputs),
   `output::write_checkpoint` (reuse it to write the GPU result for comparison).

Things that are easy to get wrong:
- Seeds placed at the start have had step 1's turn (`add` sets `acted = step + 1`;
  `sync_turns` copies that into the per-cell `turn`). A resumed world has every turn at 0.
- Products: placed into a **random empty neighbour of the active** using the action's stream,
  reserved immediately (grid value `RESERVED`), materialised in the merge with
  `turn = now`. A product with no room is still looked up as a species (and logged) but not
  placed.
- Pair decay: one roll for the pair (`roll_decay_of(act, Some(pas))`); both die.
- `act_free` candidates: free neighbours whose `turn < now`; partner `cand[rng.below(n)]`;
  bind roll `next_f64() as f32 < p`; the active is whichever alignment starts later
  (`s1 >= s2` -> the initiator is active).
- The binding cache is speed only; the spike may align every attempt.
- Strings: raw lengths reach MAXLEN 2000 (evolved small communities: median raw length 281;
  big classic: median 65, max 2000), so use a full `maxl + 1` slot per molecule.

## Test inputs and CPU references

- Big classic world: `~/smol/runs/big/classic_400x300/checkpoint_9800000.txt.gz` (116k
  molecules, classic chemistry; config inside the checkpoint). Copy it; never resume in place.
- Small classic worlds: `~/smol/runs/phased/val/s*/checkpoint_*.txt.gz` (PHASED runs of
  `designs/base.conf`, checkpoints every 100k to 2M), and `~/smol/runs/phased/tp/src/*/`.
- CPU reference for any input: `smol resume CKPT --nsteps S --set PHASED=1 --set THREADS=1`
  (output is identical for any `THREADS`). `--set` appends config lines, later lines win, and
  they are recorded in later checkpoints. Resume reads `species.tsv(.gz)` from the run directory
  for known ids; without it, ids of existing sequences are re-assigned (labels only).
- Timing method (`experiments/phased/p5_speed.sh`): subtract a 0-step resume (load + final
  checkpoint) from the timed run. P5 results to beat: `experiments/phased/p5_speed.tsv`.

## aida practicalities

- Hardware: 12 threads (Ryzen 5 5600, 6 cores), 2 x RTX 5060 Ti 16 GB (sm_120), CUDA 13.4.
  `nvcc` is in `/usr/local/cuda/bin` (not on PATH). Toolchain check passed (spec §4):
  `cudarc` 0.19 with features `driver`, `nvrtc`, `cuda-version-from-build-system`,
  `dynamic-loading`; `nvcc -ptx -arch=sm_120 --fmad=false`; `ctx.load_module(Ptx::from_file)`,
  `stream.memcpy_stod`, `stream.clone_dtoh`, `stream.launch_builder(&f).arg(..)` then
  `unsafe { b.launch(LaunchConfig::for_num_elems(n)) }`.
- Build in `~/smol-gpu` (a separate checkout; the spec says so). Deploy by
  `git archive <branch> | ssh aida 'cd ~/smol-gpu && tar -x'`, then
  `find src -name "*.rs" -exec touch {} +` (tar keeps old mtimes, so cargo skips rebuilding)
  and `~/.cargo/bin/cargo build --release`. The tree has a `src/world/` subdirectory and the
  workspace will add a crate: archive the whole tree, not just `src`.
- Tool calls time out at ~60 s (ssh at whatever `timeout` you give). Launch anything long with
  `setsid nohup ... > log 2>&1 < /dev/null &` and poll, and don't chain sleeps.
- **Never `pkill -f` with a pattern that appears in your own ssh command line**: it kills the
  session. Kill by PID (`pgrep -f '^/full/path/to/binary'`, then `kill PID`).
- `~/smenv/bin/python` has scipy, numpy and PIL.
- Before starting long runs, check `ps` for other people's runs (`~/smol-src` binary) and leave
  them alone.

## Working conventions the user expects

- A spec or plan is fixed and committed **before** runs; deviations are recorded as such.
- Gates are scripted and fail loudly: check child exit statuses, require complete outputs on
  both sides of a comparison, never let two failed runs compare equal (the code reviews of
  `gates.sh` were strict about this).
- Report numbers faithfully, including failures and stopped work; say "no detectable
  difference" rather than "equivalent".
- Commit with the attribution line from the session's system reminder; push only when asked.
- Results go in `docs/findings.md` (a numbered section) and `experiments/<topic>/`.
