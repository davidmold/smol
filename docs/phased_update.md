# Spec: phased grid update (`PHASED`), CPU, multi-threaded

Status: spec for implementation (3 Dec). Branch: `phased` (merge to main only after the
validation in section 7 passes). Background: `experiments/perf/README.md` (where the time goes),
the conversation notes in `docs/part_b.md` (GPU discussion), and the B1 gates in
`experiments/part_b/B1_PLAN.md` (the template for the gates below).

## 1. Purpose

Today `World::step` visits every live molecule in a fresh random order (Fisher-Yates over
`order`), one at a time, each seeing every change made earlier in the step. That order is
inherently sequential, so a big world uses one core, and it is memory-latency bound
(a 400x300 world runs ~2.7x slower per molecule than a 125x100 one; see `experiments/perf`).

`PHASED 1` replaces the single random sweep with a sequence of **phases**. In each phase, only
molecules on cells of one **colour** act, and colours are chosen so that no two molecules acting
in the same phase can touch the same cell or molecule. Molecules within a phase are then
independent, so a phase can be split across threads.

Two goals, in this order:
1. **Scientific check:** does the phased update reproduce the behaviour of the current update
   (section 7)? If not, the work stops here and the result is recorded.
2. **Speed:** multi-threaded big worlds on aida's 12 cores now, and a CPU reference
   implementation for a later GPU port (a separate crate, out of scope here).

Non-goals: no GPU code; no change to the chemistry (`reaction.rs`), the binding rule, decay,
energy accounting, output formats or checkpoint format beyond one new config key.

## 2. Semantics of a phased step

With `PHASED 1`, one step is:

1. Everything that currently happens before the sweep, unchanged and sequential
   (`energy_influx`, disturbance).
2. Draw a random permutation of the colours from the world RNG.
3. For each colour in that order (one **phase**): every live molecule whose **anchor cell** has
   that colour and that has not yet acted this step (`acted[idx] < now`) acts, exactly as now
   (`act_free` or `act_pair`). Order within a phase must not affect the result (section 4).
4. Everything that currently happens after the sweep, unchanged and sequential (`apply_damage`).

**Anchor cell.** A free molecule is anchored on its own cell. A **bound pair acts only from its
active member's cell**: when the passive member's colour comes up, it is skipped. (Today a pair
acts when either member is drawn first; both rules give one action per pair per step. Record
this as a deliberate difference.) Products keep the existing rule `acted = step + 1`, so they
never act in the step they are made, whatever phase they are placed in.

## 3. Colouring

**Footprint.** Every cell and molecule an action reads or writes must lie within Chebyshev
radius `r` of its anchor. For the supported options (section 5) the implementer must confirm
`r = 1` by reading the code:
- `act_free`: reads its 8 neighbours, may bind one (writes that molecule's bond, `acted`);
  decay removes itself.
- `act_pair` (one-sided): touches the active and passive molecules (passive is within 1 of the
  active); products are placed by `place_product(.., near = act, ..)` into empty neighbours of
  the active; `CELL_ENERGY` takes from the executing molecule's tank and **its** cell
  (`pay`), lysis and `E_RETURN` return energy to the cell of the molecule concerned.

If any supported path touches a cell farther than `r` from the anchor, increase `r` for that
option (and the colour count) rather than special-casing it.

**Colours.** Two anchors may share a colour only if their footprints cannot overlap: toroidal
Chebyshev distance >= `s = 2r + 1` (3 for `r = 1`). The grid is a torus whose sides need not be
multiples of `s` (the standard 125x100 is not), so colour each axis separately:
- `cx(x) = x mod s` for `x < s * floor(GX / s)`; the remaining `GX mod s` columns each get their
  own extra value `s, s+1, ...`; the same for `cy(y)` with `GY`;
- `colour = cx * ny + cy`, where `nx`, `ny` are the number of distinct values per axis.
(125x100, `s = 3`: 5 x 4 = 20 colours; 400x300: 2 x 3... i.e. `nx = 4` (400 = 133*3 + 1),
`ny = 3` (300 = 100*3): 12 colours.) Add a unit test that, for several grid sizes including
125x100, 400x300, 3x3 and 7x5, any two distinct cells of the same colour are at toroidal
Chebyshev distance >= `s`.

## 4. Determinism and shared state

**Requirement:** for a given config, seed and binary, `PHASED 1` output must be **byte-identical
for any number of threads**, including 1. Everything below follows from that.

**Random numbers.** The world RNG is used only for sequential work (colour permutation, steps
1 and 4). Each action inside a phase draws from its own stream, seeded deterministically from
`(RANDSEED, step, anchor cell)`, e.g. SplitMix64 of a mix of the three feeding a `Xoshiro`, so
the draws do not depend on which thread runs the action or in what order. Every RNG use reachable
from `act_free` / `act_pair` (`roll_decay*`, `rate_turn`, partner choice, `exec_step` mutation and
label search, `place_product` choice of cell, `PFPROB`) must use the action's stream.

**State shared across actions.** Audit every `&mut self` field touched inside an action. Expected
list (confirm and complete it):
- **Grid, `slot`, `acted`, `mols[idx]` contents:** writes stay inside the action's footprint, so
  no two actions in a phase touch the same entries. Safe to write directly from threads, but
  Rust will need either index-partitioned access or `unsafe` with a documented invariant; prefer
  a small, well-commented unsafe core over restructuring `World`.
- **Molecule allocation (`add`, `free_slots`, `mols.push`):** not thread-safe. Products and
  removals inside a phase are recorded per action; the target **cell** is reserved in the grid
  immediately (it is inside the footprint), and the molecule is materialised after the phase,
  processing actions in anchor-cell order, so slot indices are deterministic.
- **Species registry (`species_of`, `next_species`, species map) and `Observer` calls
  (`new_species`, `product`, logs):** collect per action and apply after the phase in anchor-cell
  order, so species ids and log lines are deterministic and identical across thread counts.
  Within one action, a product's species id is needed only for logging and for the `Mol`, both of
  which happen at materialisation; check nothing else reads it mid-phase.
- **`bind_cache`:** values depend only on the two species' sequences, so it can be read
  concurrently and new entries inserted after the phase (or kept per thread). It must not change
  results, only speed.
- **Scratch buffers (`al`, `comp`, `label`, `other`, `products`, nascent strands):** per thread.
- **`stats`, `e_stats`, per-species energy maps:** per thread, summed after the phase. Floating-
  point sums must be done in a fixed order (e.g. per action, merged in anchor-cell order) so
  `energy.tsv` is identical across thread counts.
- **Tracing (`TRACESEQ`):** may be unsupported under `PHASED 1` (reject in config).

**Threads.** New config key `THREADS N` (default 1; 0 = all cores). Use `std::thread::scope` or
`rayon` (a new dependency is acceptable). A phase is split into contiguous chunks of its anchor
list. Phases with few anchors may run single-threaded.

## 5. Supported options (v1)

`PHASED 1` must work with: classic chemistry, `CELL_ENERGY`, `LYSIS 0/1/2`, `E_STEP`,
`DECAY_INDEPENDENT`, `PARASITEFREE 1/2` with `PFPROB`, `COMPAT_PARTNER`, `ENCOUNTER_TURN`,
`COMPAT_DELETION`, `RATE` fields if they stay within the footprint, `SPECIESFORGET`, all logs and
checkpoints.

Reject with a clear config error (as `CELL_ENERGY` does today for its unsupported combinations):
`TWOSIDED` (products near the passive member widen the footprint to `r = 2`; can be added later
with `s = 5`), `DISPLACE`, `VERTICAL`, `DEPTH > 1`, `TRACESEQ`, `DAMAGE` only if its loop cannot
stay sequential, and `STRANDCOPY` / `TRANSLATE` unless the audit shows they stay within `r = 1`.

`PHASED 0` (default) must take exactly the current code path.

## 6. Gates (all scripted, results committed under `experiments/phased/`)

- **P1, unchanged default:** `PHASED 0` output byte-identical to the current main binary (popdy,
  species, copies, energy logs and checkpoints minus nothing) for `designs/base.conf` 100k steps
  one-sided, a B1 config (`CELL_ENERGY 1`, `LYSIS 2`, `E_INFLUX 0.015`) 100k steps, and a
  `PARASITEFREE 2` config. Template: `experiments/part_b/b1_gates123.sh`.
- **P2, thread invariance:** `PHASED 1` with `THREADS 1, 2, 4, 8` byte-identical, same three
  configs, 100k steps.
- **P3, resume:** `PHASED 1` run to 100k in one go vs 50k + resume to 100k: byte-identical.
- **P4, invariants (unit tests):** colouring property (section 3); no molecule acts twice in a
  step; every live bound pair acts at most once; the B1 energy ledger closes every step under
  `PHASED 1` (reuse `mod energy_tests`).
- **P5, speed (report, not pass/fail):** steps/s for 2,000 steps resumed from the big classic
  world (`~/smol/runs/big/classic_400x300/checkpoint_9800000.txt.gz`) and from `big_b1` at 8.1M
  (copies, in a scratch directory; never resume into the original run directories), at
  `PHASED 0` and at `PHASED 1` with `THREADS 1, 2, 4, 8`.

## 7. Scientific validation (fixed before any run; record in `experiments/phased/PLAN.md`)

**Comparison:** `PHASED 1` against the existing Part B Stage 1 **base** arm, which is the current
update with the same binary lineage: `designs/base.conf` (125x100, 121 seeds, `DECAY 0.0005`,
`MUTATE 0.0002`), 30 seeds `RANDSEED 18018, 19019, ... 47047`, 2M steps, runs in
`~/smol/runs/partb/b1/base/`. New: the same 30 seeds with `PHASED 1` (any `THREADS`), same
logging keys (`SPECIESFORGET 1`, `OFFSPRINGLOG 1`, `GZIPLOGS 1`, `COPYEVERY 1000`,
`CKPTEVERY 100000`, `CKPTKEEPEVERY 500000`). About half a day on aida.

**Measures** (existing tools in brackets), each compared between arms:
1. survival to 2M (Fisher exact);
2. median molecule length at 0.5M, 1M and 2M, survivors (Mann-Whitney) [`experiments/part_b/medlen.py`];
3. population size at 1M and 2M, survivors (Mann-Whitney);
4. parasitic and mutual shares at 1M and 2M (Mann-Whitney) [`tools/assay.py`];
5. runs in which a self-scanning top replicator appears by 2M (Fisher) [`experiments/parasites/scanpath.py` logic];
6. QNN over 0.1-2M (Mann-Whitney) [`experiments/part_b/b1_qnn.py`].

**Rule:** Holm correction across all comparisons. "Reproduces the current behaviour" if no
comparison differs at adjusted p < 0.05 **and** the survival difference is within 25 percentage
points. Report it as "no detectable difference at this sample size", not as equivalence. Also
look at grid snapshots at 0.2M, 1M and 2M from three seeds per arm for the spatial patterns
(replicator waves with parasites at their trailing edge, as in the 2021 paper's figure 3), and
describe any visible difference.

**If it fails:** record the differences in `docs/findings.md` and stop; do not tune the
phased update to match.

## 8. Deliverables

- Code on branch `phased`: `PHASED`, `THREADS` keys (documented in `docs/switches.md`), the
  phased step, config rejections, unit tests.
- `experiments/phased/`: gate scripts and outputs (P1-P5), `PLAN.md` (section 7, copied before
  the runs), run script, summary script, results file.
- A short section in `docs/findings.md`: gates, speed table, validation verdict.
- Do not touch running experiments on aida: build in a separate checkout (e.g. `~/smol-phased`),
  never rebuild `~/smol-src/target/release/smol` while the big B1 worlds use it, and write runs
  under `~/smol/runs/phased/`.
