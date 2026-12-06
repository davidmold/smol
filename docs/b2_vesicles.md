# Spec: Part B candidate B2a, compartments (`VESICLES`), classic chemistry

Status: spec for implementation (5 Dec). Branch: `b2`, from main. Builds on `docs/part_b.md`
(candidate B2, class F8) and reuses what `PHASED` built for deterministic parallel work
(`src/world/phased.rs`: per-unit random streams, per-thread buffers, deferred materialisation and
merging in a fixed order). Scope: **B2a only** (pure compartments, constant vesicle death), with the
**classic chemistry** only. B2b, `STRANDCOPY` and gene-and-machine seeds come later, if at all.

## 1. Question

Does compartmentalisation (molecules living in small dividing bags, so a lineage inherits its
local community and a bag dies as a unit) let Stringmol evolve a functional class it does not
evolve on the open grid? The class named in advance is **F8, a non-copying helper**, in the form
the York group's own theory predicts (Takeuchi, Hogeweg & Koonin 2011: compartments favour a
division of labour between template and catalyst molecules): a species that is copied but does not
copy, maintained inside bags with copiers, whose removal lowers the bags' division or survival.
Also measured: whether compartments purge parasites (the stochastic corrector, Szathmáry & Demeter
1987).

## 2. The model (`VESICLES 1`)

**Vesicle grid.** A toroidal grid of `VGRIDX x VGRIDY` slots (default 20 x 20), each empty or
holding one vesicle: a well-mixed bag of at most `V_CAP` molecules (default 40). The molecule grid
(`GRIDX`, `GRIDY`) is not used; molecules belong to a vesicle, not a cell.

**Inside a vesicle, every step,** with the chemistry and per-molecule rules of `smol` unchanged:
- The vesicle's molecules act once each, in a random order (the vesicle's own stream).
- **Partner choice:** a free molecule picks a partner uniformly at random among the *other free
  molecules in the same vesicle that have not acted this step* (the open grid's rule with "free
  neighbours" replaced by "free molecules in the bag"; `ENCOUNTER_TURN` off as by default). The
  binding cache, binding probability and the active/passive choice are unchanged.
- **Products** go into the same vesicle if it holds fewer than `V_CAP` molecules; otherwise the
  product is lost, exactly as a product with no empty neighbour cell is lost now (logged with
  `placed = false`).
- **Molecule decay** as now (`DECAY`, one roll per pair for bound pairs).

**After the reaction phase, each step** (every random draw here comes from the vesicle's own
stream for this step, section 3, never from a shared sequence, so the GPU can do the same):
1. **Vesicle death:** each occupied vesicle is cleared, all molecules removed, with probability
   `V_DECAY` (default 0.0002).
2. **Division:** every vesicle holding `V_CAP` molecules (after deaths) divides. Divisions run in
   **colour phases**, as `PHASED` does for cells: the vesicle grid is coloured with the
   `axis_colours` rule at spacing 3, so two same-coloured vesicles never share a Moore neighbour;
   the colours are visited in a random order (one world-RNG draw per step), and the dividing
   vesicles of one colour divide independently (in parallel if wanted), against the state left by
   earlier colours. A dividing vesicle: all its bonds are broken first, as an interrupted reaction
   is now (`release`, nascent strands handled as `release` does). Each molecule goes to daughter A
   (stays in the slot) or daughter B with probability 0.5 each. Daughter B goes to a random empty
   Moore-neighbour slot, or, if none is empty, replaces a random Moore-neighbour vesicle (whose
   molecules are removed). An empty daughter is not placed; if A is empty the slot becomes empty.
   A vesicle that was overwritten or emptied earlier in the step does not divide.
3. **Shuffle (control only):** if `V_SHUFFLE N` > 0, every N steps all bonds are broken and all
   molecules are reassigned uniformly at random among the occupied vesicles, each keeping its
   current count (a random permutation of molecules over the same vesicle sizes). This keeps
   compartments, sizes and division, and destroys inheritance of the community.

**Seeding:** the seed replicator of `designs/base.conf`, `V_SEED_N` copies (default 20) in each of
the `V_SEED` vesicles (default 9, a 3 x 3 block at the centre of the vesicle grid). All other slots
start empty.

**Config keys:** `VESICLES`, `VGRIDX`, `VGRIDY`, `V_CAP`, `V_DECAY`, `V_SHUFFLE`, `V_SEED`,
`V_SEED_N`, `THREADS`. Rejected with `VESICLES 1`: `CELL_ENERGY`, `PHASED`, `STRANDCOPY`,
`TRANSLATE`, `TWOSIDED`, `DISPLACE`, `VERTICAL`, `DEPTH > 1`, `PARASITEFREE`, `COMPAT_PARTNER`,
`ENCOUNTER_TURN`, `RATE_*`, `DAMAGE`, `DISTURB_EVERY > 0`, `TRACESEQ`. `VESICLES 0` (default) must take exactly
the current code path.

## 3. Determinism and threads (and the GPU)

Every random draw of the step comes from **per-vesicle streams** seeded from one world-RNG draw
per step and the vesicle index (as `PHASED` seeds per anchor cell), with separate streams (or a
fixed sub-stream offset) for the reaction phase, death and division, so the result does not
depend on the order in which vesicles are processed. The only world-RNG draws in a step are the
per-step seed and the colour order for divisions; the shuffle uses the world RNG (it is rare and
can run on the host). Shared state (molecule allocation, species registry, logs, counters,
binding cache) is handled as in `PHASED`: recorded per vesicle and merged after each phase in
vesicle-index order. **Requirement:** output byte-identical for any `THREADS`.

These rules are chosen so that a GPU version can reproduce the CPU output exactly (section 7):
the CPU build is the reference implementation, and nothing in it may depend on a sequential
order the GPU cannot reproduce cheaply.

## 4. Outputs

All existing outputs unchanged in format (popdy001.dat, species.tsv, copies.tsv, lives.tsv with
OFFSPRINGLOG, checkpoints, GZIPLOGS, SPECIESFORGET, the progress line). In addition:
- **`vesicles.tsv`** every `COPYEVERY` steps: step, occupied vesicles, molecules, divisions,
  random deaths, overwrites (daughters replacing a neighbour), products lost to a full vesicle,
  shuffles; then the mean, median and maximum molecules per occupied vesicle.
- **`vesmembers.tsv.gz`** at every checkpoint step: one line per occupied vesicle: step, vesicle
  index, x, y, and its molecules' species ids. (This is what the census and the knockouts read.)
- **Checkpoints** carry each molecule's vesicle and the vesicle grid, so resume is exact.
- `grid.snap` / the live view: one pixel per vesicle, coloured by its commonest species (cell
  value as now), so the viewer works; detail is optional.

## 5. Stage 0 gates (scripted under `experiments/b2/`, results committed)

- **V0, default unchanged:** `VESICLES 0` byte-identical to main for `designs/base.conf` 100k,
  a B1 config and `PHASED 1` (templates: `experiments/phased/gates.sh`).
- **V1, thread invariance:** `VESICLES 1`, THREADS 1, 2, 4, 8, 100k steps: byte-identical,
  including `vesicles.tsv` and `vesmembers.tsv.gz`; with and without `V_SHUFFLE`.
- **V2, resume:** 50k + resume to 100k identical to a straight run (without SPECIESFORGET and
  OFFSPRINGLOG, findings 40), with and without `V_SHUFFLE`.
- **V3, invariants (unit tests):** no vesicle ever exceeds `V_CAP`; every bind is within one
  vesicle; division conserves molecules (apart from an overwritten neighbour's); no bond survives a
  division or shuffle; a shuffle preserves every vesicle's count and the multiset of molecules.
- **V4, calibration** (10 seeds x 500k, `V_CAP 40`, `V_DECAY` in {0.0001, 0.0002, 0.0005, 0.001}):
  choose the `V_DECAY` at which (a) >= 8 of 10 worlds survive, (b) occupied slots are 30-80% of
  the grid at 500k, and (c) parasites are present (world classes from the copy log, as
  `experiments/parasites/classify.py`: parasite share of molecules >= 5% at 500k in >= 5 worlds),
  so there is something for compartments to act on. If several pass, take the highest (strongest
  group-level selection). Report the median steps between a vesicle's divisions at that setting.
- **V5, shuffle interval:** `V_SHUFFLE` = one quarter of V4's median division interval (rounded to
  a multiple of 100), so communities are mixed several times per vesicle generation. Check on 3
  seeds that the shuffled arm survives (>= 2 of 3 to 500k).
- **V6, speed (reported):** steps/s for a 20 x 20 world at 500k, THREADS 1 and 8.

## 6. Stage 1 (to be fixed in `experiments/b2/B2_PLAN.md` after V4-V5, before any Stage 1 run)

Outline, to be completed with V4's numbers:
- **Arms:** **VES** (compartments) and **SHUF** (compartments, shuffled every V5 steps); same seeds
  (RANDSEED 18018 + 1001 k), 30 per arm to 2M, the first 10 alive per arm continued to 10M. The
  open-grid baseline is Part B's existing base arm (not rerun; different size, reference only).
- **Census every 100k** (from `vesmembers.tsv.gz` and the logs): world classes (copiers, parasites,
  others) and their shares; parasite share per vesicle; species per vesicle; and **F8 candidates**:
  non-self-copying species (self-reaction probe, net gain) with >= 20 molecules that occur in >= 25%
  of occupied vesicles alongside a copier, for >= 3 consecutive windows.
- **Criterion 1:** F8 candidates in >= 2 VES runs and in fewer SHUF runs (one-sided Fisher on runs,
  p < 0.05), or in >= 2 VES runs and no SHUF run.
- **Criterion 2 (causal):** for each candidate, a knockout from a checkpoint inside its window:
  remove every molecule of the candidate species, against removing the same number of random
  molecules, 3 reseeds, 100k steps; the candidate is a **helper** if division events (or vesicle
  survival) fall against the random removal in >= 2 of 3 reseeds, in >= 2 runs. A candidate whose
  removal raises division is a parasite, not a helper.
- **Also reported:** survival, parasite share (VES vs SHUF), median length, QNN, and whether
  self-scan arises (as Part A).

## 7. GPU port (smol-gpu, after the CPU gates)

The CPU version exists to be the reference; Stage 1 is intended to run on the GPUs. Plan:
1. CPU `VESICLES 1` passes V0-V3.
2. While the CPU runs V4 calibration, port the vesicle model to smol-gpu (one block per vesicle
   is the natural mapping: up to `V_CAP` molecules, partners only within the block; death and
   division as per-colour kernels; shuffle on the host or as one kernel every `V_SHUFFLE` steps).
3. **G-V1:** GPU byte-identical to CPU `VESICLES 1` (all outputs, including `vesicles.tsv` and
   `vesmembers.tsv.gz`) on 20 seeds x 500k, with and without `V_SHUFFLE`, single world and in a
   batch; **G-V2:** crash recovery exact GPU/GPU and GPU/CPU (as `experiments/gpu/accept` test 4).
4. Stage 1 then runs on the GPUs (e.g. one arm per card, 30 worlds per batch). If the port is
   not ready when V5 is done, Stage 1 starts on the CPU and moves over: runs are byte-identical,
   so a world can resume on either.

## 8. Deliverables

Branch `b2`: the vesicle model (e.g. `src/world/vesicles.rs`), config keys documented in
`docs/switches.md`, outputs, rejections, unit tests; `experiments/b2/`: gate scripts and results,
V4/V5 summaries; a findings section with the gates, calibration and speed. On aida: build in its
own checkout (e.g. `~/smol-b2`), runs under `~/smol/runs/b2/`, nothing running touched.
