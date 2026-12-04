# Spec: claim-based synchronous update (`CLAIM`), CPU, multi-threaded

Status: **shelved (4 Dec)** after the GPU spike (findings 41): exact GPU `PHASED` already runs a big
world to 30M in hours, and CLAIM was not expected to give an order of magnitude more; see
`docs/gpu_buildout.md`. Original status: spec for implementation (3 Dec). Branch: `claim`, from main after the `PHASED` merge.
Builds on `docs/phased_update.md` and its code (`src/world/phased.rs`): reuse its per-action
random streams, per-thread buffers, deferred materialisation and cell-order merging rather than
writing them again. Validation reuses the `PHASED` method and the existing current-update runs
(`experiments/phased/PLAN.md`, `PLAN_survival.md`).

## 1. Purpose

`PHASED` splits each step into 12-20 phases that must run one after another. That is fine on a
CPU, but on a GPU every phase boundary is a global wait, and the waits dominate. `CLAIM 1`
replaces the phases with **two passes per step**, each a single parallel sweep over all cells:

- **Pass A (claim):** every action decides what it wants from the **start-of-step state** and
  claims the contested things it needs, each claim carrying the action's priority;
- **Pass B (act):** every action that won all its claims acts; one that lost any skips its
  contested part this step.

Claims are resolved by **highest priority wins** (an atomic max on GPU), so the result does not
depend on timing or thread order. The CPU version here is the reference and the test bed: it
tells us, before any GPU work, whether the changed physics reproduces the science and how many
actions are lost to conflicts. A GPU port is a later, separate spec.

## 2. Why two passes are enough: who can conflict

Under the supported options (section 5; the implementer must confirm each point in the code):

- **A bound pair executing an instruction** reads and writes only its own two molecules, their
  two cells' energy and its own nascent strands. Nothing else writes these during a step, so it
  **never conflicts** and always acts. Ending the reaction, cleaving, lysis and decay of the pair
  are also confined to the pair.
- **Products** are the only things that need an **empty cell**, so empty cells are contested only
  between products.
- **A free molecule binding a neighbour** needs that neighbour to be free and unclaimed. Free
  molecules are contested only between binding attempts (and the molecule's own action).
- **Energy** (`CELL_ENERGY`): a molecule pays from its own tank and its own cell, and returns
  energy to its own cell. No cell's energy is touched by two actions. Diffusion and influx stay
  in the sequential pre-step.

If the audit finds any other shared write, list it in the PR and resolve it with a claim of the
same kind rather than a special case.

## 3. Semantics of a claim step

Before the passes: everything that now precedes the sweep, sequentially and unchanged. After
them: `apply_damage` and the other post-sweep work, unchanged.

**Anchors and priority.** As in `PHASED`: a free molecule is anchored on its cell; a bound pair
on its active member's cell (the passive member is skipped). Each anchor has a random stream
seeded from one world-RNG draw per step and the anchor cell (as `PHASED`), and a **priority**: the
first 64-bit draw of that stream, with ties broken by cell index. All other draws of the action
come from the same stream, after the priority.

**Pass A (claim).** Using only the state at the start of the step:
1. **Free molecule, own decay:** roll decay first. A decaying molecule claims **its own slot at
   maximum priority**, so no one can bind it; it is removed in pass B.
2. **Free molecule, binding:** apply the `RATE` turn roll as now; pick a partner among the free
   neighbours (start-of-step state; the `acted < now` filter of the default update has no
   meaning here and is dropped, as is `ENCOUNTER_TURN`'s marking, see section 6); roll the bind
   against the cached probability. On success, claim **both its own slot and the partner's slot**
   with its priority. A free molecule that does not try to bind still claims its own slot with
   its priority, so a molecule takes part in at most one bind.
3. **Pending products** (section 4): each picks a random empty neighbour cell of its owner cell
   (start-of-step state) and claims that **cell** with the priority of the action that made it.
4. Bound pairs claim nothing.

**Pass B (act).**
- Every bound pair executes **one instruction** (or decays, as now). New products go to the
  pair's **pending list** (section 4), not straight onto the grid.
- A free molecule acts only if it **holds every claim it made**: it is removed (decay), or binds
  the partner (with the existing bind code: who becomes active, pointers, `bound_at`, energy
  `orig`), or, if it tried to bind and lost either claim, does nothing this step.
- A pending product that **holds its cell** is placed there (species lookup, logs, `acted =
  step + 1` so it does not act until the next step). One that lost its cell stays pending and
  tries again next step (section 4).

Materialisation of new molecules, removals, species ids, log lines and floating-point sums are
merged after pass B in anchor-cell order, exactly as `PHASED` does after each phase.

## 4. Pending products

Products made in pass B are placed in **pass A of the next step**. This one-step delay is what
removes a third pass, and it is a deliberate difference from the default update.

- Each product belongs to the cell of the molecule it was placed near under the default rules
  (`near` in `place_product`: the active member for one-sided reactions).
- A product with **no empty neighbour** at its claim attempt is lost, as now (`obs.product(..,
  placed = false)`, energy returned via `dissolve_lost`, `PARASITEFREE` blocking applied first, as
  now).
- A product that loses its claim retries next step; after **2 lost claims** it is lost the same
  way. (Count these separately in the stats.)
- Pending products are part of the world state: they go into checkpoints (a new optional
  section, absent when `CLAIM 0`), so resume stays exact.

## 5. Supported options

Same as `PHASED` v1 (classic chemistry, `CELL_ENERGY`, `LYSIS 0/1/2`, `E_STEP`,
`DECAY_INDEPENDENT`, `PARASITEFREE 1/2` with `PFPROB`, `COMPAT_PARTNER`, `COMPAT_DELETION`,
`RATE` if confined to the anchor, `SPECIESFORGET`, all logs, `STRANDCOPY`/`TRANSLATE` only if
the audit confirms they stay within the pair). Rejected: `TWOSIDED`, `DISPLACE`, `VERTICAL`,
`DEPTH > 1`, `TRACESEQ`, and `CLAIM 1` together with `PHASED 1`. `THREADS` applies as for
`PHASED`. `CLAIM 0` (default) takes exactly the current code path.

## 6. Differences from the default update (record these in `docs/switches.md`)

1. Every action reads the start-of-step state (synchronous), instead of seeing earlier actions in
   the same step.
2. Products appear one step later and compete for cells by priority; a product can retry once.
3. Bind conflicts are won by priority; a free molecule that loses does nothing that step.
4. Partner choice ignores whether a neighbour "has acted"; `ENCOUNTER_TURN` has no separate
   effect, since a molecule takes part in at most one bind per step either way.
5. A bound pair acts from its active member (as `PHASED`).

## 7. Gates

Scripted under `experiments/claim/`, results committed; template: `experiments/phased/gates.sh`.


- **C1, default unchanged:** `CLAIM 0` byte-identical to main for the same three configs as
  `PHASED` P1 (base, B1, `PARASITEFREE 2`), 100k steps.
- **C2, thread invariance:** `CLAIM 1` byte-identical for `THREADS 1, 2, 4, 8`.
- **C3, resume:** 50k + resume to 100k identical to a straight 100k run (with pending products in
  the checkpoint).
- **C4, invariants (unit tests):** no molecule in two binds in a step; every bound pair that did
  not decay executes exactly one instruction per step; products are placed only in cells empty at
  the start of the step and never two in one cell; a pending product is placed, retried once, or
  lost, never duplicated; the B1 energy ledger closes every step.
- **C5, conflict statistics (reported):** per 1,000 steps, the share of bind attempts that lost a
  claim, the share of product placements that lost a claim, and products lost after two losses,
  for the base world at 500k and 2M and for both big worlds.
- **C6, speed (reported):** as `PHASED` P5: steps/s on copies of the two big-world checkpoints,
  `CLAIM 1` at `THREADS 1, 2, 4, 8`, beside `PHASED 1` and the default.

## 8. Validation (fix in `experiments/claim/PLAN.md` before any run)

Comparison against the existing current-update runs, which need no rerunning:
`~/smol/runs/partb/b1/base` (30 seeds to 2M) and `~/smol/runs/phased/surv/current` (70 more to
500k), seeds `18018 + 1001 k`, k = 0..99, `designs/base.conf`.

- **Primary: early survival.** `CLAIM 1` on all 100 seeds to 500k. Alive at 500k as in
  `PLAN_survival.md`. Fisher exact, two-sided; report the difference with a 95% Newcombe interval.
- **Secondary: the `PHASED` measures to 2M** (`experiments/phased/PLAN.md` section 7) on seeds
  k = 0..29 continued to 2M, Holm-corrected.
- **Rule:** reproduces the current behaviour if the primary test gives p >= 0.05 **and** the
  observed survival difference is at most 10 percentage points, and no secondary comparison
  differs at Holm-adjusted p < 0.05. Report as "no detectable difference at this sample size",
  with the interval, not as equivalence.
- Snapshots at 0.2M, 1M and 2M for three seeds, checked for the replicator waves with parasites
  at their trailing edge, as for `PHASED`.
- If it fails: record it in `docs/findings.md` and stop; do not tune the rules to match.

## 9. Deliverables

- Branch `claim`: `CLAIM` key (documented in `docs/switches.md`, including section 6), the claim
  step (e.g. `src/world/claim.rs`), checkpoint section for pending products, config rejections,
  unit tests.
- `experiments/claim/`: gate scripts and results (C1-C6), `PLAN.md`, run and summary scripts,
  results.
- A section in `docs/findings.md`: gates, conflict statistics, speed table beside `PHASED`,
  validation verdict.
- On aida: build in its own checkout (e.g. `~/smol-claim`), runs under `~/smol/runs/claim/`, do not
  touch `~/smol-src` or running experiments.
