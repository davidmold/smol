# Spec: Two to Tango (pointer constraints)

Status: spec for implementation (10 Dec 2026). Paper 1 of the collaboration with Simon Hickinbotham
and Susan Stepney (ALife 2027, draft due end of February). Design agreed on the call of 10 Dec and
in Susan's answers the same day; this file adds the exact semantics, the order of work and the
analysis plan. Branch `tango` from main. Build per `CLAUDE.md`: the switches go into the CPU
reaction code (the reaction probe and the screen need them) and into smol-gpu (the runs); CPU and
GPU are checked against each other.

## 1. Question

What sets Stringmol apart from Tierra, Avida and similar systems is that a molecule binds to a
partner and can act on it, including copying it, instead of only copying itself. The hypothesis:
copying the other, not only the self, is what drives Stringmol's richer dynamics (parasites and
defences, macromutation, innovation). The test: keep Stringmol as it is, binding included, and
constrain where each of the four pointers may be once a pair has bound.

## 2. The switch: `POINTERS abcd`

Four letters, one per pointer in the order I (instruction), R (read), W (write), F (flow), each
`T` (toggleable, as now), `S` (fixed on self: the executing molecule's own strand) or `O` (fixed on
other: the partner's strand). Default `TTTT`, which must take exactly the current code path. 3^4 =
**81 conditions**.

**How a pointer changes side in the current code** (`src/reaction.rs`; a `Pointers` value holds,
for each pointer, a position on *each* strand and a side flag saying which one is in use):
- `^X` toggles pointer X's side (A = I, B = R, C = W, anything else = F);
- `>X` moves pointer X to F, **side included** (B = R, C = W, anything else = I: a jump);
- `$` with no label sets F to I's position **on I's side**; `$L` that fails its search does the
  same (F to just past the label, on I's side); `$L` that succeeds moves F on F's current side
  only.

**Rules for a fixed pointer** (side `s`; agreed with Susan: "Claude's suggestion is good"):
1. At binding it is put on side `s`. Positions are unchanged: as now, each pointer starts at the
   start of the binding site on each strand (`Pointers::at_bind`), so a pointer fixed on the other
   strand starts at the partner's binding-site start.
2. `^` aimed at it does nothing (I still advances past the instruction).
3. `>` aimed at it moves its position to F's only if F is on side `s`; otherwise does nothing.
   For a fixed I this covers jumps: a jump to the other strand does nothing, and I advances.
4. A `$` that would put a fixed F on the other side does nothing to F (I advances as usual).
5. No other code path changes a side; check, and list in the code, every place that writes
   `side[..]` (including `clamp_ptrs` and anything world-level).

**Option `POINTERS_WEND 1`** (Susan's question 5; default 0): at binding, a W that is fixed (`S`
or `O`) starts at the **end** of its strand instead of the binding-site start, because the
classic replicator needs W there and, with F on the other strand, may not be able to move it
there itself. Screened both ways in section 4; the evolution runs use whichever the screen and
Simon choose.

Rejected with: `VESICLES`, `STRANDCOPY`, `TRANSLATE`, `TWOSIDED`, `DISPLACE`, and the language
switches of `docs/language_search.md` (one experiment at a time).

## 3. Gates (Stage T0)

- **Default unchanged:** `POINTERS TTTT` byte-identical to main for base.conf (CPU default and
  PHASED, smol-gpu single and batched) and `smol-react` on `designs/*.txt`.
- **Properties test** (Susan's suggestion): random bindable string pairs (random letters and
  instructions, lengths 10-80, plus mutants of the designs; at least 100,000 reactions per
  condition sampled over all 81), every step checked: (a) a fixed pointer's side never differs from
  its fixed side; (b) a toggleable pointer behaves exactly as under `TTTT` for the same history (a
  reference run with the constraint check alone); (c) positions stay within both strands; (d) no
  panic. Plus hand-made unit cases for each rule in section 2.
- **CPU = GPU:** for every one of the 81 conditions, smol-gpu `--check` for 2,000 steps on a seeded
  world, and a 50k-step batch byte-identical to CPU PHASED.
- **Mixed batches:** `POINTERS` is a **per-world** setting on the GPU, so worlds of different
  conditions share a batch (classic worlds run best in batches of about 240 per card,
  `docs/tools.md`; 81 conditions in batches of 40 would take about twice as long). Gate: a mixed
  batch is byte-identical, world by world, to the same worlds run in single-condition batches.
- **Resume:** CPU <-> GPU resume exact with non-default `POINTERS` (the setting is in the
  checkpoint).

## 4. Stage T1: the screen (CPU, no evolution)

Before any evolution, which replicators can work in which conditions. For each of the 81
conditions, each `POINTERS_WEND` value, and each candidate seed: the classic seed (`designs/base.conf`),
the evolved `e57`, `e21`, `e32`, `e36` (`designs/evolved.txt`), the cross pair A/B
(`designs/cross.txt`), and Simon's self-inspecting self-copier (David supplies the sequence):
- self-reaction (`smol-react --self` with `--pointers abcd [--wend]`), 20 seeds, mutation off:
  P(bind), share of reactions ending in an exact copy with a net gain (Part B rule: more exact
  molecules out than in), steps per copy, products;
- for the cross pair, A with B both ways.

**Viable** = P(bind) > 0 and an exact copy with net gain in at least 15 of 20 seeds. Report: an
81-row table per seed (viable or not, steps per copy, what it makes instead), conditions where no
seed is viable, conditions where `POINTERS_WEND` changes the answer, and groups of conditions that
behave identically on every seed (candidates for symmetry; not claimed as equivalent without an
argument). **Stop and report** (this table goes to Simon and Susan) before any evolution.

## 5. Stage T2: evolution (GPU)

- **Arena** (the parasite paper's runs 1-4, and our baseline): 125 x 100, 121 copies of the seed in
  an 11 x 11 block at the centre, DECAY 0.0005, MUTATE 0.0002, `PHASED 1`, 2M steps.
- **Seeds:** RANDSEED = 18018 + 1001 k, k = 0..39: **40 worlds per condition**, the same 40 in every
  condition (matched). Every world is kept and analysed, **including those that die**.
- **Conditions:** all 81, seeded with the replicator chosen after T1 (the plan, fixed before T2 in
  `experiments/tango/TANGO_PLAN.md`, names the seed for each condition and the `POINTERS_WEND`
  value). A condition with no viable seed is still run with the classic seed (cheap; it records
  "no replicator" directly).
- **Second replicator (phase 2, if T1 shows it is viable widely):** the same 81 x 40 with Simon's
  self-copier as seed.
- **Arena check (optional, after the main set):** the paper's other layouts (100 x 125 with 51
  seeds in random pairs; 250 x 50 with a 121 block) for the controls and the primary contrast only.
- Cost: 81 x 40 worlds x 2M steps at about 90k world-steps/s per card in mixed batches of 240 is
  about 10 hours on both cards; a second replicator set doubles it.

## 6. Analysis and decision rules (fixed in TANGO_PLAN.md before T2 runs)

**Per world, every 100k steps:** survival; population; world classes and parasite share (the
census and `classify.py` rules); obligate partnerships (hypercycles); species turnover; novelty
against the neutral-drift null; evolutionary activity (QNN); median replicator length; and, for
surviving worlds at 2M, the parasite-dependent gate and control-flow measures (`trace_flow.py`)
and macromutation events (`switchpath.py`).

**Worlds that die:** time of extinction, and the cause: parasite share and population in the
last 100k before extinction (a parasite death spike: parasite share above 50% and population
falling) against other causes (population collapse without parasites, failure to establish).

**Controls:** `TTTT` (standard Stringmol, expected rich dynamics) and the 16 conditions with no `T`
(nothing can toggle, expected dull and brittle).

**Primary hypothesis (Susan, question 7):** copying the other produces richer dynamics than copying
the self. Contrast: R fixed on other (27 conditions) against R fixed on self (27 conditions),
matched seeds. This needs a seed that is viable in both arms; if no single seed is, the contrast
uses the closest pair and is reported as confounded by seed. Measures, each R-other vs R-self:
1. parasites emerge (parasite share at least 5% in any window): worlds, Fisher exact;
2. late innovation: novelty above the null in the last 500k, surviving worlds, Mann-Whitney;
3. survival to 2M: Fisher exact.
Holm across the three. Reported per condition as well as pooled, with R toggleable (27 conditions)
as the third level.

**Also reported:** the full 81-condition map of every measure (as a grid: the conditions arranged
by pointer settings), and which single pointer's constraint changes outcomes most (effect of each
pointer's setting averaged over the others).

## 7. Deliverables and stops

Branch `tango`: the switch (CPU and smol-gpu), the properties test, the screen script,
`docs/switches.md`; `experiments/tango/`: gates, the T1 table, `TANGO_PLAN.md`, runs and analysis.
**Stop and report** after T0, after T1 (the screen table for Simon and Susan), and after T2.
