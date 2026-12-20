# Spec: Two to Tango (pointer constraints)

Status: spec for implementation (10 Dec 2026; revised the same day after Susan's notes in the status
document, section 4.1). Paper 1 of the collaboration with Simon Hickinbotham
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

Four digits, one per pointer in the order I (instruction), R (read), W (write), F (flow). The
digits match the code's side numbers (Susan, 13 Dec 2026): **0** fixed on side 0 (the partner's
strand), **1** fixed on side 1 (the executing molecule's own strand), **2** toggleable (as now).
Default `2222`, which must take exactly the current code path. 3^4 = **81 conditions**, named e.g.
`I1R0W1F2` for `POINTERS 1012`; outputs and plots use these names. (Until 13 Dec the digits were
1 own, 2 partner, 3 toggleable, default `3333`; the parser now rejects a 3 with a message saying
the scheme changed. Old name to new: digit 1 stays 1, 2 becomes 0, 3 becomes 2.)

`LOCK_TOGGLE <letters>` is another way to write `POINTERS` for Simon's narrowed set (status
document 3.3, item 2: each pointer locked on string 1 or toggleable): the listed letters are fixed
on the own strand (1), the others toggleable (2); `LOCK_TOGGLE IW` = `POINTERS 1212`,
`LOCK_TOGGLE -` = `2222`. Error if `POINTERS` is also given. These 16 conditions are also named
`L_<letters>` (e.g. `L_IRWF` = `I1R1W1F1`).

**How a pointer changes side in the current code** (`src/reaction.rs`, which matches the C++
reference code; a `Pointers` value holds, for each pointer, a position on *each* strand and a side
flag saying which one is in use). Where the v0.2 document differs, the code is what runs and what
this spec follows:
- `^X` toggles pointer X's side: A = I, B = R, C = W, **anything else = F**. (The v0.2 document
  says the default is I and that F cannot be toggled; in the code `^` followed by any symbol other
  than A, B or C toggles F, and `^A` toggles I.) The modifier is not consumed: I advances by one,
  onto the modifier, which then executes as the next instruction (a letter does nothing; an
  instruction runs). After `^A`, that advance happens on I's new side, from I's stored position
  there.
- `>X` moves pointer X to F, **side included** (B = R, C = W, anything else = I: a jump; then I
  advances by one as usual).
- `$` with no label sets F to I's position **on I's side**; `$L` whose search fails does the same
  (F to just past the label, on I's side); `$L` that succeeds moves F on F's current side only. So
  `$` changes F's side in two cases, not one.

**Rules for a fixed pointer** (side `s`; agreed with Susan: "Claude's suggestion is good"):
1. At binding it is put on side `s`. Positions are unchanged: as now, each pointer starts at the
   start of the binding site on each strand (`Pointers::at_bind`), so a pointer fixed on the other
   strand starts at the partner's binding-site start.
2. `^` aimed at it does nothing (I still advances past the instruction).
3. `>` aimed at it moves its position to F's only if F is on side `s`; otherwise does nothing.
   For a fixed I this covers jumps: a jump to the other strand does nothing, and I advances.
4. A `$` (no label, or a failed search) that would put a fixed F on the other side does nothing to
   F (I advances as usual). A `$` that keeps F on its side works as now. (The status document's
   "search without a template is a no-op" is this rule for a fixed F; for a toggleable F nothing
   changes.)
5. No other code path changes a side; check, and list in the code, every place that writes
   `side[..]` (including `clamp_ptrs` and anything world-level).

**Option `POINTERS_WEND 1`** (Susan's question 5; default 0): at binding, a W that is fixed (0
or 1) starts at the **end** of its strand (one past the last symbol, so copies append; confirmed by
David, 13 Dec) instead of the binding-site start, because the
classic replicator needs W there and, with F on the other strand, may not be able to move it
there itself. Screened both ways in section 4; the evolution runs use whichever the screen and
Simon choose. **`POINTERS_FEND 1`** (Susan, status notes 5.3; default 0) does the same for a fixed
F, independently of `POINTERS_WEND`.

Rejected with: `VESICLES`, `STRANDCOPY`, `TRANSLATE`, `TWOSIDED`, `DISPLACE`, and the language
switches of `docs/language_search.md` (one experiment at a time).

## 3. Gates (Stage T0)

- **Default unchanged:** `POINTERS 2222` byte-identical to main for base.conf (CPU default and
  PHASED, smol-gpu single and batched) and `smol-react` on `designs/*.txt`.
- **Properties test** (Susan's suggestion): random bindable string pairs (random letters and
  instructions, lengths 10-80, plus mutants of the designs; at least 100,000 reactions per
  condition sampled over all 81), every step checked: (a) a fixed pointer's side never differs from
  its fixed side; (b) a toggleable pointer behaves exactly as under `2222` for the same history (a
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

- **Arena:** the parasite paper's settings, DECAY 0.0005, MUTATE 0.0002, 2M steps, `PHASED 1`,
  with the paper's rules on: `COMPAT_PARTNER 1`, `ENCOUNTER_TURN 1`, `COMPAT_DELETION 1` (as in
  `docs/gpu_paper.md` and `~/smol/runs/observe/base/box.conf`; per world on smol-gpu, gated P0-P6).
  No `PARASITEFREE`.
  Its archive has two layouts at this size: 125 x 100 with 121 copies of the seed in an 11 x 11
  block at the centre (runs 1-4; our baseline), and 100 x 125 with 51 copies in random pairs (runs
  5-6). The status document says 100 x 125: **which layout is confirmed with Susan and Simon before
  T2** and written into TANGO_PLAN.md; the default is the 121 block.
- **Not a reproduction run by run:** smol uses a different random generator from the C++ code, so
  `2222` with the paper's seed does not reproduce the paper's individual runs (smol matches the C++
  reaction by reaction, and its worlds match statistically). `2222` is the statistical replication
  of the paper's control; an exact rerun of a paper run needs the C++ code.
- **Seeds:** RANDSEED = 18018 + 1001 k, k = 0..39: **40 worlds per condition**, the same 40 in every
  condition (matched). Every world is kept and analysed, **including those that die**.
- **Conditions:** all 81, seeded with the replicator chosen after T1 (the plan, fixed before T2 in
  `experiments/tango/TANGO_PLAN.md`, names the seed for each condition and the `POINTERS_WEND`
  value). A condition with no viable seed is still run with the classic seed (cheap; it records
  "no replicator" directly).
- **Second replicator** (status document: one seed with complementary binding, one with self
  binding): the classic seed binds complementarily; the self-binding candidates are Simon's
  replicator from the Hogeweg paper (Simon to identify it) and the evolved `e21` (`RERE...`, a
  self-complementary prefix, which binds itself with P = 1). T1 screens all of them; the one viable
  in the most conditions (and in both conditions of the primary contrast) runs the same 81 x 40 as phase 2.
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

**Controls:** `I2R2W2F2` (standard Stringmol, the parasite paper's control: expected rich dynamics)
and the 16 conditions with no 2 (nothing can toggle, expected dull and brittle; `I1R1W1` boring,
status document).

**Primary hypothesis (status document, 4.1.2):** novelty, parasites included, is ordered
**R1 < R0 < R2**: copying self (R fixed on the own strand, cf. Tierra/Avida) gives least, copying
other (R fixed on the partner's strand) more, and toggleable R (which evolves a mixture) most. Each R level pools 27
conditions (the other three pointers' settings), matched seeds. This needs a seed viable at every
R level; if none is, the comparison uses the closest set and is reported as confounded by seed.
Measures, each tested for the ordered trend R1 < R0 < R2 (Jonckheere-Terpstra, one-sided), with the
two pairwise contrasts R1 vs R0 and R0 vs R2 reported alongside:
1. parasites emerge (parasite share at least 5% in any window): share of worlds;
2. late innovation: novelty above the null in the last 500k, surviving worlds;
3. survival to 2M.
Holm across the three. Reported per condition as well as pooled.

**Also reported:** where the transition from boring to interesting happens (which pointers need to
be able to toggle; status document), the full 81-condition map of every measure (as a grid: the conditions arranged
by pointer settings), and which single pointer's constraint changes outcomes most (effect of each
pointer's setting averaged over the others).

## 7. Deliverables and stops

Branch `tango`: the switch (CPU and smol-gpu), the properties test, the screen script,
`docs/switches.md`; `experiments/tango/`: gates, the T1 table, `TANGO_PLAN.md`, runs and analysis.
**Stop and report** after T0, after T1 (the screen table for Simon and Susan), and after T2.
