# Spec: a methodical search over the Stringmol language

Status: spec for implementation (9 Dec 2026). Branch `lang` from main. Part B so far changed the
**physics** (B1 energy and lysis, B2a compartments, B2b chemistry-coupled durability); none lifted
the ceiling, and every result points at a rigid core program (Part A: 22 of 24 end replicators keep
the seed's engine `^B…$=?>…%`; B2b: copiers toughen everywhere except the core operator positions;
the one new control structure, the parasite gate, arrived by fusion in one jump). This spec tests the
other explanation: that the **instruction set** makes new kinds of replicator hard to reach by
mutation (part_b.md section 1; Hickinbotham et al. 2016, section 7.2: splitting `=` into `=+A+B`
raised evolutionary activity, QNN, strongly).

A single new language would be one more guess, and one negative would rule out only that language.
So this spec (1) defines a **family** of languages as switches, (2) **measures each language's
mutational landscape cheaply**, without evolution, and (3) runs evolution on a handful spanning that
range, so each language is a data point relating evolvability to whether the ceiling lifts.

## 1. The language family (switches; each default byte-identical)

Four axes, 3 x 2 x 3 x 2 = **36 languages**. Classic Stringmol is (G1, A0, K1, Q0).

| Axis | Key | Levels |
|---|---|---|
| Copy grain | `L_COPY` | **0 coarse:** `=` copies from R to W until the end of the template (or `MAXLEN`), advancing both, as one instruction, then ends the copy (no loop needed). **1 classic:** `=` copies one symbol and advances R and W. **2 fine:** `=` copies one symbol and advances nothing; new instruction `+X` advances pointer X by one (X as `^X`: A = I, B = R, C = W, else F) |
| Argument redundancy | `L_ARGS` | **0 classic:** `^X`, `>X`, `+X` targets: A, B, C specific, every other letter the default. **1 classes:** the target is set by the letter's class, letter index mod 4 (I, R, W, F), so about 6 letters name each target: many more neutral mutations in arguments |
| Label tolerance | `L_LABEL` | Label-match probabilities for `$` (search_prob) and `?` (label_prob) raised to a power kappa: **0 strict** kappa = 2, **1 classic** kappa = 1, **2 loose** kappa = 0.5 |
| Test scope | `QSEARCH` | existing: **0** `?` tests the label at R; **1** anywhere on the strand under R |

**New symbol for `+` (L_COPY 2 only):** one new opcode symbol, self-complementary like the other
opcodes, scored in alignment exactly as the existing opcodes are (check the score table's rule for
opcodes and document it); mutation draws from the 34-symbol alphabet only when `L_COPY 2`. With
`L_COPY` 0 or 1 the alphabet is unchanged. Everything else (binding, partner choice, decay,
cleave, products, space) is unchanged.

**Where it is built.** The screen (section 3) uses `smol-react`, so the switches go into the CPU
reaction code (`src/reaction.rs`, analysis tools); the evolution runs (section 4) use smol-gpu, so
they go there too. That is two implementations, but the GPU interpreter is already a byte-identical
port, so the cross-check is cheap and is part of the gates. This fits `CLAUDE.md`'s build policy,
which keeps the analysis tools on the CPU.

## 2. Reference replicators, compiled per language

A small compiler (`tools/langc.py`) rewrites a replicator written in classic Stringmol into each
language: `L_COPY 0` replaces each copy loop `=?>$` (and its variants in the reference set) by a
single `=`; `L_COPY 2` replaces `=` by `=+B+C`; `L_ARGS 1` rewrites `^X`/`>X` arguments to a letter
of the right class (choosing, where possible, the classic letter itself); other axes need no
rewrite. References: the seed (`designs/base.conf`), and the evolved `e57`, `e21`, `e32`, `e36` in
`designs/evolved.txt`. Each compiled reference must self-copy exactly (`smol-react --self`, 20
seeds, >= 15 exact) in its language; a reference that fails in a language is reported and dropped
there; a language where no reference works is dropped and reported (that is itself information).

## 3. Stage L1: the landscape screen (CPU, no evolution)

For each language and each working reference, with `smol-react` (mutation off, 20 seeds per
reaction unless stated):

- **Robustness (single mutants):** every substitution (each position x every other symbol of the
  language), every single insertion and deletion. Share that still self-copy exactly (>= 15 of 20),
  overall and split into code (opcodes and their arguments) and letters.
- **Robustness (double mutants):** 10,000 random doubles; same share.
- **Connectivity (neutral walks):** 100 walks of 200 accepted steps from the reference, each step a
  random single mutation accepted only if the mutant self-copies; record acceptance rate and edit
  distance from the reference after 50, 100, 200 accepted steps.
- **Reachable variety:** along the walks, the phenotype of each accepted variant: (self-copies;
  copies the reference; is copied by the reference; steps per self-copy in bins of 10; product
  length bin; whether its code region differs from the reference's). Count distinct phenotypes
  reached by 50, 100 and 200 steps, and distinct **code regions** (variety in the machinery, not
  just the letters).

Report per language: these measures (mean over references, with ranges), compute cost, and a
table ranking the 36 languages. **Stop rule:** if the family spans less than a 2x range in both
single-mutant robustness and reachable code variety, the family is too narrow to test the
hypothesis: stop and report, to widen the family before any evolution.

## 4. Stage L2: evolution on a spread of languages (GPU)

**Choose 8 languages after L1, before any evolution run** (recorded in `experiments/lang/LANG_PLAN.md`):
classic; the York point (fine copy, otherwise classic); and 6 chosen to span the screen: the
lowest and highest in robustness, the lowest and highest in reachable code variety, and two near
the middle, with ties broken toward different axes. Compiled seed as the AGENT (121 copies, as
`designs/base.conf`).

- **Worlds:** classic small world (125 x 100, base.conf settings), Part B seeds k = 0..59 (60 per
  language, matched seeds across languages), to 2M; one batch per language (batches of up to 240
  per card are efficient, docs/tools.md).
- **Measures** (Part A's tools): survival; evolutionary activity (QNN); **novelty against the
  neutral-drift null built for each language** (its own alphabet and mutation spectrum: the null
  must be per-language); replicator families and turnover (families.py, replicators.py); number of
  structural transitions; median length; whether the code region changes over the run.
- **Primary readout: late innovation:** novelty above the language's own null in the last 500k of
  2M (and of 10M at L3), per world.

## 5. Stage L3: finalists to 10M

The classic language, and up to 3 languages whose late innovation at 2M beats classic (one-sided
Mann-Whitney on matched seeds, p < 0.05 before correction), continued to 10M (the first 30 alive
per language). If none beats classic at 2M, continue classic, the York point and the top 2 by late
innovation anyway, so the conclusion rests on 10M as Part B's rule requires.

## 6. Decision rules (fixed now)

- **Positive control:** the York point should raise QNN over classic at 2M (their 2016 result). If
  it does not, our setup is not detecting language effects; report that before interpreting
  anything else.
- **Language lifts the ceiling:** at least one language beats classic on late innovation at 10M
  (Holm-corrected across the finalists, p < 0.05), with innovation still above its null in the last
  2M steps in at least half its worlds.
- **Evolvability predicts it:** Spearman correlation across the 8 L2 languages between each screen
  measure and late innovation at 2M, reported with 95% CIs. With 8 points this is descriptive; a
  correlation of 0.6 or more for reachable code variety is the pattern the hypothesis predicts.
- **Evidence against the language explanation (within this family):** no language beats classic
  at 10M, while the L2 languages span at least a 5x range in single-mutant robustness or reachable
  code variety. State the conclusion as "languages in this family", not "language" in general.

## 7. Gates (Stage L0)

- **Default unchanged:** all switches at classic: byte-identical to main (CPU `smol`, smol-gpu,
  smol-react on the reference set).
- **CPU = GPU per switch:** for each non-classic level of each axis, smol-gpu `--check` for 2,000
  steps and a 50k-step batch identical to CPU PHASED, on a compiled seed.
- **Unit tests:** each new instruction and argument rule on hand-made cases; coarse `=` ends at the
  template's end and at `MAXLEN`; `+X` on both sides; kappa applied to both match functions.
- **Compiler:** each compiled reference checked as in section 2.

## 8. Deliverables and stops

Branch `lang`: the switches (CPU and GPU), `tools/langc.py`, `docs/switches.md`;
`experiments/lang/`: gates, screen scripts and results, `LANG_PLAN.md`, evolution results; a
findings section. On aida: own checkout, leave validated builds alone. **Stop and report** after the
gates, after the L1 screen (with the proposed 8 languages), after L2 at 2M, and after L3.
