# Spec: a methodical search over the Stringmol language

Status: spec for implementation, **revision 2** (9 Dec 2026), after a review (Gemini) that found
several design errors in revision 1, checked against the code. Branch `lang` from main.

## 0. Why, and what changed in revision 2

Part B so far changed the **physics** (B1 energy and lysis, B2a compartments, B2b chemistry-coupled
durability); none lifted the ceiling, and every result points at a rigid core program (Part A: 22
of 24 end replicators keep the seed's engine `^B…$=?>…%`; B2b: copiers toughen everywhere except the
core operator positions; the one new control structure, the parasite gate, arrived by fusion in one
jump). This spec tests the other explanation: the **instruction set** makes new kinds of replicator
hard to reach by mutation (part_b.md section 1; Hickinbotham et al. 2016, section 7.2: splitting `=`
into `=+A+B` raised evolutionary activity, QNN). One new language would be one more guess, so the
spec defines a **family** of languages, **measures each one's mutational landscape cheaply**, and
evolves a spread of them, so each language is a data point relating evolvability to the ceiling.

Revision 1 errors fixed here: (1) the argument-redundancy rule (letter index mod 4) gave *no*
neutral substitutions, because Stringmol substitutions only step to a neighbour in the circular
order `ABC$DEF%GH^IJK?LMN}OPQ>RST=UVWXYZ` (`symbols::neighbours`); (2) the label-tolerance power was
inert, because `search_prob` is already 1.0 for any exact local match and the references' `?` have
no label; (3) `QSEARCH` was inert on the references and is not on the GPU (dropped); (4) the copy
loop is `$=?>`, not `=?>$`; (5) the screen used uniform substitutions instead of Stringmol's mutation
kernel; (6) copy speed differs between languages, a confound for step-matched comparisons; plus
several statistical and build details.

**Decided after L1, before any evolution (9 Dec 2026; details in
`experiments/lang/LANG_PLAN.md`):** (1) the stop rule and the L2 choice use the compiled seed's
measures, the evolved references are secondary; (2) executed-code variety (the instructions actually
executed in each viable variant's self-copy) replaces code-skeleton variety in section 3's stop rule
and section 4's choice; (3) `L_COPY 0`'s `=` copies up to the template's length as it was when the
instruction started (section 1.1 below is amended accordingly).

## 1. The language family (switches; each default byte-identical)

Four axes, 3 x 2 x 3 x 2 = **36 languages**. Classic Stringmol is (C1, A0, K1, O0). The switches
apply to the classic grid (CPU default and PHASED, smol-gpu phased kernel) only; they are rejected
with `VESICLES 1`, `STRANDCOPY`, `TRANSLATE`, `TWOSIDED`, `DISPLACE` and `QSEARCH`.

### 1.1 Copy grain, `L_COPY`

- **0 coarse:** `=` copies from R to W symbol by symbol, inside one instruction, until `at(R) == 0`
  or R reaches the template's length as it was when the instruction started (amended after L1)
  (then I advances by one and the reaction continues) or `W >= MAXLEN` or `R >= MAXLEN` (the
  reaction ends, as classic). Mutation is rolled independently for each copied symbol with exactly
  classic `copy()`'s rules (substitution to a neighbour, insertion, deletion). R and W may be on the
  same strand (it happens in the first `$=?>` of e57, e32, e36): unit-test it.
- **1 classic:** unchanged.
- **2 fine** (York's `granular_1`, checked in `stringmol-fast/src/stringPM.cpp` `hcopy` and the `+`
  case): `=` writes R's symbol at W and advances **neither**; a new instruction `+X` advances one
  pointer by one, X as for `^X` (A = I, B = R, C = W, else F; `+A` advances I by one *in addition*
  to the normal advance of I past the instruction, i.e. skips one symbol, as York). Mutation on `=`:
  - substitution: the neighbour symbol is written at W, nothing advances;
  - insertion: R's symbol is written at W, W advances by one, a random symbol is written at the new
    W, and W does not advance further (York), so a following `+C` lands at W + 2;
  - deletion: **differs from York**, whose code skips the next instruction and leaves a zero gap
    after `+C` (a truncated product): here R advances by one and the symbol now under R (if
    non-zero) is written at W, so a following `+B+C` lands at (R + 2, W + 1) with no gap.

  Pointer increments stop at `MAXLEN` (no write past it). The new symbol `+` is self-complementary
  like the other opcodes and sits in the circular order between `W` and `X`
  (`…=UVW+XYZ`, 34 symbols). Its alignment scores: derive the rule that generates the classic 33 x 33
  table (`score_table.rs`) from circular position and symbol class, **verify the rule reproduces the
  classic table exactly**, and generate the 34 x 34 table with it. Note: the classic table is
  literal strings in the C++ too (`stringmol-fast/src/alignment.cpp` `default_table()`), not a
  formula: diagonal 1.000 for letters and 0.500 for opcodes, then about -0.1213 per step of circular
  distance rounded to 3 decimals (distance 16 is -1.941), plus the indel row; the rule must be
  fitted and checked entry by entry, including how distance 17 (new with 34 symbols) is scored; `L_COPY` 0 and 1 use the classic
  table unchanged. Insertions draw from the 34 symbols only when `L_COPY 2`. (York's own matrix
  with `+` was not found locally; this placement is ours.)
  **Open until discussed with the York group:** how `+` is scored is not settled; the v0.2 language
  specification (YCS-2010-458) has a formula, but its status relative to the C++ code is unclear
  (its alphabet order also differs from the code's). The implementation on this branch (the classic
  step fitted to the table, applied on the 34-symbol circle, so pairs that straddle `+` and distance
  17 get new scores) stands provisionally and is to be revisited after that discussion; only
  `L_COPY 2` depends on it.

### 1.2 Argument redundancy, `L_ARGS`

- **0 classic:** `^X`/`+X` target A = I, B = R, C = W, else F; `>X` target B = R, C = W, else I.
- **1 blocks:** the target is set by the **block** of the argument letter, contiguous in the
  circular order, so a substitution to either neighbour usually keeps the target:
  letters A–F -> I, G–M -> R, N–S -> W, T–Z -> F (for `>`, whose classic targets are I, R, W, the F
  block means I, its classic default). A non-letter argument (an opcode, e.g. the `$` in `>$`) keeps
  the classic default (I for `>`, F for `^` and `+`). The compiler writes each argument as the
  block's interior letter whose both neighbours are letters of the same block in every order used
  here (classic, classic with `+` between W and X, grouped): B (I), J (R), P (W), V (F). (Not W:
  with `L_COPY 2` its neighbour is `+`.)

### 1.3 Label tolerance, `L_LABEL`

Let x = clamp(alignment score / label length, 0, 1), using the **full query label length** (clamp
before any power, so no NaN). Classic `search_prob` saturates at 1.0 for any exact local match.
- **0 strict:** `$` succeeds with probability x^3; `?` with x^(2 len).
- **1 classic:** unchanged (`search_prob`, `label_prob`).
- **2 graded:** `$` with probability x; `?` with x^(len / 2).

### 1.4 Mutation order, `L_ORDER`

Substitutions step to a neighbour in the circular order, so the order is Stringmol's genetic code:
it decides which mutations are neutral. **Only the mutation neighbourhood changes**; complements,
the alignment score table and binding stay classic.
- **0 classic:** `ABC$DEF%GH^IJK?LMN}OPQ>RST=UVWXYZ` (with `+` as in 1.1).
- **1 grouped:** the opcodes together, then the letters: `$%^?}>=` (then `+` if `L_COPY 2`)
  followed by `A`–`Z`, circular. Opcode substitutions now give other opcodes (more machinery
  change per mutation); letter substitutions give letters.

The two neighbours are put in a fixed order before the coin flip that picks one, as classic
`symbols::neighbours` does (sorted by classic table index); CPU and GPU must use the same order
(the L0 CPU = GPU gate checks it).

## 2. Reference replicators, compiled per language

`tools/langc.py` rewrites a classic replicator into each language: `L_COPY 0` replaces each copy
loop `$=?>` by `$=` (check each reference's loops by hand and document the rewrite); `L_COPY 2`
replaces `=` by `=+B+C` (with `L_ARGS 1`: `=+J+P`); `L_ARGS 1` rewrites `^X`/`>X` letter arguments to
the block's interior letter, leaving non-letter arguments alone. References: the seed
(`designs/base.conf`) and `e57`, `e21`, `e32`, `e36` (`designs/evolved.txt`). A compiled reference
is **viable** if (section 3's test) it passes in its language; a reference that fails is reported
and dropped there; a language with no viable reference is reported and dropped.

## 3. Stage L1: the landscape screen (CPU, no evolution)

A Rust binary `src/bin/smol-screen.rs` calls `smol::reaction::exec_step` directly (no subprocess
per reaction), parallel over mutants (rayon), `MAXSTEPS` 5000 (coarse and fine copies need
different step budgets: check the references' copy times and set it so no viable copy is cut off).

**Viability** (Part B's net-gain rule, part_b.md section on classes): reacting with itself, P(bind)
> 0, and in at least 15 of 20 seeds the reaction ends with an exact copy and a net gain (exact
copies among products plus surviving active and passive >= 3, i.e. more than went in). Stop early
per mutant as soon as 15 passes or 6 failures are reached.

**Mutation kernel** = the language's own: substitution to a neighbour in its order, insertion of any
symbol of its alphabet, deletion, weighted 2 : 1 : 1 (classic `copy()`: substitution with rate m,
indel with rate m split equally). All-symbol substitutions are a secondary diagnostic only.

Per language and viable reference:
- **Robustness:** every single mutant in the kernel (all neighbour substitutions, insertions,
  deletions), weighted 2 : 1 : 1 and unweighted; 10,000 doubles drawn from the kernel. Share
  viable, overall and split into **code positions** (opcodes plus the argument symbol right after
  `^`, `>`, `+`) and **letter positions**.
- **Connectivity:** 100 neutral walks of 200 accepted steps (proposals from the kernel, accepted if
  viable), each capped at 20,000 proposals (record the accepted steps reached, so a brittle language
  cannot stall the screen): acceptance rate, and edit distance from the reference after 50, 100, 200
  accepted steps (or as far as reached).
- **Reachable code variety:** along the walks, the **canonical code skeleton** of each accepted
  variant: the sequence of opcodes with `^X`/`>X`/`+X` arguments resolved to their target (I, R, W,
  F) in that language and each label collapsed to a placeholder (`$L`, `?L`). Count distinct
  skeletons by 50, 100 and 200 steps (synonymous spellings count once). Also distinct phenotypes:
  (viable; copies the reference; copied by the reference; steps per self-copy in bins of 10;
  product length bin).
- **Copy time:** steps per exact self-copy of each reference (needed for the generation matching
  in section 4).

**Stop rule:** proceed to L2 only if the 36 languages span at least a **3x** range in single-mutant
robustness or in reachable code-skeleton variety; otherwise stop and report, to widen the family.

## 4. Stage L2: evolution on a spread of languages (GPU)

**Choose 8 languages after L1, before any evolution** (in `experiments/lang/LANG_PLAN.md`):
classic; the York point (fine copy, otherwise classic); then the lowest and highest in robustness,
the lowest and highest in code-skeleton variety, and two near the middle. If a choice coincides
with one already chosen, take the next distinct language in rank order.

- **Worlds:** classic small world (125 x 100, `designs/base.conf` settings, `ENERGY 0`), compiled
  seed as the AGENT, Part B seeds k = 0..59 (the same in every language), one batch per language.
- **Generation matching:** log per world the cumulative exact copies placed and the population, and
  compute mean generations. Run every language to 2M steps, and any language whose median
  generations at 2M fall short of classic's at 2M further, up to 6M steps, until it matches.
  Report everything at **matched generations (primary)** and at matched steps (secondary), plus
  early survival (to 200k). A fast language (coarse copy) reaches classic's 2M-step generation count
  long before 2M steps: its matched-generation late window is then taken from inside its own 0–2M
  trajectory, while its step-matched window is still 1.5M–2M.
- **Per-language neutral null:** update `tools/neutral_null.py` to use the language's kernel
  (neighbour substitutions in its order, uniform insertions over its alphabet, deletions, 2 : 1 : 1)
  instead of uniform substitutions; window length and number of null replicates per world as Part A
  used, written into `LANG_PLAN.md` before L2.
- **Co-primary readouts, per world, in the late window** (the last quarter of the matched-generation
  horizon):
  - (a) sequence novelty above the null, as **real minus null**;
  - (b) **code-skeleton novelty**: new canonical skeletons among replicators (families.py
    clustering on skeletons) above the null, so label churn alone cannot count;
  - (c) Part B's functional-class census (F0–F3) at the end of the window.
  Also reported: QNN (per step and per generation), survival, families and turnover, structural
  transitions, median length.

## 5. Stage L3: finalists to 10M

Classic, and up to 3 languages that beat classic at L2 on (a) and (b) (one-sided unpaired
Mann-Whitney on surviving worlds, p < 0.05 uncorrected), continued to 10M steps (or the
generation-matched equivalent): the first 30 surviving worlds per language, or all survivors if
fewer. If none beats classic, continue classic, the York point and the top 2 by (b) anyway, so the
conclusion rests on 10M as Part B's rule requires. Late window at L3: the last 2M steps (or their
generation equivalent).

## 6. Decision rules (fixed now)

- **Positive control:** the York point should raise QNN over classic at L2 (per step and per
  generation). If it does not, first diagnose whether space, `ENERGY 0` or slower copying explains
  the difference from their well-mixed, energy-limited setting, before interpreting other arms.
- **Language lifts the ceiling:** a language beats classic at L3 on both (a) and (b) (one-sided
  unpaired Mann-Whitney on surviving worlds, Holm across finalists, p < 0.05), with code-skeleton
  novelty above its null in at least half its worlds; report (c) alongside. Sensitivity: the same
  test with extinct worlds scored 0, and Wilcoxon signed-rank on seeds surviving in both languages.
- **Evolvability predicts it:** Spearman correlation across the 8 L2 languages between each screen
  measure and (b), with 95% CIs. Descriptive with 8 points; 0.6 or more for code-skeleton variety is
  the pattern the hypothesis predicts.
- **Evidence against (within this family):** no language beats classic at L3 while the 8 span at
  least a 3x range in robustness or code-skeleton variety (the L1 threshold, so there is no
  inconclusive gap). State it as "languages in this family".

## 7. Gates (Stage L0)

- **Default unchanged:** every switch classic: byte-identical to main (CPU `smol`, smol-gpu,
  `smol-react` on the references).
- **CPU = GPU:** for each non-classic level of each axis, and for two combinations (`L_COPY 0`,
  `L_ARGS 1`, `L_LABEL 0`, `L_ORDER 1`; and `L_COPY 2`, `L_ARGS 1`, `L_LABEL 2`, `L_ORDER 1`):
  smol-gpu `--check` for 2,000 steps, and a 50k-step batch identical to CPU PHASED, on a compiled
  seed.
- **Resume:** CPU <-> GPU checkpoint resume exact with non-classic switches on.
- **Unit tests:** coarse `=` (end of template, `MAXLEN`, same-strand R and W, per-symbol mutation);
  fine `=` and `+X` (all four targets, both sides, every mutation case including the deletion rule
  above, `MAXLEN`); block arguments including non-letter arguments; x clamping; the 34-symbol table
  reproducing the classic 33-symbol table; mutation neighbours in both orders.
- **Rejections:** the switches with `VESICLES 1` and the other options listed in section 1.
- **Compiler and viability:** each compiled reference checked as in section 2.

## 8. Deliverables and stops

Branch `lang`: the switches (CPU reaction code and smol-gpu phased kernel), `smol-screen`,
`tools/langc.py`, the per-language null, `docs/switches.md`; `experiments/lang/`: gates, screen
results, `LANG_PLAN.md`, evolution results; a findings section. On aida: own checkout, leave
validated builds alone. **Stop and report** if any gate or reference compilation fails; after a
clean L0 continue straight into L1, then stop with the screen results and the proposed 8 languages
before any evolution; stop again after L2 and after L3.
