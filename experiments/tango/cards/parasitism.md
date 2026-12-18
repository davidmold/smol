# Property card (pilot): machinery parasitism vs catalytic self-copying

*17 Dec 2026. Pilot card for Susan, in the style of Stepney & Hickinbotham (2021), "What is a Parasite?
Defining reaction and network properties in an open ended automata chemistry" (ISAL 2021,
`stringmol/docs/isal_a_00413.pdf`). No new
Stringmol runs: the examples come from the Tango confirmatory runs (`t2c`, 2M steps), the dynamics
from their `exec.tsv` (EXECLOG). The executor-aware definitions and the dynamics labelling are our
own construction (exploratory).*

The 2021 parasite clause has two branches, para2 and para1 (eqns 55, 56). In Stringmol as run in
Tango they correspond to two different mechanisms:

- **machinery parasitism:** the parasite P is copied by its partner R's code;
- **catalytic self-copying:** P copies itself with its own code, and R only binds.

The 2021 definitions are outcome-only, so they cannot tell these two apart. They line up with the
branches only while the code runs on string1 (section 1.3). Where it doesn't (the I0 pointer
setting, where I starts on the partner), para1 is machinery (section 3).

## 1. Definition

### 1.1 The 2021 definitions (notation as in the paper)

| symbol | meaning |
|---|---|
| A ⋗ B → [A′, B′] + L | A binds B as **string1** (A's alignment is the one execution starts on); the outputs are the two (possibly altered) reactants plus the list of products L |
| A ▶ B | A cannot bind as string1 with B |
| #X in […] | the number of instances of string X in a list |

The definitions, quoted from the paper:

- **eqn 29:** repl2(A ⋗ B) ≜ A ⋗ B → [A′, B′] + L, where #B in [A, B] < #B in [A′, B′] + L
  (string2 is replicated).
- **eqn 30:** repl1(A ⋗ B) ≜ … where #A in [A, B] < #A in [A′, B′] + L (string1 is replicated).
- **eqn 36:** repl(A ♦ B) ≜ repl2(A ⋗ B) ∨ repl1(B ⋗ A), read as "A replicates B".
- **eqn 50:** parasitic(P ♦ R) ≜ repl(R ♦ P) ∧ **¬repl(P ♦ R)**†, read as "P is parasitic on R".
- **eqn 55, para2** (the parasite P is string2): para2(P ♦ R) ≜ repl2(R ⋗ P) ∧ **¬repl(P ♦ R)**†.
- **eqn 56, para1** (the parasite P is string1): para1(P ♦ R) ≜ repl1(P ⋗ R) ∧ **¬repl(P ♦ R)**†.
- **eqn 57:** parasitic ≡ para1 ∨ para2. Unfolded (eqns 58, 59), ¬repl(P ♦ R) ≡ ¬(repl1(R ⋗ P) ∨ repl2(P ⋗ R)).

**† Counterfactual.** ¬repl(P ♦ R) says that *no* reaction of the pair, in either order, makes
more P→R copies. The paper calls these "counterfactual properties, explicitly required not to (be
able to) occur". This can't be read off the copies seen in a run, because a reaction that
never happened is not evidence that it cannot happen. Here it is tested in vitro (section 1.4). The
same applies to the ▶ terms in the paper's example pairs (eqns 51 and 54).

**Outcome-only.** repl1 and repl2 count strings in the outputs; nothing in them refers to the code
that ran. The paper says so: "We cannot tell where the replication code lies in either case
and the definition does not require it to be known. Whether or not A is the first string, whether
or not A carries the copying code, it is the 'catalyst' for B's replication." So:

- **para2** (R ⋗ P, P copied) is what a classical copying machine does to a template. But it also
  holds when the copy is built by P's own code, with I moved onto P's strand.
- **para1** (P ⋗ R, P copied) is the paper's "A can replicate itself … using some different second
  partner B as a kind of catalyst". It too also holds when R's code builds the copy, with I starting
  on R or moved onto it ("if A hijacks the copying code from its second partner").

### 1.2 Executor-aware version (our construction)

Take one observed reaction X ⋗ Y that makes a copy of P (with P = X or P = Y, and R the other one).

- **exec(X ⋗ Y → …)** is the strand the instruction pointer I is on when the copy instructions
  (`=` ops that write a symbol of the copy) run. This is EXECLOG's I code:
  - `a`: string1;
  - `p`: string2;
  - `m`: mixed (the copy ops ran on both strands);
  - `-`: no copy op.

  exec is a property of a single observed reaction. It is **not** counterfactual.
- **machinery(P ♦ R)** ≜ parasitic(P ♦ R) ∧ exec = R: R's code builds the copy of P.
- **catalytic(P ♦ R)** ≜ parasitic(P ♦ R) ∧ exec = P: P's code builds its own copy, and R is a
  bound partner (possibly also read).
- **par_mixed:** exec = m or -.

Both labels keep the 2021 parasite test, including the counterfactual ¬repl(P ♦ R)†, unchanged.
They only add *whose code ran* to it. A self-pair (P ♦ P) is never parasitic, because
parasitic(P ♦ P) = repl(P ♦ P) ∧ ¬repl(P ♦ P) is false.

### 1.3 Where the 2021 branches and the executor agree

| copied P is | executor is string1 (I code `a`) | executor is string2 (I code `p`) |
|---|---|---|
| string1 (**para1**) | P's code: **catalytic** (same/act) | R's code: **machinery** (other/pas) |
| string2 (**para2**) | R's code: **machinery** (other/act) | P's code: **catalytic** (same/pas) |

para1 = catalytic and para2 = machinery hold only in the first column. The second column is where
the 2021 branch and the mechanism disagree. Tango's I0 setting (I starts on the partner) puts every
reaction's code start in that column (section 3).

### 1.4 How the properties are evaluated here (conventions)

- **In vitro, per unordered pair:**
  - `smol-react … 1001 --compat --steptrace --pointers <IRWF>` (`cards/parasitism/invitro.py`),
    run once with each molecule initiating;
  - mutation 0, step limit 1001, MT19937 reseeded (4357) for each reaction;
  - X ⋗ Y "occurs" if a reaction with X as string1 has P(bind) > 0;
  - outputs = the two final strands + every product made;
  - repl1 and repl2 are counts > 1, OR-ed over the reactions with the same string1.
- **Differences from 2021.** The paper's in-vitro analysis takes binding probability 1. Here, any
  P(bind) > 0 counts, and each reaction is run once (one seed). In smol, string1 is decided by the
  binding alignment, and the initiator decides only ties. So a pair can give P ⋗ R whichever
  molecule initiates, with different outcomes, as in the catalytic example below.
- **In vivo, per copy:**
  - the branch is whether the copied species was the active (string1) or passive molecule;
  - the executor is the EXECLOG I code of that reaction (`exec.tsv`).

## 2. Mechanism: one traced example of each

Both reactions were re-run in vitro with smol-react (`--steptrace`; full traces in
`parasitism/trace_*.txt`, molecules in `parasitism/pair_*.txt`). They are drawn by
`parasitism/mechfig.py` from the trace, so the drawing is generated, not hand-placed.

**How to read the figures**

- **Strands.** String1 (own) is on top. The partner is below. Numbers above the cells are
  zero-based positions.
- **Execution.** Follow the blue arrows in step order (`s`). A return arc counts jumps back via
  `>`. An arrow between strands marks a `^A` toggle and gives the first step on the new strand.
  Blue shading marks instructions that ran. Look for **dark blue `=` cells** to see whose code made the copy.
  The key counts executions of `=`, including repeats.
- **Copy.** The orange line marks the template cells read by R. Aqua lines connect them
  to the corresponding symbols in the folded copy row. The copy grows on string1's tail.
  The key gives the actual read (R) and write (W) ranges.
- **Release.** The violet `%` cuts off the product marked by the violet bracket. The key gives
  the step and the cut position F.
- **Sources.** `mechfig.py` draws the PNG, SVG and standalone TikZ figures from the same coordinates.
  The table below each figure lists the main steps.

### 2.1 Machinery parasitism: orig I2R0W2F2 RND08

**Molecules:**
- R = 239280 `VS$LUBO^A>C$=?>QU$$BLUBO%}?HO` (29 symbols);
- P = 145588 `IF$LUBO^A>C` (11 symbols, no copy loop).

**In vivo:** this was the run's top late pair, with 46,773 copies of P after 1.5M (passive copied,
executor = active).

**In vitro**, in the 2021 notation:

- R ⋗ P → [R, P, **P**] (62 steps): repl2(R ⋗ P);
- P ⋗ R → [P, R] (19 steps, no product);
- P ▶ P and R ▶ R (P(bind) = 0).

So repl(R ♦ P) holds and ¬repl(P ♦ R)† holds: **para2(P ♦ R)**. P binds as string1 but makes
nothing, a case between the paper's eqn 51 (P ▶ R) and eqn 52 (P makes a new product). The executor
is R: all 11 `=` ops run with I on R, R reading P[0..10] and W writing R[29..39].

![R executes 11 copy instructions, reading P and writing a copy of P onto R’s tail.](parasitism/fig_machinery.png)

| step | instruction (strand[pos]) | effect |
|---|---|---|
| 0 | bind | P(bind) 1.000; I, W, F start at R[0]; R starts on P[0] (R0: starts on the partner) |
| 2–6 | `$LUBO` (R[2]) | F → R's end (29) |
| 7 | `^A` (R[7]) | I toggles to the partner, P[1] |
| 8–14 | `F$LUBO^` (P[1..7]) | P's own code runs; nothing is copied |
| 14 | `^A` (P[7]) | I toggles back to R[8] |
| 16–17 | `>C` (R[9]) | W → F (29, R's end) |
| 18 | `$` (R[11]) | F → I (11) |
| 19–49 | `=?>` (R[12..14]) ×11 | each `=` copies P[k] (R, partner) onto R[29+k] (W, own); `>` loops back via F |
| 50 | `?` (R[13]) | R at the end of P: skip `>`, leave the loop |
| 53–59 | `$$BLUBO` (R[17..23]) | F → 29 |
| 60 | `%` (R[24]) | cut at F = 29: product R[29..39] = `IF$LUBO^A>C` = P |
| 61 | `}` (R[25]) | end |

[SVG](parasitism/fig_machinery.svg) · [TikZ](parasitism/fig_machinery.tex) ·
[trace](parasitism/trace_machinery.txt)

**Nuance:** control passes through P's code before the copy. R's `^A` at step 7 moves I onto P,
P's own `F$LUBO^` runs (steps 8–14), and P's `^A` returns I to R. That code copies nothing, and the
copy loop `=?>` is R's. Under the executor definition this is machinery. A definition based on
"any of P's code ran" would call it mixed.

### 2.2 Catalytic self-copying: P16 I2R1W2F2 RND01

**Molecules:**
- P = 644944 `F=DPXI?SJYUVVDZHRGKVWFE$Z>B$BLUBO^B>C$==?UBO>?UBO>?UBO>$BUBO===U%}}AHOB`;
- R = 633141, the same with E for D at index 2 (both 71 symbols).

**In vivo:** this was the run's top late pair, with 6,969 copies of P after 1.5M (active copied,
executor = active).

**In vitro:**

- P ⋗ R → [P, R, **P**] (170 steps, P(bind) 0.646, P initiating): repl1(P ⋗ R);
- with R initiating, P is still string1: P ⋗ R → [P, R] (4 steps). R never gets string1 against P,
  so **R ▶ P**;
- P ⋗ P → [P, P] (4 steps, no product);
- R ⋗ R → [R, R, R] (170 steps). **R is a self-replicator; P is not.**

So repl(R ♦ P) holds (through repl1(P ⋗ R)), and ¬repl(P ♦ R)† holds: **para1(P ♦ R)**. This is
exactly the paper's eqn 54, P ⋗ R → [P, R, P] ∧ R ▶ P.

The executor is P. In all 170 steps no pointer is ever on R's strand: R is bound, but never read,
written or executed. P reads itself (R pointer locked to own, the R1 setting) and writes its copy on
its own tail.

![P executes 71 copy instructions on itself. No pointer visits the bound partner R.](parasitism/fig_catalytic.png)

| step | instruction (strand[pos]) | effect |
|---|---|---|
| 0 | bind | P(bind) 0.646; all four pointers start at P[16] |
| 7–8 | `$Z` (P[23]) | F → 0 |
| 9–10 | `>B` (P[25]) | R → F (0) |
| 11–16 | `$BLUBO` (P[27]) | F → 71 (P's end) |
| 17 | `^B` (P[33]) | no effect (R1: R is locked to its own strand) |
| 19–20 | `>C` (P[35]) | W → F (71) |
| 21 | `$` (P[37]) | F → I (37) |
| 22–155 | `==?UBO>` (P[38..44]) ×34 | two `=` per pass copy P[k] onto P[71+k]; `?UBO` tests R against `HOB` (P's tail); `>` loops back |
| 156–158 | `?UBO` ×3 (P[40], P[45], P[50]) | R has reached P[68] = `HOB`: each `?UBO` matches and skips its `>` |
| 159 | `$BUBO` (P[55]) | F → 71 |
| 164–166 | `===` (P[60..62]) | the last three symbols |
| 168 | `%` (P[64]) | cut at F = 71: product P[71..141] = P |
| 169 | `}` (P[65]) | end |

[SVG](parasitism/fig_catalytic.svg) · [TikZ](parasitism/fig_catalytic.tex) ·
[trace](parasitism/trace_catalytic.txt)

In 2021 terms, "R replicates P" here, and R is the "replicator". In mechanism terms, R is bound but
never read, written or executed in this reaction: P carries the copying code. In vitro, P's reaction
with a copy of itself binds and stops after 4 steps with no product, while R's reaction with itself
makes a copy of R (170 steps). We have not probed *why* P takes string1 against R; the trace shows
only that it does.

## 3. Dynamics: share of each over time, one run per condition

**Data:**
- **Runs:** one run per founder × condition, the first WORLD1 world alive at 2M by seed
  (`parasitism/runs.tsv`). orig has no I2R1W2F2 arm in t2c.
- **Copies:** every placed product of `exec.tsv` that is identical to one of its reactants (an
  exact copy) is labelled by the copied species and its partner. Copies are counted in 100k-step
  windows.
- **In-vitro coverage:** pairs were tested per window, the most-copied unordered non-self pairs
  covering 95% of the window's non-self exact copies. That is 855,593 distinct pairs across the 12
  runs. The rest are "untested".

**Labels:**
- self-pair (same species, never parasitic);
- mutual (repl both ways in vitro);
- not reproduced in vitro (repl(R ♦ P) fails in the single in-vitro run);
- the three parasitic labels from section 1.2.

**Code** (`cards/parasitism/`):
- `dyn_extract.py`: exec.tsv to per-window counts;
- `dynamics.py`: `needs` and `classify`;
- `invitro.py`;
- `plotdyn.py`.

The large intermediates (`invitro.tsv.gz`, the per-run extracts) are on aida in
`~/gpuruns/tango/cards/parasitism/`.

![dynamics](parasitism/fig_dynamics.png)

Shares are of exact copies per 100k window. Per-window values are in `parasitism/dynamics_series.tsv`.

### 3.1 Late shares (1.5M to 2M) and the branch × executor cross-tab

Shares of exact copies; the last four columns are shares of the parasitic copies. Source:
`parasitism/dynamics_late.tsv`.

| founder | cond | world | machinery | catalytic | mixed | mutual | not repl | self-pair | untested | para1 = catalytic | para1 = machinery | para2 = machinery | para2 = catalytic |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| P16 | I2R0 | RND06 | 0.209 | 0 | 0 | 0.720 | 0.020 | 0 | 0.050 | 0 | 0 | 1.000 | 0 |
| P16 | I2R1 | RND01 | 0 | 0.189 | 0 | 0.082 | 0.003 | 0.712 | 0.014 | 0.999 | 0.001 | 0 | 0 |
| P16 | I2R2 | RND01 | 0 | 0.268 | 0 | 0.077 | 0.017 | 0.619 | 0.019 | 0.999 | 0 | 0 | 0 |
| S16 | I2R0 | RND08 | 0.254 | 0 | 0 | 0.394 | 0.048 | 0.268 | 0.037 | 0 | 0 | 1.000 | 0 |
| S16 | I2R1 | RND01 | 0 | 0.231 | 0 | 0.049 | 0.006 | 0.699 | 0.015 | 1.000 | 0 | 0 | 0 |
| S16 | I2R2 | RND01 | 0 | 0.182 | 0.001 | 0.106 | 0.007 | 0.687 | 0.016 | 0.986 | 0 | 0.001 | 0.005 |
| orig | I2R0 | RND08 | 0.340 | 0 | 0.002 | 0.309 | 0.001 | 0.314 | 0.034 | 0 | 0 | 0.994 | 0 |
| orig | I2R2 | RND01 | 0.246 | 0 | 0.063 | 0.123 | 0.004 | 0.540 | 0.023 | 0.001 | 0 | 0.794 | 0 |
| sr4 | **I0R1** | RND01 | 0.196 | 0 | 0 | 0.050 | 0.030 | 0.710 | 0.014 | 0 | **0.998** | 0 | 0.002 |
| sr4 | I2R0 | RND03 | 0.191 | 0 | 0 | 0.079 | 0.002 | 0.713 | 0.014 | 0 | 0 | 1.000 | 0 |
| sr4 | I2R1 | RND01 | 0.010 | 0.033 | 0 | 0.221 | 0.034 | 0.686 | 0.016 | 0.762 | 0.001 | 0.237 | 0 |
| sr4 | I2R2 | RND01 | 0.025 | 0.029 | 0 | 0.272 | 0.294 | 0.347 | 0.033 | 0.543 | 0 | 0.455 | 0 |

The remaining parasitic share is par_mixed: orig I2R2 0.205 (para2), S16 I2R2 0.008, orig I2R0
0.005.

#### Summary of the 12 runs

Numbers from `parasitism/dynamics_series.tsv` (20 windows of 100k steps per run) and
`parasitism/dynamics_late.tsv` (1.5M–2M). One run per cell; no tests.

- **By condition** (shares of exact copies):
  - **I2R0** (R starts on the partner; P16, S16, orig, sr4): machinery is 0.13–0.38 of exact
    copies in every 100k window. Catalytic is at most 0.002 and par_mixed at most 0.027 (P16) in
    any window.
  - **I2R1** and **I2R2** for P16 and S16: catalytic is 0.14–0.36 per window (P16 I2R1: 0.334 in
    the first window, 0.173 in the last). Machinery is at most 0.006 per window (S16 I2R2), except
    P16 I2R2's first window (0–100k), where it is 0.087 (at most 0.0002 after that). par_mixed is at
    most 0.009 (S16 I2R2).
  - **orig I2R2:** machinery 0.18–0.44 per window; par_mixed is 0.006–0.139 in the windows ending
    1.6M–2M and at most 0.016 before.
  - **sr4 I2R1** and **I2R2:** machinery and catalytic are each at most 0.10 per window (late:
    machinery 0.010 / 0.025, catalytic 0.033 / 0.029). Late, self-pair and mutual copies are
    0.686 + 0.221 (I2R1) and 0.347 + 0.272 (I2R2); sr4 I2R2's "not reproduced in vitro" share is
    0.294 (see the caveats).
- **Branch and executor.**
  - sr4 I0R1W2F2: 0.998 of the parasitic copies are para1 (the copied P was string1) with the
    passive R as executor (machinery); para1 with P's code as executor (catalytic) is 0.000.
  - In the I2 runs, para1 copies are catalytic in ≥ 0.996 of cases wherever para1 is more than 1% of
    parasitic copies (P16 I2R1/I2R2, S16 I2R1/I2R2, sr4 I2R1/I2R2). In orig I2R0, the 0.6% of
    parasitic copies that are para1 are not catalytic.
  - para2 copies are machinery in every I2 run except orig I2R2 (0.795 machinery, 0.205 par_mixed)
    and S16 I2R2 (1.4% of parasitic copies are para2: 0.071 machinery, 0.571 par_mixed, 0.357
    catalytic, i.e. P's own code running on string2, same/pas).
- **Self-pair copying** (outside the parasite clause by definition) is 0 to 0.713 of exact copies
  late, above 0.5 in 8 of the 12 runs. Late, exact copies are 0.42–0.97 of placed products (sr4
  I2R2: 0.42); the rest are inexact products and are not labelled.

### 3.2 Cross-check against the confirmatory extract

The confirmatory extract's `m_self` is the share of exact copies whose executor is the copied
species. It is measured only over abundant copied species (≥ 1% of the population at the time
point), in 10k windows ending at 1.5M, 1.75M and 2M. Our nearest equivalent is the share of exact
copies with self-pair or exec = copied, from the same `exec.tsv`. It uses the 100k windows
containing those points and all copied species.

| run | m_self (extract) | this card (3 windows) | this card (late, all) |
|---|---|---|---|
| P16 I2R0 RND06 | 0.000 | 0.001 | 0.001 |
| P16 I2R1 RND01 | 1.000 | 0.999 | 1.000 |
| P16 I2R2 RND01 | 1.000 | 0.998 | 0.997 |
| S16 I2R0 RND08 | 0.327 | 0.251 | 0.271 |
| S16 I2R1 RND01 | 1.000 | 0.997 | 1.000 |
| S16 I2R2 RND01 | 1.000 | 0.988 | 0.990 |
| orig I2R0 RND08 | 0.326 | 0.305 | 0.315 |
| orig I2R2 RND01 | 0.592 | 0.473 | 0.478 |
| sr4 I0R1 RND01 | 0.883 | 0.716 | 0.714 |
| sr4 I2R0 RND03 | 0.863 | 0.710 | 0.714 |
| sr4 I2R1 RND01 | 1.000 | 0.945 | 0.949 |
| sr4 I2R2 RND01 | 1.000 | 0.812 | 0.815 |

The ordering agrees, and the extremes (≈ 0 and ≈ 1) match. In 11 of the 12 runs the extract is
higher than this card's 3-window value, by 0.001–0.188 (sr4 I2R2: 1.000 against 0.812); in P16 I2R0
it is lower (0.000 against 0.001). One possible source of the difference is the extract's abundance
filter (copies of rare species are left out); we have not checked this by applying the same filter
here.

## 4. Caveats

- **One run per cell:** this is a pilot card, not a test. Section 3 describes 12 worlds.
- **The counterfactual is tested once.** ¬repl(P ♦ R)† rests on a single in-vitro run of each
  order, mutation 0, from a single seed. A pair labelled parasitic could be mutual under another
  seed or partner state, since `$` label searches are stochastic. The "not reproduced in vitro"
  share (up to 0.29, sr4 I2R2) is an in-vivo copy that this single run did not repeat. It may come
  from stochastic search, from an in-vivo partner already altered by an earlier reaction, or from a
  timing effect on the grid. We have not investigated which.
- **The executor is decided by the copy ops only.** In the machinery example, P's code runs
  (steps 8–14) but copies nothing, and the label is machinery. A definition that counted any code
  on P's strand would differ there.
- **Branch is in vivo, parasitism is in vitro.** The 2021 branch and the executor come from the
  observed reaction (in vivo). The parasite test comes from the in-vitro pair. A copy is labelled
  with its own reaction's branch even if, in vitro, the pair also replicates P the other way round.
