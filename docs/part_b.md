# Part B: Breaking the single-resource ceiling

Working design document for Part B of the Stringmol / `smol` project. Part A (closed 1 Dec,
Findings 1–39) asked whether unmodified Stringmol (and close sequence-recognition variants)
keeps producing new kinds of replicator or settles and stops; under every condition tried it
settled after one or two structural transitions. Part B asks the generative half of the
original question in [README.md](README.md):

> **What minimal physical or ecological ingredient is missing from a string-copying chemistry
> so that it can keep producing new kinds of replicator, instead of settling into one ecology
> and stopping?**

---

## 1. Working hypothesis from Part A (why Part B changes the physics, not the opcodes)

Across Findings 1–39, every variation that tweaked copying mechanics, binding, recognition, or
scale left the same attractor intact: **selection maximises reliable copying output per binding
and ignores everything else**, with at most 1–2 structural transitions before the ecology
settles. (Early on that looks like "short and fast wins": the seed shrinks from 64 to ~30
symbols. But the processive replicators that came later are about twice as long, so the axis is
copying output, not shortness.)

Our hypothesis is that three structural constraints in baseline Stringmol explain why:

1. **One limiting resource (empty space), with free matter.** Copying creates symbols from
   nothing; decay is unconditional; cleaving or destroying a partner yields no resource. By
   competitive exclusion, fitness collapses to one scalar frontier (net placed exact copies per
   cell-step, minus parasite loss). Both spontaneous escapes seen in Part A — obligate
   partnerships in `STRANDCOPY` and processive amplification in classic Stringmol — are higher
   gears on that same axis.
2. **No endogenous niche construction.** Aside from sequence-specific parasitism (which Part A
   showed equilibrates into turnover or stalling rather than escalating into new kinds of
   replicator), the arrival of one replicator never creates a new physical or chemical resource
   that a different kind of replicator can live on.
3. **Nothing other than copying has a payoff.** There is no metabolism, no resource a
   product could unlock, and no catalysis that helps anyone, so a non-copying or structural
   product earns its maker nothing. That is why `gm` lost 40/40 to plain copiers, `cell` lost
   under `DAMAGE`, and `VERTICAL` + `SHADE` produced a smothering lid of stable junk rather
   than trees (Findings 8, 9, 11). (We do *not* claim that space prevents a maker from
   benefiting: on a grid with local reproduction, neighbours tend to be kin, and Findings 38
   shows a newcomer's fate depends on which family surrounds it. Compartments (B2) test the
   stronger, privatised form of that coupling.)

**The competing explanation: evolvability.** The language may be expressive enough but too
brittle to evolve into anything new: Stringmol programs have little neutral room (the copy core
of a hand-built self-replicator tolerated no single substitution at most positions, and a
60-round local search could not make it meaningfully more robust; exploratory, not kept). On
that view the ceiling is in the language after all, as a matter of how it evolves rather than
what it can express. Part B is designed to tell the two apart (section 4): if candidates that
change the physics produce new functional classes where the baseline control, run identically,
does not, the physics hypothesis gains weight; if every candidate stalls the same way, the
evolvability explanation does.

**Design rule for Part B:** Do not add "predator opcodes", "tree opcodes", or designed-in
organisms. Keep Stringmol's 7 opcodes (`$ % ^ ? } > =`) and change only one minimal physical
or ecological law per arm, directly targeting one of the three constraints above. Where a
candidate needs two changes (B1: an energy economy, then lysis on top), each change gets its
own arm so an effect can be attributed.

---

## 1a. Prior work on Stringmol at York, and how Part B relates to it

Read 2 Dec from the papers in `~/projects/stringmol/docs` (not in this repo). Part B is not the
first attempt to give Stringmol a resource; these are the points any write-up must cite.

- **Original Stringmol was energy-limited, per instruction.** In the well-mixed container model
  (Hickinbotham et al. 2010, ALife XII; Hickinbotham et al. 2016, *Artificial Life* 22: 49-75; RUTSAC
  worksheet 2011) a fixed amount of energy enters the container each step (25 units), every bind and
  every executed instruction costs 1 unit, unused energy carries over, molecules store none, and
  which molecules act is chosen at random. Carrying capacity is set by the inflow, the decay rate
  and the copy time, so longer molecules sustain smaller populations. The spatial grid model of
  Hickinbotham, Stepney & Hogeweg (2021), which `smol` reproduces, has no energy at all (`ENERGY 0`
  survives in its configs). B1 puts energy back in a different form: per cell rather than per
  container, a cost per symbol copied rather than per instruction, private tanks, and lysis.
  `E_STEP` (built, off) is the original per-instruction cost; it is the faithful fix if short
  replicators escape B1's per-symbol cost.
- **Energy inflow has a diversity sweet spot** (Hoverd & Stepney 2011, ECAL, as cited in the 2015
  paper; not read here): too little constrains exploration, too much removes the incentive. B1's
  calibration found survival strongly dependent on inflow, consistent with this.
- **Conservation of matter has been done** (Hickinbotham & Stepney 2015, ECAL, pp. 98-105).
  CoM-Stringmol gives each of the 33 symbols a fixed stock: copying draws from it, decay returns to
  it, and a copy of an exhausted symbol substitutes or deletes, so mutation comes from scarcity.
  Evolutionary activity (QNN) peaks at the stock level where cohorts can just maintain themselves;
  a genetic algorithm tuning each symbol's stock raised it further, often by making `=` scarce. B1
  differs in conserving one energy currency (not per-symbol matter), in space, and in adding lysis;
  B3's several substrates are closer to CoM's per-symbol stocks and must be positioned against it.
- **Finer-grained instructions raise evolutionary activity** (2016, section 7.2): splitting `=` into
  `=+A+B` (copy, then separate increments) raised QNN strongly over 1,000 runs per arm
  (p ~ 1e-65, effect size 0.72). This is direct evidence for the language side of section 1's two
  explanations (evolvability), from Simon's own group. A granular instruction set is therefore the
  natural language-side candidate if B1-B3 stall the same way.
- **Proposals that anticipate B1:** a "curator" molecule that binds others and breaks them into
  pieces (2016, section 8.2.3), which lysis implements in the physics, and an instruction that
  branches on available energy (8.2.2), not yet tried here.
- **Earlier observations that match Part A and B1 results:**
  - parasite evasion by a strain that is always the template, never the copier, so the parasite
    cannot use it (Clark et al. 2011, ECAL): the cheap compatibility change behind our turnover;
  - evolution concentrated in binding sites while the copying program is preserved (2010): our
    frozen machine and label hitchhiking;
  - hypercycles, pairs that cannot copy themselves but copy each other (30 of 1,000 trials, 2010;
    defined formally in Stepney & Hickinbotham 2021, ALife): the same thing as our obligate
    partnerships (F2) from Part A's copy-strand chemistry;
    B1's lysis-funded families, in which no species copies itself, are hypercycle-like;
  - double-length chimeras from a misplaced cut (2010's "macro-mutation"): the `HOB` + copy victims
    in B1's s18018.
- **Their standard measure is QNN** (quantitative non-neutral evolutionary activity; Droop &
  Hickinbotham 2012): the sum over species and time of squared rises in each species' share. It
  separates selective sweeps from slow drift better than sequence novelty, so it is reported for
  Part B alongside the functional census (`experiments/part_b/b1_qnn.py`), mainly for comparability
  with York's results. It counts replacements, not kinds: turnover among equivalent variants scores
  high and a single lasting new class scores low after its sweep, so it is not a success criterion.

## 2. Operational definition of success (before running anything)

Part A showed that sequence-family novelty measures churn and time-shift lag measures
coevolutionary turnover — neither measures whether **new kinds of replicator** are being
produced. In Part B, every candidate is scored by a **functional-class census** and a **ladder
test**.

### Functional classes

| Class | Name | Operational definition (script-measurable) |
|---|---|---|
| F0 | Simple autonomous copier | Copies kin (1 copy/binding, copy ops/symbol < 1.5), autotrophic |
| F1 | Self-scanning copier | Autonomous copier with $\ge 1.5$ copy ops per product symbol |
| F2 | Obligate 2-way partnership (hypercycle) | Reciprocal cross-copying pair with ~0 self-copying; removal of either collapses the partner. The pair test is Stepney & Hickinbotham's (2021) two-member hypercycle; the removal test adds the in-world check their lab definition leaves out |
| F3 | Processive amplifier | $\ge 3$ exact copies per single binding in `smol-react --self`, counted as net gain |
| F4 | Lytic predator (B1) | Obtains $\ge 50\%$ of its copying energy from partner-cleavage lysis and persists alongside prey |
| F5 | Scavenger / detritivore (B1) | Obtains $\ge 50\%$ of its copying energy from lysing non-replicating fragments/debris rather than intact replicators |
| F6 | Defended / counter-predator prey (B1) | Autotroph that resists contemporary predators (e.g. binds as active or avoids cleavage), verified by swap against ancestral prey |
| F7-$k$ | Metabolic specialist, level $k \ge 1$ (B3) | Obtains $\ge 50\%$ of its copying energy from an endogenously produced substrate $C_k$ ($k \ge 1$) not supplied externally |
| F8 | Functional non-copying helper (B2) | Non-self-copying lineage maintained across compartment generations whose removal *reduces* compartment survival or division rate (causal knockout — distinguishes helper from parasite) |
| F9 | Higher-order ($n \ge 3$) cycle | Closed mutual-dependence graph of $\ge 3$ distinct functional roles, verified by single-role removals |

*(Parasites — non-copiers that are copied and reduce host population on removal — are logged
separately as ecological load, not counted as a new kind of replicator.)*

**Net gain, always.** Every class that involves copying is scored on net gain: more exact
copies come out of a reaction (products plus surviving active and passive, `smol-react
--final`) than went in. A molecule that merely cuts itself loose and is destroyed (2 in,
2 out) is not a copier; an automated search for robust self-replicators found exactly that
loophole within a few rounds.

### Primary criteria ("the ladder test")

A candidate breaks Part A's ceiling if, without the new roles being seeded, and with the
baseline control (section 4) showing no such class under the same seeds, sizes and lengths:

1. **New functional class:** At least one class beyond Part A's repertoire (F4–F9) arises
   spontaneously and holds $\ge 5\%$ of living molecules for $\ge 3$ consecutive 100k-step
   windows in $\ge 2$ independent small runs (or $\ge 10\%$ in a big run).
2. **Causal ecological coupling:** Removing the putative enabling class (prey for F4, producer
   $k-1$ for F7-$k$, helper for F8) produces the predicted collapse or fitness drop in a
   controlled intervention.
3. **Continuation beyond one jump (the real prize):** Does the arrival of the new functional
   class enable a *subsequent* functional class (e.g. F0 $\to$ F4 $\to$ F6/F5, or
   F7-0 $\to$ F7-1 $\to$ F7-2 $\to \dots$), or does it simply settle into a new 2-class
   equilibrium and stop?

---

## 3. The Candidates

Three orthogonal candidates, ordered from least designed-in structure to most, plus conditional
combinations only if single-axis diagnostics point to a specific missing interaction.

---

### Candidate B1: Conserved Energy + Lytic Digestion (`CELL_ENERGY`, `LYSIS`)

**Constraint targeted:** Free matter / single resource.  
**Core idea:** Copying costs conserved local energy supplied at a slow background trickle.
Living molecules therefore represent concentrated stores of energy (~thousands of steps of
local trickle). Stringmol *already has* an unused chemical action — cleaving the **partner**
(`%` with `p.side[F] == 0` in `src/reaction.rs`, which normal replication never uses because
normal copying cleaves `own` with `side[F] == 1`). Making partner-cleavage dissolve the
severed tail into energy for the active molecule turns an existing opcode into thermodynamically
consistent predation with zero new opcodes and zero hardcoded target motifs.

#### Exact rules

- **Cell energy pool:** Each grid cell `(x, y)` holds `E_cell >= 0`, initialized to `E_INIT`
  and capped at `E_MAX`. Every step, each cell receives `E_INFLUX` (autotrophic trickle) and
  undergoes slow conservative 4-neighbour diffusion (`E_DIFFUSE`, e.g. `0.05`), so empty cells
  feed neighbouring occupied cells while local depletion stays sharp.
- **Molecule energy tank (locked choice):** Each molecule carries a private tank `mol.energy >= 0`,
  initialized to 0 on birth and capped at `E_MOL_MAX` (e.g. `80.0`; excess spills into the
  molecule's cell `E_cell`, capped at `E_MAX`). This keeps harvested lysis fuel private to the
  predator while making well-fed predators richer targets for secondary predators.
- **Copying cost (`=`):** Writing one symbol costs `E_COPY = 1.0`. Energy is drawn first from
  the active molecule's private tank `own.energy`, then from its own cell `E_cell[own.x, own.y]`.
  - If available energy `< E_COPY`: `=` **stalls** (no symbol written, pointers `I`, `R`, `W`
    do not advance; pair remains bound while decay ticks normally). This avoids turning
    starvation into artificial truncation-mutation storms.
  - When a product fails placement (no empty neighbouring cell), `E_RETURN * product.len()`
    is returned to the active molecule's cell (dissipative loss `1 - E_RETURN` penalizes
    wasteful copying into a full grid).
- **Decay return:** When a molecule decays, `E_RETURN * mol.len() + mol.energy` returns to its
  cell (capped at `E_MAX`). With `E_RETURN < 1.0` (e.g. `0.85`), energy is strictly dissipative
  — no perpetual-motion cycle is possible.
- **Lytic digestion (`LYSIS 1`):** When `%` executes with `p.side[F] == 0` (cutting the
  *partner* strand, and in `STRANDCOPY` only when `nascent` is empty):
  - Instead of placing `partner[fpos..len]` as an intact product, the `k = len - fpos` severed
    symbols are **dissolved**: `partner` is truncated at `fpos` (if `fpos == 0`,
    `Outcome::PassiveDestroyed` frees the partner's cell immediately and also transfers
    `E_LYSIS * partner.energy` to `own.energy`), and the active molecule receives `E_LYSIS * k`
    into `own.energy` (with `E_LYSIS <= E_RETURN`, e.g. `0.85`).
  - Cutting `own` (`p.side[F] == 1`) is completely unchanged (normal product release).
- **Base chemistry (locked choice):** Classic Stringmol first (`STRANDCOPY 0`), because classic
  allows an active molecule to bind a prey, dissolve it (`^F` + `%`), and immediately copy
  *itself* (`side[R] == 1`) using the harvested fuel in a single reaction. Follow with
  `STRANDCOPY 1` later if warranted. Exact Rust implementation sketch and Stage 0 sanity gates
  are in [b1_sketch.md](b1_sketch.md).

#### Why it could work — and how it could fail

- **Expected regime calibration (Stage 0):** Choose `E_INFLUX` so the baseline seed survives
  reliably ($\ge 8/10$ seeds) yet the steady-state grid is genuinely **energy-limited**
  (occupancy ~40–70%, not space-saturated at 97%). Roughly: at `DECAY = 0.0005`, `L ≈ 30`,
  `1 - E_RETURN = 0.15`, dissipative burn is $\sim 0.0023$ energy/molecule/step, so
  `E_INFLUX ≈ 0.003–0.01` per cell/step puts carrying capacity squarely in the energy-limited
  zone while making a single 30-mer worth **3,000–10,000 steps** of local trickle.
- **Potential failure modes to watch for:**
  1. *Predator over-exploitation:* Predators arise and drive the whole 125×100 grid extinct.
     (Test in a larger 300×200 world if small worlds crash via predator-prey oscillation!)
  2. *Mutational barrier to `^F` + `%` + self-copy:* Predation might be viable once present but
     hard to reach from the seed. Diagnostic if Stage 1 is negative: hand-design a minimal
     lytic predator (like `designs/cross.txt` in Part A) and test whether it invades and
     coexists with evolved autotrophs — cleanly separating *accessibility* from *viability*.
  3. *Energy-saving shortening only:* Instead of evolving lysis, replicators simply shrink to
     minimal length to lower their energy budget and sit at a new short-and-fast optimum.
- **New logging:** Per-window totals in `energy.tsv`: mean `E_cell`, mean `mol.energy`,
  copy-energy from cell vs. from lysis, lysis events, symbols dissolved, and top species'
  fraction of copying funded by lysis.

---

### Candidate B2: Compartments / Protocells (`VESICLES`)

**Constraint targeted:** No privatization of public goods (Findings 8, 9, 11).  
**Core idea:** Replace the open 2D molecule grid with a 2D grid of dividing compartments
(stochastic corrector / protocells), running unmodified Stringmol reactions inside each
compartment. Now a molecule's descendants inherit its local molecular community as a unit,
and a compartment that crashes from parasites or decays dies as a unit.

#### Exact rules

- **Grid of compartments:** A toroidal grid of $V_x \times V_y$ slots (e.g. $40 \times 40 = 1,600$
  compartments), each empty or holding one vesicle containing a well-mixed bag of molecules
  (capacity `V_CAP`, e.g. `40` or `60` molecules).
- **Internal reactions:** Every step, each living molecule acts with exact `smol` rules
  (`reaction.rs`), except:
  - A free molecule chooses a free partner uniformly at random from the **same vesicle**.
  - Placed products go into the **same vesicle** (if count `< V_CAP`; reaching `V_CAP`
    triggers division).
  - Molecules inside a vesicle still decay at `DECAY`.
- **Division (locked choice):** When a vesicle reaches `V_CAP` molecules:
  - Any active bonds are broken cleanly (nascent strands flushed or discarded, matching
    `release()`).
  - Each molecule is assigned independently with probability 0.5 to daughter A (remains in
    current slot) or daughter B (placed in a random empty Moore-neighbour slot if any exist,
    otherwise overwrites a random Moore-neighbour vesicle). An empty daughter dies immediately.
- **Vesicle death:** Each occupied vesicle is cleared as a whole with probability `V_DECAY` per
  step (e.g. `0.0001`–`0.0005`).
- **Two clean sub-variants (run sequentially):**
  - **B2a — Pure compartments (zero extra chemistry):** Constant `V_DECAY`, tested on:
    1. Classic Stringmol seed (does group selection eliminate parasites, alter self-scan, or
       produce multi-species replicator sets?).
    2. `STRANDCOPY` seed (do 2-way partnerships evolve into 3+ member cycles or helper roles?).
    3. Direct re-test of `gm` vs. plain copiers (Part A Findings 8 showed `gm` lost 0/40 in
       open space despite 40/40 survival; does compartment-level selection flip the outcome?).
  - **B2b — Chemistry-coupled compartment durability (`V_DECAY_CHEM` / `V_DAMAGE`):**
    Scale each vesicle's death probability by the mean `DECAY_CHEM` stability weight of the
    molecules inside it (reusing `symbols::decay_weights` directly, across 3 independent
    `DECAY_CHEM_SEED`s so results aren't an artefact of one weight table).
    - *Why this fixes Findings 11 (`VERTICAL`):* In `VERTICAL`, tough non-copiers smothered the
      copiers beneath them. Inside a vesicle, a tough non-copier **directly lowers the death
      rate of the vesicle carrying it** — while overproducing it slows division, creating a
      genuine group-level trade-off between replication speed and durability.
    - Test directly whether evolution solves this via **1-species lengthening** (adding tough
      letter tails to the copier) vs. **2-species division of labour** (a fast copier + a tough
      non-copying structural helper, verified by knockout = Class F8).

#### Potential failure modes to watch for

1. **Fast-division tyranny:** Because division triggers at `V_CAP` molecules, vesicles full of
   the shortest, fastest copier divide fastest and overwrite slower cooperative vesicles —
   recreating "short and fast wins" at the vesicle level. (Diagnostic: check whether `V_DECAY`
   is too low relative to division time; division of labour only pays off when vesicle death or
   parasite-crash risk is a real selective pressure against bare fast copiers!)
2. **One-species compromise:** Under B2b, copiers simply evolve tough letters inside their own
   sequence rather than splitting into a separate helper species. (Still informative, and
   distinguishable immediately by the F8 knockout test.)
3. **Bottleneck extinction of obligate partners:** At `V_CAP = 40`, a 50/50 split gives ~20
   molecules per daughter — plenty to keep a 2-member partnership intact, but check whether
   rare 3rd-party helpers get stochastically lost at division unless `V_CAP` is larger (e.g.
   `60`–`80`).

---

### Candidate B3: Metabolic Cross-Feeding Web (`METAB`)

**Constraint targeted:** No endogenous niche construction.  
**Core idea:** Multiple diffusing chemical substrates $C_0, C_1, \dots, C_{K-1}$ ($K = 8$) live
on the grid, with **only $C_0$ supplied externally**. Copying costs energy (`E_COPY = 1.0`,
same stalling rule as B1, without partner-lysis so niche construction is isolated). Molecules
earn energy by catalyzing reactions $C_i \to C_j$, keyed by Smith-Waterman alignment of their
own sequence to fixed substrate signatures. Resource $C_1$ literally does not exist until a
$C_0$-consumer evolves and excretes it — directly testing whether Stringmol climbs a
multi-trophic ladder of coexisting specialists.

#### Exact rules

- **Chemical fields:** Each cell holds `K = 8` substrate levels `C[0..K]` (non-negative floats)
  plus local energy `E_cell` (or per-molecule `mol.energy`).
  - External inflow: `C[0] += INFLOW_0` per cell per step; `C[1..K]` receive **zero** external
    inflow.
  - Slow 4-neighbour diffusion (`C_DIFFUSE`) and washout (`C_WASHOUT`) on all `C[k]`.
- **Reaction graph (`METAB_SEED`):** Test the cleanest topology first — a **linear cascade**
  $C_0 \to C_1 \to C_2 \to \dots \to C_7$ (or a 2-branch DAG so parallel niches also exist).
  Each step $r: i \to j$ has a fixed random 5-letter signature $S_r$ (drawn from the 26 letters
  by `METAB_SEED`) and yields $\Delta E$ energy per unit converted.
- **Sequence-keyed catalysis (O(1) cached per species):**
  - Align a species' sequence against each $S_r$ using `src/align.rs` (cached by species ID,
    just like `bind_cache`).
  - Reaction $r$ is active if alignment score $\ge \theta$ (e.g. $\theta = 3.5$, roughly 4 of 5
    letters matching).
  - **Specialist-vs-generalist trade-off:** Catalytic rate on active reaction $r$ is
    $$k_r(s) = k_{\text{base}} \cdot \frac{\text{score}_r(s) - \theta}{\text{len}(s) \cdot n_{\text{active}}(s)}$$
    (or simply divided by $\sum_{r'} \max(0, \text{score}_{r'} - \theta)$ so carrying multiple
    motifs splits catalytic throughput across them, in addition to Stringmol's natural length
    penalty during copying).
  - Each step, a living molecule converts $\Delta C = \min(C_i, k_r(s))$ in its cell from
    $C_i$ to $C_j$ and credits $\Delta E \cdot \Delta C$ to `mol.energy` (capped at `E_MOL_MAX`).
- **Seeding:** Start with a baseline replicator carrying $S_0$ appended in its non-coding region
  (or seed with a tiny decaying basal energy trickle for the first 50k steps so $S_0$ evolves
  spontaneously — starting with $S_0$ present is cleaner and faster, since the question is
  whether $C_1, C_2, \dots$ specialists emerge from a $C_0$ world).

#### Potential failure modes to watch for

1. **Generalist monopoly:** One species packs $S_0 + S_1 + S_2$ into a single sequence and eats
   the whole cascade itself (no ecological diversification). That's directly measurable: count
   generalist species vs. distinct specialist guilds (F7-$k$).
2. **Stuck at level 0:** $C_1$ builds up, but mutating a 4-of-5 match to $S_1$ without breaking
   copying is too unlikely, or a $C_1$-specialist loses space competition to abundant $C_0$
   producers before reaching critical mass. (Diagnostic: inject a hand-built $S_1$ variant at
   low density into a $C_1$-rich evolved world — again separating *accessibility* from
   *ecological viability*!)
3. **Too "designed-in":** Because $S_0 \dots S_7$ are external lookup targets, B3 is less pure
   than B1 and B2. That is why B3 is ordered **third** — as a sharp benchmark test of whether
   explicit multi-resource niche construction succeeds if B1 and B2 stall.

---

### Conditional Candidate B4 (only if B1–B3 point to a specific missing pair)

Do **not** launch combinations speculatively. Only build B4 if single-axis diagnostics identify
a concrete interaction gap, for example:
- **B1 + B2 (Energy + Lysis + Compartments):** if B1 predators crash open grids into extinction
  or if B2 compartments stabilize cooperation without generating ongoing ecological novelty.
- **B2 + B3 (Metabolic Cross-Feeding + Compartments):** if B3 cross-feeders cannot coexist in
  open 2D space, or to test whether compartments evolve internal multi-enzyme consortia.

### Why `VERTICAL` (Findings 11) is not a top-tier Part B candidate

Findings 11 showed that `VERTICAL` + `SHADE` + `DECAY_CHEM` failed because nothing tied a
molecule's reproductive success to the vertical structure it sat under. Candidate **B2b**
directly tests that exact coupling hypothesis (tough structural molecules protecting their own
lineage) without the geometric edge cases of falling columns and undirected placement. Revisiting
spatial morphology only makes sense *after* B2b shows whether coupled structural roles evolve
at all.

---

## 4. Execution protocol & anti-drift stop rules

Every candidate follows the same 3-stage pipeline, with a short pre-committed plan file before
Stage 1 runs.

**Controls in every stage.** Every screen includes an arm of unmodified Stringmol with the same
seeds, world sizes and run lengths, and for a candidate with more than one change, an arm with
each change alone (B1: `CELL_ENERGY` without `LYSIS`). Part B is also the test of the Part A
ceiling, and only a direct comparison with the baseline can show it.

**Run length.** The baseline's own processive transition came at 3–4.5M steps (in one big run of
four), and small worlds rarely made it at all. So a 2M screen can find things but cannot rule
them out: a candidate is only recorded as negative after at least part of its screen (e.g. 10
small runs and the big run, plus matching controls) has reached 10M steps.

1. **Stage 0 — Sanity & calibration (~1–2 hours):**
   - Switch-off byte-identity check against baseline `smol`.
   - Conservation / no-exploit check (e.g. total energy accounting in B1/B3; molecule-count
     conservation across division in B2).
   - 10 seeds × 200k steps: verify baseline seed survives ($\ge 8/10$) and the new constraint
     actually binds (energy-limited carrying capacity in B1/B3; non-trivial vesicle turnover in
     B2).
2. **Stage 1 — Discovery screen (~1–2 days on `aida`):**
   - 20–40 small runs to 2M steps (`SPECIESFORGET 1`, `OFFSPRINGLOG 1`, `GZIPLOGS 1`) + 1–2
     larger runs to 5M steps (e.g. 300×200 grid for B1/B3; 80×80 vesicles for B2), each with
     its matching control arms.
   - A subset (e.g. 10 small runs + the big run, and their controls) continued to 10M before
     any negative is recorded.
   - Automated functional-class census (F0–F9, net gain) every 100k–200k steps.
3. **Stage 2 — Decision gate:**
   - **If a new functional class (F4–F9) meets the ladder threshold:** run causal knockout /
     removal verification, then extend winners to test whether a *further* functional class
     emerges (does the ladder keep climbing, or stop at 2?).
   - **If zero runs produce a new functional class by 10M:** run **one** focused 1-day mechanistic
     diagnosis (accessibility vs. viability via a single hand-built test mutant, as in
     Findings 34), record the negative cleanly in `findings.md`, and **move to the next
     candidate**. No multi-week parameter sweeps or fine-grained dissection of neutral drift.

---

## 5. Recommended sequence (Part A closed 1 Dec)

1. **Implement & run B1 (Energy + Lysis)** first — smallest diff to `src/world.rs` and
   `src/reaction.rs`, zero new opcodes, pure thermodynamic physics, highest chance of genuine
   emergent trophic diversification (autotrophs $\to$ predators $\to$ defended prey / scavengers).
2. **Implement & run B2 (Compartments: B2a then B2b)** second — directly resolves Part A's
   public-goods / `gm` / `VERTICAL` bottleneck using pure Stringmol chemistry.
3. **Implement & run B3 (Metabolic Cross-Feeding)** third — cleanest benchmark test of
   multi-step niche construction ($C_0 \to C_1 \to C_2 \dots$) if B1 and B2 still settle at
   1–2 classes.
