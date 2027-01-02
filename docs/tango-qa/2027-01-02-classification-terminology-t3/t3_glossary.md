Names as of Step T 3 (Topic 8, reaction classification terminology; not yet frozen).

- **"Was"** gives the old name where it differs.
- **Primitives** have a short prose meaning and a pointer to their full definition:
  - zymespec_defs.txt (the library, with S&H 2021 equation numbers);
  - zpa15_vocab.txt (ZPA 15);
  - t3_vocab.zspec (trim).
- **The library files still use the old names** until the next unfreeze of the Book.
- **Languages:** ZS = ZymeSpec, ZP = ZymePlan, ZC = ZymeCode. A name defined in ZS keeps its meaning in ZP and ZC.
- **Positions** within a strand are front, mid and tail (never head, back or last). A kind named by a position
  names the position **affected**: lost, released or read.

Categories:

- **root**: the core of a name; a digit 1/2 after it names the strand acted on.
- **kind -k**: one of a family that together covers a root.
- **qualifier q-**: adds a condition.
- **operator**: changes the shape or negates; written first.
- **value**: a partition value.
- **operation**: a ZymePlan action.
- **plan**: a ZymePlan definition.
- **alias**: a short name for a compound.

Static rules (adopted at T 3):

- **M:** mutual- only on roots with digits.
- **D:** a root has digit forms or an undigited ordered form, never both.
- **B:** brackets whenever ∧ and ∨ mix.
- **H:** no hyphens inside roots.
- **O:** operators first, scoping over everything to their right; qualifiers follow in refinement order, the latest
  leftmost.

### Operators

| name | lang | definition | was |
|---|---|---|---|
| r(X, Y), the pair form | ZS | r2(X ⋗ Y) ∨ r1(Y ⋗ X) if r has digits, else r(X ⋗ Y) ∨ r(Y ⋗ X) | separate definitions (repl, jumper, chimera2, make, harm2) |
| mutual-r(X, Y) | ZS | r(X, Y) ∧ r(Y, X) (rule M) | mutual-repl |
| no-r | ZS | ¬r | no-bind, no-product |
| minimal-p(S) | ZS | p(S), and no proper subset T ⊂ S has p(T) | the minimality clause of autocat |
| class formula (f ∧ g)(args) | ZS, ZP, ZC | f(args) ∧ g(args); likewise ∨ and ¬ (rule B) | T 1's "·" |
| {k₁, …, kₙ} | ZS, ZP | every kind kᵢ occurs among the products, and no other kind does | ZPA 15's all- and has- forms |

### Qualifiers

| name | lang | definition | was |
|---|---|---|---|
| clean-r(A ⋗ B) | ZS | r ∧ intact1 ∧ intact2 | |
| new-r | ZS | r, and the product r is about is neither A nor B | new-prod (new-product); library chimera (new-chimera) |
| cross-r(A, B) | ZS | mutual-r with the strand-2 form both ways: r2(A ⋗ B) ∧ r2(B ⋗ A) | cross-hypercycle; mutual-conv → cross-conv |
| pseudo-hypercycle(A, B) | ZS | hypercycle ∧ repl1(A ⋗ B) ∧ repl1(B ⋗ A) ∧ ¬repl2(A ⋗ B) ∧ ¬repl2(B ⋗ A) | |
| competitive-r(A, B) | ZS | r ∧ harm(A, B; A) ∧ harm(A, B; B) | |
| virulent-parasitic(P, R) | ZS | parasitic(P, R) ∧ harm(P, R; R) | virulent(P, R) |
| obligate-hyperparasite(H, P, R) | ZS | hyperparasite(H, P, R) ∧ ¬repl(P, P) | |

### Kinds

Each family covers its root: the root implies the disjunction of its kinds. "(checked)" means the covering law
holds in the ZymeSpec checker (t1_laws.zspec, t3_laws.zspec).

| root | kinds | lang | meaning of the kinds | covering |
|---|---|---|---|---|
| product | -one, -two, -three, -many | ZS | exactly 1, 2, 3, or ≥ 4 released strands | by definition |
| repl2 | -synth, -nosynth, -conv | ZS | the extra B is released and the total length grows / does not grow; or A is converted into B | (checked as -copy / -release / -conv) |
| repl2 | -copy, -release | ZP | the extra B is a copy / is original material | |
| jumper1, jumper2 | -synth, -nosynth | ZS | the total length grows / does not grow | (checked) |
| split1, split2 | -tail, -front | ZS | the tail / the front is released; the strand keeps the rest | (checked, as cleave1) |
| trim1, trim2 | -tail, -front, -ends | ZS | the tail / the front / both ends are lost, wherever they go | (checked) |
| scan1, scan2 | -all, -front, -mid, -tail | ZP | which stretch of the strand was read | M3 L4 |
| whole1/2, part1/2, chimera (product kinds) | -copy, -orig | ZP | the product is a copy / is original material (B¹ / B₂ in the textual form) | by definition |
| write (operation) | append, overwrite | ZP | where the write starts: at the strand's end / inside it | by definition |
| split (operation) | -whole | ZP | the split is at the strand's start, so the whole strand is released | |
| append₁₁split₁ (plan) | -part, -run, -shed | ZP | only part is copied; the copy runs on into itself; the split falls before the copy | ZPA 5 families |

### Reaction roots (ordered, A ⋗ B)

| name | lang | definition | was |
|---|---|---|---|
| react | ZS | primitive: A and B bind and react (S&H 6) | |
| product | ZS | primitive: at least one strand is released (S&H 20) | |
| clean-react | ZS | react ∧ intact1 ∧ intact2 (checked ≡ self-pres) | self-pres (kept as an S&H alias) |
| self-mod | ZS | react ∧ ¬clean-react (checked) | kept as an S&H alias |
| null | ZS | clean-react ∧ no-product (S&H 23) | |
| new-product | ZS | product, with some product neither A nor B (S&H 25) | new-prod |
| gain(A ⋗ B; Z) | ZS | primitive: more Z after than before | |
| harm(A ⋗ B; Z) | ZS | primitive: Z is a reactant, and there is less Z after | |
| produces(A ⋗ B; Z) | ZS | primitive: Z is among the products | |
| repl1, repl2 | ZS | gain(A ⋗ B; A), gain(A ⋗ B; B) (checked) | |
| intact(A ⋗ B; Z) | ZS | primitive: reactant Z survives unchanged | |
| intact1, intact2 | ZS | strand 1 / 2 survives unchanged | a-kept, b-kept |
| kept1, kept2 | ZP | strand 1 / 2 is unchanged and not read | M3 "A unchanged" |
| scan1, scan2 | ZP | the strand is read by an identity overwrite, so its value is unchanged; intact1 ≡ kept1 ∨ scan1 | M3 "A scanned" |
| conv(A ⋗ B; Z) | ZS | primitive: a reactant becomes Z | |
| conv1, conv2 | ZS | conv(A ⋗ B; B): A becomes B; conv(A ⋗ B; A): B becomes A (checked) | |
| jumper1, jumper2 | ZS | the strand is changed and also appears among the products (S&H 37–38) | |
| split1, split2 | ZS | the strand is split in two, and one piece is released | cleave1, cleave2 |
| trim1, trim2 | ZS | the strand becomes a proper, non-empty piece of itself, wherever the rest goes; split1-tail ⇒ trim1-tail (checked) | a-cut, b-cut (T 1–2: cut1-tail) |
| trunc1 | ZS | alias: trim1 ∧ ¬split1. The library's trunc1 also allows A′ = A (checked), so the alias fixes it | trunc1 |
| grow1, grow2 | ZS | the strand gains (a copy of) part of its partner at its tail | a-grown, b-grown |
| rearrange1, rearrange2 | ZS | the strand loses its tail and gains part of its partner | a-rearranged, b-rearranged |
| destroy1, destroy2 | ZS | the strand becomes ⊥ | a-destroyed, b-destroyed |
| whole1, whole2; part1, part2 | ZS | product kinds: all of strand 1 / 2; a proper piece of it | all-whole-a, part-b, … |
| chimera | ZS | a product joins a stretch of strand 1 and a stretch of strand 2 | ZPA 15's has-chimera |
| new-chimera | ZS | chimera, with the join neither A nor B | library chimera |
| copy (noun) | ZP | a product, or a subunit, that is necessarily a copy of (part of) A or B: it carries a copy path, B¹ | |
| copy, release (values) | ZP | some product has a -copy kind / none does | copy-out, release-out |
| overrun2, rotate1 | ZS | primitives (library, Step 2) | |
| synth | ZS | primitive: the total length grows | |
| net(A ⋗ B; N), net-one(A ⋗ B; Z) | ZS | the net change is N / is exactly one more Z | net1 |
| init1, init2 | ZC | strand 1 / strand 2 began the encounter (ZPA 1) | |

### Network roots

| name | lang | definition | was |
|---|---|---|---|
| mutual-repl(A, B) | ZS | repl(A, B) ∧ repl(B, A) (S&H 43) | |
| hypercycle(A, B) | ZS | mutual-repl(A, B) ∧ ¬repl(A, A) ∧ ¬repl(B, B) (S&H 47) | |
| parasitic(P, R) | ZS | repl(R, P) ∧ ¬repl(P, R) (S&H 50) | |
| para1(P, R), para2(P, R) | ZS | repl1(P ⋗ R) ∧ ¬repl(P, R); repl2(R ⋗ P) ∧ ¬repl(P, R) (S&H 55–56) | |
| hyperparasite(H, P, R) | ZS | parasitic(H, P) ∧ parasitic(P, R) ∧ ¬repl(R, H) | |
| autocat(S) | ZS | every member is made by a pair in S, and none replicates itself | autocat0 |
| minimal-autocat(S) | ZS | the minimal form of autocat | autocat |
| convkept(Y; S) | ZS | Y is made in S only by conversion | conv-maintained |
| convcoupled(X, Y) | ZS | as the library's definition | conversion-coupled |
| selfmain(X; C) | ZS | as the library's definition | self-provisioned |

### Operations (ZymePlan actions; the Book changes at its next unfreeze)

| name | definition | was |
|---|---|---|
| write | R's material is written at W: the general operation, for definitions that don't care where it starts | copy (the action) |
| append | a write that starts at the end of a strand, so the strand grows | copy to X.end, with W at the end |
| overwrite | a write that starts inside a strand, replacing its subunits. It may run past the end and then also grows the strand. A scan is an identity overwrite | copy, with W inside |
| split | the strand is split at F, and the piece from F on is released as a new product | cleave |

### Plans

A plan is named by its operations in order. Each operation carries its strands as subscripts (ASCII: digits):

- a write carries source then target: append₂₁ is "append a copy of (part of) strand 2 onto strand 1";
- a split carries the strand split.

| name (ASCII) | the plan | was |
|---|---|---|
| append₂₁split₁ (append21split1) | X appends a copy of Y and splits it off: X ⋗ Y → X , Y , Y¹ | copyoff |
| append₁₂split₂ (append12split2) | Y appends a copy of X and splits it off | copyback, ZPA 5 mirror copyoff(B, A) |
| split₂ (split2) | X splits Y after its front subunit: X ⋗ Y₁+Y₂ → X , Y₁ , Y₂ | plan virulent |
| split₁ (split1) | strand 1 is split, releasing its tail | ZPA 5 release |
| split₁-whole, split₂-whole | all of strand 1 / 2 is released unchanged | releaseall(A, B), releaseall(B, A) |
| append₁₁split₁, append₂₂split₂ | a strand appends a copy of itself and splits it off; kinds -part, -run, -shed | autocopyoff and variants |
| overwrite₁₁split₁ | the same, with the write starting over strand 1's tail | autocopyoff-over |
| split₁append₂₁ | strand 1 releases its tail, then appends a copy of all of strand 2 | retail(B, A) |
| split₁append₁₁ | strand 1 releases its tail, then appends a copy of its front | shed-regrow |
| overwrite₁₁ | an identity overwrite of part of strand 1 | scan |
| overwrite₁₁append₂₁split₁ | a scan of strand 1, then append₂₁split₁ | scancopy |
| append₂₁append₁₂ | X appends a copy of Y, then Y appends a copy of that copy: X ⋗ Y → X+Y¹ , Y+Y^{1,1} | recopy |
| append₂₁split₁split₂ | append₂₁split₁, then Y is split | copycut |
| copyall, twocopy, founder, park, regrow-over | to be renamed once their operations are checked | |

### Aliases (kept)

| name | definition |
|---|---|
| replicase | clean-react ∧ product-one ∧ {whole2}, i.e. A ⋗ B → [A, B, B] (checked) |
| self-replicase | clean-react ∧ product-one ∧ {whole1}, i.e. A ⋗ B → [A, B, A] (checked); was self-copier (see issue 5) |
| scan-replicase | replicase ∧ scan1-all: A ⋗ B → A¹ , B , B¹ |
| blind-replicase | replicase ∧ kept1: A ⋗ B → A , B , B¹ |
| tailswap2 | rearrange2 ∧ {part2-orig}: strand 2's tail is replaced by a copy of strand 1's (approximate, not checked) |
| self-pres, self-mod | S&H names: clean-react; react ∧ ¬clean-react |
| trunc1 | trim1 ∧ ¬split1 |
