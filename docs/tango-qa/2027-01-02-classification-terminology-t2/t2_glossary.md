Proposed names as of Step T 2 (draft; Topic 8, reaction classification terminology). "Was" gives the current
name where it differs. Primitives have a prose meaning and a pointer to their full definition: zymespec_defs.txt (the
library, with S&H 2021 equation numbers) or zpa15_vocab.txt (ZPA 15). Categories:

- **root**: the core of a name. A digit 1/2 after a root names the strand acted on.
- **kind -k**: one of a family of kinds that together cover a root.
- **qualifier q-**: adds a condition.
- **operator**: changes the shape or negates; written first.
- **value**: a partition value.
- **plan**: a ZymePlan definition.
- **alias**: a short name for a compound.

Languages: ZS = ZymeSpec, ZP = ZymePlan, ZC = ZymeCode. A name defined in ZS keeps its meaning in ZP and ZC.

### Operators

| name | lang | definition | was |
|---|---|---|---|
| r(X, Y), the pair form | ZS | r2(X ⋗ Y) ∨ r1(Y ⋗ X) if r has digits, else r(X ⋗ Y) ∨ r(Y ⋗ X) | separate definitions (repl, jumper, chimera2, make, harm2) |
| mutual-r(X, Y) | ZS | r(X, Y) ∧ r(Y, X); only for roots with digits | mutual-repl; library mutual-conv is cross-conv |
| no-r | ZS | ¬r | no-bind, no-product |
| minimal-p(S) | ZS | p(S) and no proper subset T ⊂ S has p(T) | the minimality clause of autocat |
| class formula (f ∧ g)(args) | ZS, ZP, ZC | f(args) ∧ g(args); likewise ∨ and ¬; brackets whenever ∧ and ∨ mix | T 1's "·" |
| {k₁, …, kₙ} | ZS, ZP | every kind kᵢ occurs among the products, and no other kind does | ZPA 15 all-/has- forms |

### Qualifiers

| name | lang | definition | was |
|---|---|---|---|
| clean-r(A ⋗ B) | ZS | r ∧ intact1 ∧ intact2 | (clean-repl2-copy) |
| new-r | ZS | r, and the product r is about is neither A nor B | new-prod (new-product); library chimera (new-chimera) |
| cross-r(A, B) | ZS | mutual form of r with the strand-2 form both ways: r2(A ⋗ B) ∧ r2(B ⋗ A) | cross-hypercycle; mutual-conv → cross-conv |
| pseudo-hypercycle(A, B) | ZS | hypercycle ∧ repl1(A ⋗ B) ∧ repl1(B ⋗ A) ∧ ¬repl2(A ⋗ B) ∧ ¬repl2(B ⋗ A) | unchanged |
| competitive-r(A, B) | ZS | r ∧ harm(A, B; A) ∧ harm(A, B; B) | competitive-pseudo-hypercycle |
| virulent-parasitic(P, R) | ZS | parasitic(P, R) ∧ harm(P, R; R) | virulent(P, R) |
| obligate-hyperparasite(H, P, R) | ZS | hyperparasite(H, P, R) ∧ ¬repl(P, P) | unchanged |

### Reaction roots (ordered, A ⋗ B)

| name | lang | definition | was |
|---|---|---|---|
| react | ZS | primitive: A and B bind and react (S&H 6) | |
| product | ZS | primitive: at least one strand is released (S&H 20) | |
| product-one, -two, -three, -many | ZS | kinds of product: exactly 1, 2, 3, or ≥ 4 released strands | one-product … four-or-more-products |
| clean-react | ZS | react ∧ intact1 ∧ intact2 (checked ≡ self-pres) | self-pres (S&H 9) |
| self-mod | ZS | react ∧ ¬clean-react (checked) | unchanged, or retire |
| null | ZS | clean-react ∧ no-product (S&H 23) | |
| new-product | ZS | product, with some product neither A nor B (S&H 25) | new-prod |
| gain(A ⋗ B; Z) | ZS | primitive: more Z after than before | |
| harm(A ⋗ B; Z) | ZS | primitive: Z is a reactant, and there is less Z after | |
| produces(A ⋗ B; Z) | ZS | primitive: Z is among the products | |
| repl1, repl2 | ZS | gain(A ⋗ B; A), gain(A ⋗ B; B) (checked) | |
| repl2-synth, repl2-nosynth | ZS | repl2 ∧ B released ∧ synth / ∧ ¬synth | repl2-copy, repl2-release |
| repl2-conv | ZS | repl2 ∧ conv(A ⋗ B; B) ∧ ¬produces(A ⋗ B; B) | |
| repl2-copy, repl2-release | ZP | repl2 ∧ copy, repl2 ∧ release (provenance) | new meaning |
| intact(A ⋗ B; Z) | ZS | primitive: reactant Z survives unchanged | |
| intact1, intact2 | ZS | strand 1 / 2 survives unchanged | a-kept, b-kept |
| kept1, kept2 | ZP | strand 1 / 2 unchanged and not read | M3 "A unchanged" |
| scan1, scan2 | ZP | strand read by an identity copy, value unchanged; intact1 ≡ kept1 ∨ scan1 | M3 "A scanned" |
| scan1-all, -front, -back, -mid | ZP | kinds of scan1: which stretch of strand 1 was read | M3 "A scanned: all" … |
| conv(A ⋗ B; Z) | ZS | primitive: a reactant becomes Z | |
| conv1, conv2 | ZS | conv(A ⋗ B; B): A becomes B; conv(A ⋗ B; A): B becomes A (checked) | |
| jumper1, jumper2 | ZS | the strand is changed and also appears among the products (S&H 37–38) | |
| jumper1-synth, jumper1-nosynth | ZS | jumper1 ∧ synth / ∧ ¬synth | jumper1-copy, jumper1-release |
| cut1-tail, cut2-tail | ZS | the strand loses its tail, wherever the tail goes | a-cut, b-cut |
| cleave1, cleave2 | ZS | the strand is cut and a piece is released | |
| cleave1-tail, -front | ZS | kinds of cleave1: it keeps its front / its back; cleave1-tail ⇒ cut1-tail | |
| grow1, grow2 | ZS | the strand gains (a copy of) part of its partner at its end | a-grown, b-grown |
| rearrange1, rearrange2 | ZS | the strand loses its tail and gains part of its partner | a-rearranged, b-rearranged |
| destroy1, destroy2 | ZS | the strand becomes ⊥ | a-destroyed, b-destroyed |
| whole1, whole2; part1, part2 | ZS | product kinds: all of strand 1 / 2; a proper piece of it | all-whole-a, part-b … |
| chimera | ZS | a product joins a stretch of strand 1 and a stretch of strand 2 | ZPA 15 has-chimera |
| new-chimera | ZS | chimera, with the join neither A nor B | library chimera |
| k-copy, k-orig, for k a product kind | ZP | kinds of a product kind: made by copying / original material (B¹ / B₂ in the textual form) | M3 "copy B whole", "orig B part" |
| copy, release | ZP | some product has a -copy kind / none does | copy-out, release-out |
| overrun2, rotate1, trunc1 | ZS | primitives (library Step 2) | |
| synth | ZS | primitive: total length grows | |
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
| minimal-autocat(S) | ZS | minimal form of autocat | autocat |
| convkept(Y; S), convcoupled(X, Y), selffed(X; C) | ZS | as the library's definitions | conv-maintained, conversion-coupled, self-provisioned (names to be decided) |

### Plans (ZymePlan)

| name | definition | was |
|---|---|---|
| copyoff2(X ⋗ Y) | X copies all of Y onto its own end and cuts the copy off | copyoff |
| copyoff1(X ⋗ Y) | X's copy is written onto Y's end and cut off Y | mirror copyoff(B, A) |
| cutoff2(X ⋗ Y) | X cuts Y after its first subunit and releases the tail | plan virulent |
| cutoff1(X ⋗ Y) | X is cut after its head and releases its tail | ZPA 5 release |
| releaseall1, releaseall2 | all of strand 1 / strand 2 is released unchanged | releaseall(A, B), releaseall(B, A) |
| autocopyoff1, autocopyoff2 | the strand copies itself onto its own end and cuts the copy off; kinds -part, -run, -over, -shed | autocopyoff(Y, X) and variants |
| retail1, retail2 | the strand's tail is released and a copy of all of its partner is written on its new end | retail(B, A), retail(A, B) |
| recopy, selfscan, founder, scan, scancopy, twocopy, copyall, copyback, copycut, park, shed-regrow, regrow-over | to be checked against rule 2 when the convention is frozen | |

### Aliases

| name | definition |
|---|---|
| replicase | clean-react ∧ product-one ∧ {whole2}, i.e. A ⋗ B → [A, B, B] (checked) |
| self-copier | clean-react ∧ product-one ∧ {whole1}, i.e. A ⋗ B → [A, B, A] (checked) |
| scan-replicase | replicase ∧ scan1-all: A ⋗ B → A¹ , B , B¹ |
| blind-replicase | replicase ∧ kept1: A ⋗ B → A , B , B¹ |
| tailswap2 | rearrange2 ∧ {part2-orig}: strand 2's tail replaced by a copy of strand 1's (approximate; not checked) |
