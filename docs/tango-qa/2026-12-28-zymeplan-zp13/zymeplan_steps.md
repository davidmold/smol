# ZymePlan grammar: the form at each numbered ZP step (provisional name)

Notation (as for ZymeSpec): `<production>`, `"literal"`, `?phrase?` (not expanded further), `[ ]` optional,
`{ }` zero or more, `|` choice. Parser and interpreter: `zymeplan.py`; examples: `zymeplan_programs.txt`;
checks: `zymeplan_check.py`. Before ZP Step 1 the language was the Step 10 unified SRL (`srlu.py`).

## ZP Step 1 (26 Dec 2026): from scratch

```
<plans>       := { <definition> }
<definition>  := <pname> [ "(" <names> ")" ] "≜" <chain>
<chain>       := <plan> { "⊑" <plan> }                 % each plan refines the one before
<plan>        := <step> { ";" <step> }
<step>        := <declarative> | <procedural> | <use>
<use>         := <pname> [ "(" <args> ")" ]

% ---- declarative: where the pointers must be, and what must hold (always in braces)
<declarative> := "{" <fact> { "," <fact> } "}"
<fact>        := <ptr> "=" <place>                     % pointer is at that place
               | <ptr> "on" <strand>                   % pointer is on that strand
               | <place> "=" <place>                   % precondition on the strings
               | <strand> "=" <part> { "·" <part> }    % precondition: the reactant splits so; names the parts
<place>       := <strand> "." <offset>
<offset>      := <term> { ( "+" | "-" ) <term> }
<term>        := <number> | <nparam> | "start" | "end" | "bind" | "bindend"
               | "|" <part> { "·" <part> } "|" | "after" "(" <tag> ")"

% ---- procedural: how the pointers move, and what the molecule does (bare verbs)
<procedural>  := "toggle" <ptr>
               | <ptr> "to" ( <ptr> | "I" | <offset> )
               | "seek" <tag>
               | "write" [ "to" <place> | "through" <tag> ]
               | "cut"
               | "skip"

<ptr>         := "R" | "W" | "F"
<strand>      := "A" | "B" | <sparam>
<part>        := upper { upper | digit }
<tag>         := ?a string over the Stringmol alphabet?
<pname>       := lower { lower | digit | "-" }
<names>       := <name> { "," <name> }                 % <sparam> upper (strands), <nparam> lower (numbers)
<args>        := <arg> { "," <arg> }                   % strands or numbers
```

Meaning (static and run-time):
- `A` is the executing molecule's own strand (side 1), `B` the partner's (side 0). As in ZymeSpec, `A` and `B`
  name the reactants as they came into the reaction: `|A|` and the parts of a split refer to those strings, while
  `start`, `end`, `bind`, `bindend` are positions on the strand now. So `A.|A|` is where A ended at the start (was
  `A.end0`).
- A declarative step makes its facts true by moving only the pointers it names; all targets are evaluated on the
  state before the step. A fact naming no pointer is a precondition and must already hold; a split must be unique.
  If the POINTERS condition fixes a named pointer on the other strand, the plan is not realisable there.
  After procedural steps that already put the pointers there, a declarative step moves nothing: it is a check
  (the old `assert`). The interpreter reports, per step, whether it moved anything; a plan is fully refined for a
  set of cases when none of its declarative steps moves a pointer, and then they may be dropped.
- Procedural steps obey the POINTERS rules (docs/two_to_tango.md s.2), as in the Step 10 P blocks.
  `toggle X`: X changes strand; `X to Y`: X jumps to Y's place (strand included); `F to I`: F to the instruction
  pointer's strand (position not modelled); `X to n`: X to offset n on its own strand; `seek T`: F just past the
  first T on F's strand; `write to p`: copy from R to W, one symbol at a time, until R reaches p (p on R's strand,
  fixed when the write starts); `write through T`: until R is just past the next T; `write`: until R reaches the
  end of its strand; `cut`: cut at F, the tail becomes a product; `skip`: nothing.
- A `<use>` stands for the first (most abstract) plan of the named definition, with its arguments substituted.
- `p ⊑ q` (q refines p) holds on a set of test cases when q reaches the same end state as p on each of them.

Changes from Step 10 (`srlu.py`):
- `move(...)`, `assert(...)` and `where k = U·V` become one declarative step `{ ... }`.
- The P blocks `{ m ; m }` go: procedural steps are ordinary steps.
- The two writes `wr(k[lo..hi))` (D) and `wr(R..hi)` (P) become one `write`, always from R:
  `wr(B[k..))` is `{R = B.k} ; write to B.end`.
- `X := Y`, `F := after(T)`, `F := I` become `X to Y`, `seek T`, `F to I`; `cut()` becomes `cut`; `end0` becomes `|A|`.
- `def name(...) = ...` becomes `name(...) ≜ ...` (as ZymeSpec); a refinement chain is one definition with `⊑`.

Checks (`zymeplan_check.py`, `data/zymeplan_check.json`):
- C1: the 43 definitions in `zymeplan_programs.txt` (54 plans, counting each refinement level) all parse.
- C2: all 15,851 Step 8 decompiled D programs (260 distinct texts: founders, all 81 conditions, in vivo screen),
  translated mechanically, reach the same end state as before (srl2, which reproduces smol): 15,851/15,851.
- C3: the six founder programs in all 81 conditions: 324 same end state as the Step 10 programs, 162 both decline,
  0 differ.
- C4: the three refinement chains (P16: 6 levels, 16 conditions; P16b: 4 levels, 2 conditions; S16: 4 levels,
  16 conditions): every level reaches smol's end state in every condition. Declarative steps that still move a
  pointer, per case: 1-2 at the design levels, 0 at the level with code plus checks, and none left at the last.
  Chain 1 in chain 2's conditions: every level with a declarative step fails as not realisable; only the bare
  code runs.
- C5: the 33 Step 9 catalogue designs as hand-written agree with the Step 9 texts on 12,206 fitted cases and on
  422,004 further cases with k, j in {1, 3}: same end state or both fail.

Open choices for discussion (ZP Step 1):
1. Brackets for declarative steps: `{ }` (chosen: Hoare's assertion braces, plain text) or `⟨ ⟩` or Morgan's `[ ]`
   (but `[ ]` is used for lists in ZymeSpec).
2. One declarative construct (chosen: "make it so", which is a check when already true) or two: `{ }` to move and a
   separate check that only tests (closer to Morgan's specification statement vs assumption).
3. A region-copy abbreviation: `copy B[i..j)` for `{R = B.i} ; write to B.j`. Without it, the long in vivo D programs
   double in length (one write per region becomes two steps).
4. Original lengths: `A.|A|` (chosen) or `A.end0` or a subscript `A.end₀`.
5. Procedural verbs: words (`toggle`, `to`, `seek`, `write`, `cut`; chosen) or `:=` (Step 10) or ZymeCode's own
   symbols (`^ > ? = %`).
6. Optional header clauses linking a definition to its ZymeSpec spec and its POINTERS conditions, e.g.
   `p16-chain for A ⋗ B → [A, B, B] in I2R2W2F2, ... ≜ ...`. Today both live in comments and in the checker.
7. Search origin: `seek T` and `after(T)` search from the strand's start, `write through T` from R. One rule
   (e.g. `after(T) from p`) would be more uniform but longer.

## ZP Step 2 (26 Dec 2026): assertions only state; verbs echo the opcodes; A is the strand now

```
<plans>       := { <definition> }
<definition>  := <pname> [ "(" <names> ")" ] "≜" <chain>
<chain>       := <plan> { "⊑" <plan> }
<plan>        := <step> { ";" <step> }
<step>        := <assertion> | <action> | <use>
<use>         := <pname> [ "(" <args> ")" ]

% ---- declarative: what is true at this point (braces, as in Hoare logic)
<assertion>   := "{" <fact> { "," <fact> } "}"
<fact>        := <ptr> "=" <place>
               | <ptr> "on" <strand>
               | <place> "=" <place>
               | <string> "=" <part> { "·" <part> }
<place>       := <strand> "." <offset>
               | "past" <tag> "from" ( <place> | <ptr> )
<offset>      := <term> { ( "+" | "-" ) <term> }
<term>        := <number> | <nparam> | "start" | "end" | "bind" | "bindend"
               | "|" <string> { "·" <string> } "|"
<string>      := <strand> | <strand> "₀" | <part>

% ---- procedural: what is done (verbs)
<action>      := "move" <ptr> "to" <place> { "," <ptr> "to" <place> }     % abstract: the route is left open
               | "move" ( "R" | "W" ) "to" "F"                              % opcode >  (move)
               | "toggle" <ptr>                                             % opcode ^  (toggle)
               | "search" [ <tag> ]                                         % opcode $  (search)
               | "copy" [ "to" <place> | "through" <tag> ]                  % opcode =  (copy), as a loop
               | "cleave"                                                   % opcode %  (cleave)
               | "skip"

<ptr>         := "R" | "W" | "F"
<strand>      := "A" | "B" | <sparam>
<part>        := upper { upper }
<tag>         := ?a string over the Stringmol alphabet?
<pname>       := lower { lower | digit | "-" }
<names>       := <name> { "," <name> }             % <sparam> upper (strands), <nparam> lower (numbers)
<args>        := <arg> { "," <arg> }
```

What each step means, in plain English:

Names
- `A` is the strand on side 1 (the executing molecule's own) as it is now; `B` is the strand on side 0 (the
  partner's). `A₀` and `B₀` are what they held when the reaction began: ZymeSpec's `A` and `B`. ZymeSpec's `A′` is
  the strand `A` when the plan finishes. (ASCII: `A0`.)
- `A.n` is the place n symbols from the start of strand A. `start` is 0, `end` is A's length now, `bind`/`bindend`
  are where the binding site begins/ends on A, `|X|` is the length of string X. So `A.end` is where A ends now and
  `A.|A₀|` is where A ended when the reaction began.
- `past T from p` is the place just after the first copy of tag T at or after place p, on p's strand. `p` may be a
  pointer: `past T from R`.

Declarative (an assertion; it changes nothing; if it is false the plan is wrong for this case)
- `{W = A.end}`: W is on strand A, at its end.
- `{R on B}`: R is on strand B (anywhere).
- `{B.end = past OYHOB from B.start}`: the first OYHOB in B is at B's end.
- `{A = B·V}`: strand A is B followed by some string, called V from here on.
- Several facts in one pair of braces: all of them hold.

Procedural
- `move W to A.end, F to A.k`: put W at the end of A and F at place k of A, by some route not yet given (an
  abstract step; places are worked out before anything moves). Refining the plan replaces it with concrete steps,
  and the assertion `{W = A.end, F = A.k}` records that they did the job.
- `move R to F`: R jumps to where F is, changing strand if F is on the other one (opcode `>`).
- `toggle R`: R changes strand, keeping its place on each strand (opcode `^`).
- `search OYHOB`: F moves to just past the first OYHOB on its strand (opcode `$`, written with the tag it finds,
  the complement of the code's label). If there is none, F goes to the start of its strand (Step 5's model of
  `$Z`, validated against smol for these founders). `search` with no tag: F goes to the instruction pointer.
- `copy to B.end`: copy symbols one at a time from R to W, both moving on, until R reaches B.end (worked out when
  the copy starts; it must be on R's strand). `copy through OYHOB`: until R is just past the next OYHOB
  (= `copy to past OYHOB from R`). `copy`: until R reaches the end of its strand. (Opcode `=` in a loop.)
- `cleave`: cut F's strand at F; the part after F leaves as a product (opcode `%`).
- `skip`: do nothing.
- `name(args)`: the named plan (its first, most abstract form) with the arguments filled in.
- `p ⊑ q`: q refines p, here meaning q reaches the same end state on the test cases. A plan is concrete when it has
  no abstract `move`.

Shared search rule (Susan's item 7, for decision): every tag place is `past T from p`. The two verbs then only fix
where the search starts: `search T` is `move F to past T from S.start` (S = F's strand: opcode `$` looks over the
whole strand), and `copy through T` is `copy to past T from R`. In assertions the start is always written.

Changes from ZP Step 1:
- A declarative step only states; it never moves a pointer. Placing pointers without saying how is the abstract
  `move X to <place>`, a procedural step.
- Verbs echo the opcodes' spoken names: `search` (was `seek`; `search` alone was `F to I`), `move R to F` (was
  `R to F`), `copy` (was `write`), `cleave` (was `cut`). `F to 0` became `search M` (see above).
- `A` is always the strand now; `A₀` its starting contents (was: `A` meant both, `|A|` the start).
- `A.after(T)` became `past T from A.start`.

Not adopted (Susan, ZP Step 2): ZymeCode's symbols as verbs (unreadable); a region-copy shorthand `copy B[i..j)`
(it hides an abstract move inside a procedural step); a POINTERS header. Plans are written for the standard
(2222) chemistry; a POINTERS condition, like any variant, would need a header or pragma.

Checks of ZP Step 2 (`zymeplan_check.py`, `data/zymeplan_check.json`), the same as for ZP Step 1:
- C1: 43 definitions (54 plans) parse.
- C2: 15,851/15,851 Step 8 D programs, translated, reach the same end state as before.
- C3: founders x 81 conditions: 324 same, 162 both decline, 0 differ.
- C4: every level of the three chains reaches smol's end state. Abstract moves per case fall from 1-2 at the design
  levels to 0 at the level with code plus assertions. Chain 1 in chain 2's conditions: the design levels are not
  realisable, and at the code-plus-assertions level the assertion `{W = A.end, ...}` is false, as it should be.
- C5: the 33 catalogue designs agree with Step 9 on 12,206 fitted and 422,004 further cases.

## ZP Step 3 (26 Dec 2026): counterfactuals (question, no grammar change yet)

Susan: can ZymePlan design counterfactuals, e.g. the two reactions of a parasitic pair, or the lack of
self-replication in a hypercycle, other than by forbidding the binding?

Answer: yes for parasites, with the ZP Step 2 language as it stands. In Stringmol each molecule has one program,
which runs whenever that molecule is the executing one. So a plan is a molecule's behaviour as A against any
partner B, and every reaction X ⋗ Y in a set is X's plan run with A = X, B = Y. A ZymeSpec network property such
as `¬repl(P, R)` is "counterfactual" only to an observer who never sees that reaction; to a designer it is just
two more entries in the reaction table (P's plan on R, R's plan on P), and they can be checked.

Example (zp3_parasite.py, zymeplan_programs.txt `par-chain`), a virulent parasite of the P16 replicase:
- `Par` = P16's binding head H + `^D$JJER%}OYHOB`. It binds P16 as P16 binds itself.
- Plan of Par: `move F to past WWRE from B.start ; cleave` ⊑ `toggle F ; search WWRE ; {F = past WWRE from B.start}
  ; cleave` ⊑ `toggle F ; search WWRE ; cleave`. It cuts the partner at the end of its head, removing the copy
  machinery; it never copies anything.
- smol (smol-react, 2222, mutation off, 100 seeds; the binding decides who executes):
  P16 ⋗ Par 94: [P16, Par] + [Par] (6: a copy one symbol short); Par ⋗ P16 100: [Par, H] + [P16's code tail];
  Par ⋗ Par 100: [Par, H] + [Par's code tail]; P16 ⋗ P16 97: [P16, P16] + [P16].
- The ZymePlan interpreter, from the two plans and smol's binding sites, gives smol's modal outcome for all four
  reactions at every refinement level.
- ZymeSpec on that table: repl2(P16 ⋗ Par), ¬repl2(Par ⋗ P16), ¬repl1(P16 ⋗ Par), harm(Par ⋗ P16; P16),
  ¬repl(Par, Par): so parasitic(Par, P16) and virulent(Par, P16). Par also damages its own kind.

What is missing, proposed for discussion:
1. A system definition: the members' plans plus the binding they assume, written with ZymeSpec's ⋗ / ▶, and
   optionally the ZymeSpec property it is meant to satisfy:
   `par-system ≜ system R: copyoff(A, B), P: par-chain ; binding R ⋗ P, P ⋗ R, P ⋗ P, R ⋗ R`
   Whether two molecules bind, and which one executes, is decided by their sequences (binding sites), so the
   binding clause is an assumption to be met at the ZymeCode level, as the shared head does here.
2. Partner-dependent plans: a guard, echoing the `?` (if) opcode, with the braces still a pure predicate:
   `if {fact} then <plan> else <plan> end`, and a new fact `<tag> in <strand>` (and its negation). This is what a
   non-trivial hypercycle needs: X and Y each bind themselves but copy only a partner that carries the other's
   mark, e.g.
   `hx ≜ if {KY in B} then copyoff(A, B) else skip end`, `hy ≜ if {KX in B} then copyoff(A, B) else skip end`,
   with X carrying KX but not KY, and Y the reverse. Then X ⋗ X and Y ⋗ Y bind but do nothing, X ⋗ Y and
   Y ⋗ X copy: hypercycle(X, Y) without forbidding self-binding. At the concrete level the guard becomes a
   search plus `?`. Not yet built or checked in smol.

## ZP Step 4 (27 Dec 2026): reaction plans; I across strands

Susan's correction: each *reaction* has one program, with code possibly on both strands. A molecule has no
behaviour of its own; a reaction does. ZymePlan plans reactions, as ZymeSpec specifies reaction properties.

N15 (orig, 2222; `zp4_n15.py`, smol-react, mutation off, seeds 1-3, all identical):
A = `$=?>$UCDO^AQ=?RCUA^B>C$=?>$CCLU%H`, B = `$=?$VVPE^AC`, A ⋗ B → [A·U, B, V] with B = U·V, |U| = 7.
- Steps 0-104 run A's code: an in-place copy of A over itself, a search, then A's `^A` hands I to B.
- Steps 105-111 run B's code: `=?$VVPE`, a copy with nothing to copy and a failed test that skips B's search,
  and then B's own `^A` hands I back.
- Steps 112-166 run A's code again: toggle R, the copy of B onto A's end, a search, the cleave at A.40 releasing
  `E^AC`, and then I runs into the copy of B just written on A (`$=?$VVP`) until it falls off the end.
- With B′ = `$=?$VVPEXXC` (B's `^A` replaced by no-ops) A runs the same code, but I runs off B′'s end at step 114:
  A ⋗ B′ → [A, B′], no product.
- ZymePlan: `n15-chain` (abstract, and a level that shows where I is) and `n15-without-return` give smol's end
  state for B and B′.

Conclusions that change:
1. ZP Step 3's "a plan describes a molecule's behaviour as A against any partner" is wrong. A plan is a reaction
   plan for an ordered pair A ⋗ B. The parasite results stand: each of the four reactions was run in smol, and in
   all of them I stayed on the executing strand. Even so, each outcome depends on the partner's sequence (P16's
   copy stops at Par's OYHOB; Par cuts P16 at P16's WWRE).
2. ZP Step 3's "system" (one plan per molecule) becomes a reaction table: one plan per bound ordered pair. What
   ties the reactions together is realisation: each molecule is one string, and it takes part in several reactions.
3. ZP Step 3's guards are not needed at the plan level. A hypercycle's lack of self-replication is the reaction
   plan `X ⋗ X ≜ skip` (with X ⋗ X bound). How one string gives different reactions with different partners is a
   realisation question (ZymeCode); guards may help there.
4. The founder plans (orig, p16, ...; "one text for every POINTERS condition") are reaction plans of A ⋗ A. In the I0
   conditions all the code executed is the partner's copy. The checks are unchanged; only the wording was wrong.
5. The catalogue designs and all abstract plans already were reaction plans: they say nothing about whose code
   runs. Unchanged.
6. Refinement ends at ZymeCode for the pair of strings (plus any code written during the reaction, as in N15's
   last steps), not at one molecule's program.

Language changes made (additive; all ZP Step 2 plans still parse and run the same):
- `I` is a pointer for `toggle I` (opcode `^A`: execution passes to the other strand's code), `move I to F` (opcode
  `>A`: a jump), and the fact `{I on B}`. The interpreter tracks I's strand (not its position).
- Concrete steps run where I is. `{I on B}` assertions mark the stretches run by the partner's code.

Proposed for discussion:
- A reaction table: `par-reactions ≜ reactions P16 ⋗ Par: copyoff(A, B), Par ⋗ P16: par-chain, Par ⋗ Par: par-chain,
  P16 ⋗ P16: copyoff(A, B)`. A, B in each plan are the pair's strands. ZymeSpec network properties are evaluated
  on the table.
- I's position: not modelled. Plans that abstract loops as `copy` do not need it; a plan at the level of single
  opcodes would.

## ZP Step 5 (27 Dec 2026): reaction tables

A reaction table gives the reaction plan of every ordered pair of a set of molecules, one reaction per line:

```
table parasite-pair
  P16 ⋗ P16 ≜ copyoff(A, B)
  P16 ⋗ PAR ≜ copyoff(A, B)
  PAR ⋗ P16 ≜ par-chain
  PAR ⋗ PAR ≜ par-chain
end
```

```
<table>  := "table" <pname> <entry> { <entry> } "end"
<entry>  := <rname> "⋗" <rname> "≜" <chain>        % one line each
          | <rname> "▶" <rname>                     % this pair does not bind with the first as A
```

Meaning:
- `P16 ⋗ PAR ≜ copyoff(A, B)`: in the reaction where P16 is A (side 1) and PAR is B (side 0), the plan is
  copyoff(A, B). Inside each plan, A and B are the two strands of that reaction, as everywhere in ZymePlan.
- Molecule names are ZymeSpec names (upper case and digits; so Par is written PAR). They may not be A, B, R, W, F
  or I.
- Static rule: every ordered pair of the table's molecules appears exactly once, as ⋗ with a plan or as ▶. (Superseded below: a pair may now be left out, meaning unspecified.)
- ZymeSpec network properties are evaluated on the table's outcomes.
- `X ⋗ X ≜ skip` (binds, nothing happens) differs from `X ▶ X` (no binding).

Check (`zp5_table.py`): each entry's plan run on the two strings, with smol's binding sites, gives smol's modal
outcome for all four reactions (97, 94, 100 and 100 of 100 seeds). ZymeSpec on the table: parasitic(Par, P16) and
virulent(Par, P16), as in ZP Step 3. A second table, `hypercycle-pair` (X1, X2: each binds itself and does
nothing, each copies the other), parses and passes the static rule; it has no strings yet.

Agreed (Susan, ZP Step 5): I's position is not modelled in ZymePlan; it is an implementation detail for now.

### ZP Step 5, continued: unspecified pairs; recap of the syntax

Susan: a pair the table does not list means "the reaction can do anything"; so `PAR ⋗ PAR` need not be given.
Made: the static rule is now "each ordered pair at most once". A missing pair is unspecified: in refinement terms
it is Morgan's `abort`, which any plan refines (so a table is refined by adding entries or refining them).
ZymeSpec on a table uses three values: a property that depends on an unspecified reaction is undetermined
(Kleene logic: `false ∧ undetermined = false`, `true ∨ undetermined = true`).

The whole syntax as it now stands (ZP Steps 1-5):

```
<plans>       := { <definition> | <table> }
<definition>  := <pname> [ "(" <names> ")" ] "≜" <chain>
<table>       := "table" <pname> <entry> { <entry> } "end"
<entry>       := <rname> "⋗" <rname> "≜" <chain>       % one per line; a pair may be left out (anything)
               | <rname> "▶" <rname>                    % this pair does not bind with the first as A
<chain>       := <plan> { "⊑" <plan> }                  % each plan refines the one before
<plan>        := <step> { ";" <step> }
<step>        := <assertion> | <action> | <use>
<use>         := <pname> [ "(" <args> ")" ]

% ---- declarative: what is true at this point
<assertion>   := "{" <fact> { "," <fact> } "}"
<fact>        := <ptr> "=" <place>
               | <xptr> "on" <strand>
               | <place> "=" <place>
               | <string> "=" <part> { "·" <part> }
<place>       := <strand> "." <offset>
               | "past" <tag> "from" ( <place> | <ptr> )
<offset>      := <term> { ( "+" | "-" ) <term> }
<term>        := <number> | <nparam> | "start" | "end" | "bind" | "bindend"
               | "|" <string> { "·" <string> } "|"
<string>      := <strand> | <strand> "₀" | <part>

% ---- procedural: what is done
<action>      := "move" <ptr> "to" <place> { "," <ptr> "to" <place> }      % abstract
               | "move" ( "R" | "W" | "I" ) "to" "F"                      % opcode >
               | "toggle" <xptr>                                           % opcode ^
               | "search" [ <tag> ]                                        % opcode $
               | "copy" [ "to" <place> | "through" <tag> ]                 % opcode =, as a loop
               | "cleave"                                                  % opcode %
               | "skip"

<ptr>         := "R" | "W" | "F"
<xptr>        := <ptr> | "I"
<strand>      := "A" | "B" | <sparam>
<rname>       := upper { upper | digit }                % molecule names; not A, B, R, W, F or I
<part>        := upper { upper }
<tag>         := ?a string over the Stringmol alphabet?
<pname>       := lower { lower | digit | "-" }
<names>       := <name> { "," <name> }                  % <sparam> upper (strands), <nparam> lower (numbers)
<args>        := <arg> { "," <arg> }
```

Layout: a definition may run over several lines; a line continues the one before when the one before ends in
`;`, `,` or `≜`, or when it starts with `⊑` (`\` still works). Table entries are one per line. `--` starts a
comment.

Example: `zymeplan_example.txt`, checked by `zp5_example.py`. Every level of `replicase` and `virulent` gives smol's
modal outcome (94 and 100 of 100 seeds). On the table with the two self-reactions left out: parasitic(PAR, P16)
true, virulent(PAR, P16) true, repl(P16, P16) and repl(PAR, PAR) undetermined, hypercycle(P16, PAR) false (it is
already false because PAR does not replicate P16).

## ZP Step 6: tidying the syntax (first set of changes)

Susan, 27 Dec 2026. Exploratory throughout. Interpreter `zymeplan.py` (ZP Step 6 form; the ZP Step 5 form is kept as
`zymeplan_zp5.py`, which the check suite `zymeplan_check.py` and `zymeplan_programs.txt` still use). Example
`zymeplan_example.txt`, checked by `zp6_example.py`.

1. **Tags are parts.** A plan no longer contains Stringmol strings. A tag is a substring named by a split, e.g.
   `{B = V·T}` (T is an end tag of B) or `{B = H·T·U}`. A split names its parts *for some way of splitting*; which
   way, i.e. the actual strings, is the implementation's choice. In the checks the implementation's choice is given
   to the interpreter (`run(..., given={"T": "OYHOB"})`); without it a split such as `B = H·T·U` has many solutions
   and the interpreter says so. A part split from A or B *now* has a place, so it can be a place base: `T.start`,
   `T.end`, `T.2`. If the strand later changes so that the part is no longer there, using its place is an error.
   Susan's form `A = A₀·T` works too: after a copy onto the end of A, `{A = A₀·C}` names the copy C.
2. **`move` for every pointer movement.** `search` is gone (it is one way to get F to a place). So is `toggle`: it
   is another way of moving a pointer (to the other strand), so by the same argument it belongs to the
   implementation; this is my extension of the item, easily rolled back. `copy through T` is gone too: it is now
   `copy to T.end`.
3. **copy leaves F unknown.** In Stringmol a copy is a loop `= ? >` that jumps back to F, so F holds the loop's
   head. The interpreter makes F unknown after every copy, and a later use of F (cleave, `R > F`) is an error until a
   step or fact places it again. In copyoff, F is now placed after the copy: `{Y = Y₀·C} ; F > C.start ; cleave`.
4. **`X > PLACE`.** `move W to Y.end, R to X.start` becomes `W > Y.end ; R > X.start`: one pointer per step, in
   sequence. The old simultaneous form only mattered when one target depended on a pointer being moved (`past T
   from R`), which item 5 removes. `X > Y` (pointer to pointer, the old `move R to F`) stays; for I only `I > F` is
   allowed, as I's position is not modelled.
5. **What `past T from p` did.** `past T from p` was the place just after the *first* occurrence of the string T at
   or after p on p's strand (p a place, or a pointer's place). It was the declarative partner of `search T`, which
   leaves F just past the first match. It was used in three ways: in facts (`{F = past WWRE from B.start}`), as the
   stop of `copy through T` (= `copy to past T from R`), and inside abstract moves. With item 1 it is not needed:
   `{B = H·T·U} ; F > T.end` says the same, and the split fixes which occurrence. One thing is lost: *first*
   occurrence. A split picks any occurrence, so if the chosen tag occurs more than once the split is ambiguous. If
   "the first T" matters, the language would need a fact such as "H contains no T" (not added).

The syntax now:

```
<plans>       := { <definition> | <table> }
<definition>  := <pname> [ "(" <names> ")" ] "≜" <chain>
<table>       := "table" <pname> <entry> { <entry> } "end"
<entry>       := <rname> "⋗" <rname> "≜" <chain>       % one per line; a pair may be left out (anything)
               | <rname> "▶" <rname>
<chain>       := <plan> { "⊑" <plan> }
<plan>        := <step> { ";" <step> }
<step>        := <assertion> | <action> | <use>
<use>         := <pname> [ "(" <args> ")" ]

% ---- declarative
<assertion>   := "{" <fact> { "," <fact> } "}"
<fact>        := <ptr> "=" <place>
               | <xptr> "on" <strand>
               | <place> "=" <place>
               | <string> "=" <piece> { "·" <piece> }    % split: names the parts (for some split)
<piece>       := <part> | <strand> "₀"
<place>       := ( <strand> | <part> ) "." <offset>
<offset>      := <term> { ( "+" | "-" ) <term> }
<term>        := <number> | <nparam> | "start" | "end" | "bind" | "bindend"
               | "|" <string> { "·" <string> } "|"
<string>      := <strand> | <strand> "₀" | <part>

% ---- procedural
<action>      := <ptr> ">" <place>                       % move a pointer
               | <xptr> ">" <xptr>                       % to another pointer's place (I: only I > F)
               | "copy" [ "to" <place> ]                 % afterwards F is unknown
               | "cleave"
               | "skip"

<ptr>         := "R" | "W" | "F"
<xptr>        := <ptr> | "I"
<strand>      := "A" | "B" | <sparam>
<rname>       := upper { upper | digit }                 % molecule names; not A, B, R, W, F or I
<part>        := upper { upper | digit }                 % not A, B, R, W, F or I
<pname>       := lower { lower | digit | "-" }
```

Removed since ZP Step 5: `<tag>`, `past … from …`, `search`, `toggle`, `copy through`, `move … to …` with several
pointers. Layout and comments unchanged.

Example (ZP Step 5's parasite pair, revised):

```
copyoff(Y, X) ≜ W > Y.end ; R > X.start ; copy to X.end ; {Y = Y₀·C} ; F > C.start ; cleave

replicase ≜ copyoff(A, B)
  ⊑ {B = V·T} ; W > A.end ; R > B.start ; copy to T.end ; {A = A₀·C} ; F > C.start ; cleave
  ⊑ {B = V·T} ; F > B.start ; R > F ; F > A.end ; W > F ;
    {R = B.start, W = A.end} ; copy to T.end ; {A = A₀·C} ; F > C.start ; cleave

virulent ≜ {B = K·U} ; F > K.end ; cleave
  ⊑ {B = H·T·U} ; F > T.end ; cleave

table parasite
  P16 ⋗ PAR ≜ replicase
  PAR ⋗ P16 ≜ virulent
end
```

Replicase level 3 routes R and W through F, as Stringmol must (only F moves freely; R, W and I move to F). The
implementation's choices used in the check: replicase T = `OYHOB` (Par's end tag); virulent level 1 K = P16's head up
to and including `WWRE`, level 2 T = `WWRE`. Results (`zp6_example.py`): every level gives smol's modal outcome
(P16 ⋗ PAR 94/100 seeds, PAR ⋗ P16 100/100). ZymeSpec on the table is as in ZP Step 5: parasitic(PAR, P16) and
virulent(PAR, P16) true, the self-replications undetermined, hypercycle false. Placing F only before the copy is
now an error at the cleave, and virulent level 2 with no parts given is reported as an ambiguous split.

Consequences: the bottom of a chain is no longer the molecule's code. Choosing the strings and the searches and
toggles is now the step from ZymePlan to ZymeCode, so the earlier checks that ran concrete levels against smol (C2–C5)
stay on the ZP Step 5 form until there is a ZymeCode, or a translation from ZymeCode to ZymePlan. N15's plan
(ZP Step 4) used `toggle I`; in this syntax it is `I > F` with F on the other strand (not re-checked here).

## ZP Step 7: more changes to the syntax

Susan, 27 Dec 2026. Exploratory throughout. Interpreter `zymeplan.py` (ZP Step 7 form; copy `zymeplan_zp7.py`; the
ZP Step 6 form is `zymeplan_zp6.py`). Example `zymeplan_example.txt` (copy `zymeplan_example_zp7.txt`), checked by
`zp7_example.py`.

7. **toggle is back.** `toggle X` (X = R, W or F) sends X to the other strand, to the place where it last was on that
   strand. At the start of a reaction every pointer is on A at `A.bind`, and its place on B is `B.bind`, so the first
   toggle of a pointer takes it to the other strand's bind. (This is smol's model: each pointer keeps a position on
   each strand.) After a copy, F's place is forgotten on both strands, so `toggle F` does not recover it.
8. **`->` for a move.** `X -> PLACE`, and `X -> Y` for "to Y's place".
9. **No `Y₀`.** In ZP Step 6's copyoff, `Y₀` meant Y's contents when the reaction began. It is gone, and no `.init`
   is needed so far: to refer to earlier contents, name them earlier with a split. In copyoff, `{Y = P}` before the
   copy names Y's contents then, and `{Y = P + C}` after it names the copy C. A name always means the contents when it
   was named, which is what the plan needs; and the first assertion of a plan can name anything as it was at the start.
10. **I is dropped.** It was safe to drop. In the ZP Step 6 semantics I's only effect was its own strand: `I > F`
    set it and `{I on B}` read it, and no other step used it (the one that did, a bare `search` sending F to I, went
    with `search` in ZP Step 6). So no plan's outcome changes. The only plans that used I were N15's (ZP Step 4),
    where it recorded which strand's code was running; that is now a ZymeCode matter.
11. **No numbers or arithmetic.** They were used for two things: the Step 9 catalogue's fitted numbers (e.g.
    `cleave-self(k) ≜ move F to A.k ; cleave`) and lengths of earlier contents (`A.|A₀|`). Both are now parts:
    `cleave-self ≜ {A = H + T} ; F -> H.end ; cleave`, with the implementation choosing H (of length k), and
    `{A = P} … P.end`. A place is now `S.start` or `S.end` (S a strand or a part) or `S.bind` (S a strand). `bind` is
    kept because it is where toggle first sends a pointer; `bindend` was not used and is gone.
12. **`+` for concatenation.** `{B = H + T + U}`. `.` now only builds places.

The syntax now:

```
<plans>       := { <definition> | <table> }
<definition>  := <pname> [ "(" <names> ")" ] "≜" <chain>    % parameters are strands
<table>       := "table" <pname> <entry> { <entry> } "end"
<entry>       := <rname> "⋗" <rname> "≜" <chain>          % one per line; a pair may be left out (anything)
               | <rname> "▶" <rname>
<chain>       := <plan> { "⊑" <plan> }
<plan>        := <step> { ";" <step> }
<step>        := <assertion> | <action> | <use>
<use>         := <pname> [ "(" <args> ")" ]

% ---- declarative
<assertion>   := "{" <fact> { "," <fact> } "}"
<fact>        := <ptr> "=" <place>
               | <ptr> "on" <strand>
               | <place> "=" <place>
               | <string> "=" <part> { "+" <part> }        % split: names the parts (for some split)
<place>       := <string> "." ( "start" | "end" )
               | <strand> "." "bind"
<string>      := <strand> | <part>

% ---- procedural
<action>      := <ptr> "->" <place>                        % move a pointer
               | <ptr> "->" <ptr>                          % to another pointer's place
               | "toggle" <ptr>                            % to the other strand, where it last was there
               | "copy" [ "to" <place> ]                   % afterwards F is unknown
               | "cleave"
               | "skip"

<ptr>         := "R" | "W" | "F"
<strand>      := "A" | "B" | <sparam>
<rname>       := upper { upper | digit }                  % molecule names; not A, B, R, W or F
<part>        := upper { upper | digit }                  % not A, B, R, W or F
<pname>       := lower { lower | digit | "-" }
```

Removed since ZP Step 6: `I`, `₀`, numbers, `+`/`-` arithmetic, `|…|` lengths, `bindend`, `·`. Added back: `toggle`.

Example (the parasite pair, revised):

```
copyoff(Y, X) ≜ {Y = P} ; W -> Y.end ; R -> X.start ; copy to X.end ; {Y = P + C} ; F -> C.start ; cleave

replicase ≜ copyoff(A, B)
  ⊑ {A = P, B = V + T} ; W -> A.end ; R -> B.start ; copy to T.end ; {A = P + C} ; F -> C.start ; cleave
  ⊑ {A = P, B = V + T, B.bind = B.start} ; F -> A.end ; W -> F ; toggle R ; {R = B.start} ;
    copy to T.end ; {A = P + C} ; F -> C.start ; cleave

virulent ≜ {B = K + U} ; F -> K.end ; cleave
  ⊑ {B = H + T + U} ; F -> T.end ; cleave

table parasite
  P16 ⋗ PAR ≜ replicase
  PAR ⋗ P16 ≜ virulent
end
```

Replicase level 3 uses toggle as P16's code does: R has never been on B, so `toggle R` takes it to `B.bind`, and P16
binds Par at Par's start (`B.bind = B.start`, checked). The implementation's choices are as in ZP Step 6 (T = `OYHOB`
for replicase; K = P16's head up to `WWRE`, then T = `WWRE`, for virulent). Results (`zp7_example.py`): every level
gives smol's modal outcome (P16 ⋗ PAR 94/100 seeds, PAR ⋗ P16 100/100); ZymeSpec on the table is unchanged
(parasitic and virulent true, self-replication undetermined, hypercycle false); placing F only before the copy is an
error at the cleave; an unfixed split is reported as ambiguous; and `F -> B.end ; F -> A.start ; toggle F` gives
`{F = B.end}`, and a second toggle gives back `A.start`.

## ZP Step 8: names, and @ for pointer facts

Susan, 27 Dec 2026. Exploratory throughout. Interpreter `zymeplan.py` (ZP Step 8 form; copy `zymeplan_zp8.py`).
Parasite example `zymeplan_example.txt` (copy `zymeplan_example_zp8.txt`), checked by `zp8_example.py`; other
constructs `zymeplan_constructs.txt`, checked by `zp8_constructs.py`.

13. **`X @ PLACE`.** A pointer's place is now the fact `R @ B.start`. `=` is left for splits and equal places;
    `R = …` is rejected with a hint.
14. **`<plan_name>`.** Done; also `<table_name>` for a table's name (same spelling rule) and `<params>` for a
    definition's parameter list.
15. **`<sparam>`** was a strand parameter, the X, Y of `copyoff(Y, X)`: inside the definition it stands for a strand,
    and a use replaces it by the argument. In the unified grammar it is a `<name>` listed in `<params>`.
16. **`<args>`** are the actual strands of a use, as in `copyoff(A, B)`. Each must be A, B, or a parameter of the
    definition the use is in (so `copyback(Y, X) ≜ copyoff(X, Y)` passes its own parameters on). Nothing else is
    allowed, and the check now enforces that.
17. **One class of names.** Strands, strand parameters, parts and molecule names are all `<name>` (upper case and
    digits). R, W, F (pointers) and A, B (strands) are reserved. What a name is comes from where it is introduced,
    and the static check (`zymeplan.check`) enforces the rules:
    - A, B are always the two strands.
    - A definition's parameters are strands inside it. They must be distinct and not reserved.
    - The arguments of a use must be A, B or the enclosing definition's parameters.
    - `X on S` and `S.bind` need a strand S.
    - The names on the right of a split are parts. A part may not be a reserved name, a strand parameter, or a
      molecule name from a table in the same file. A part named again means the same part, so a later split must
      agree with it.
    - The left of a split is a strand or a part named earlier.
    - Molecule names appear only in tables.
    - A definition's parts are local to it: when it is used they are renamed, so they cannot capture the caller's
      names (`mine(P) ≜ copyoff(P, B)` is fine, although copyoff has its own part P).
    For typesetting, Susan's convention fits this well: pointers in courier with a wide hat (R̂, Ŵ, F̂), and every
    `<name>` in math italic, since its role now comes from context rather than from its spelling.

The syntax now:

```
<plans>       := { <definition> | <table> }
<definition>  := <plan_name> [ "(" <params> ")" ] "≜" <chain>
<params>      := <name> { "," <name> }                    % strand parameters
<table>       := "table" <table_name> <entry> { <entry> } "end"
<entry>       := <name> "⋗" <name> "≜" <chain>            % molecule names; one entry per line;
               | <name> "▶" <name>                        % a pair may be left out (anything)
<chain>       := <plan> { "⊑" <plan> }
<plan>        := <step> { ";" <step> }
<step>        := <assertion> | <action> | <use>
<use>         := <plan_name> [ "(" <args> ")" ]
<args>        := <name> { "," <name> }                    % each A, B or a strand parameter

% ---- declarative
<assertion>   := "{" <fact> { "," <fact> } "}"
<fact>        := <ptr> "@" <place>                         % where a pointer is
               | <ptr> "on" <name>                         % which strand it is on
               | <place> "=" <place>
               | <name> "=" <name> { "+" <name> }         % split: names the parts (for some split)
<place>       := <name> "." ( "start" | "end" | "bind" )  % bind: strands only

% ---- procedural
<action>      := <ptr> "->" <place>                        % move a pointer
               | <ptr> "->" <ptr>                          % to another pointer's place
               | "toggle" <ptr>                            % to the other strand, where it last was there
               | "copy" [ "to" <place> ]                   % bare: to the end of R's strand; afterwards F is unknown
               | "cleave"
               | "skip"

<ptr>         := "R" | "W" | "F"                           % reserved
<name>        := upper { upper | digit }                  % strands, strand parameters, parts, molecules
<plan_name>   := lower { lower | digit | "-" }
<table_name>  := lower { lower | digit | "-" }
```

Parasite example (as in ZP Step 7 with `@`):

```
copyoff(Y, X) ≜ {Y = P} ; W -> Y.end ; R -> X.start ; copy to X.end ; {Y = P + C} ; F -> C.start ; cleave

replicase ≜ copyoff(A, B)
  ⊑ {A = P, B = V + T} ; W -> A.end ; R -> B.start ; copy to T.end ; {A = P + C} ; F -> C.start ; cleave
  ⊑ {A = P, B = V + T, B.bind = B.start} ; F -> A.end ; W -> F ; toggle R ; {R @ B.start} ;
    copy to T.end ; {A = P + C} ; F -> C.start ; cleave

virulent ≜ {B = K + U} ; F -> K.end ; cleave
  ⊑ {B = H + T + U} ; F -> T.end ; cleave

table parasite
  P16 ⋗ PAR ≜ replicase
  PAR ⋗ P16 ≜ virulent
end
```

Results (`zp8_example.py`) are unchanged from ZP Step 7: every level gives smol's modal outcome (94/100, 100/100),
parasitic and virulent are true, self-replication undetermined, hypercycle false.

Other constructs (`zymeplan_constructs.txt`; run on the P16 and Par strings by `zp8_constructs.py`; interpreter
outputs, not smol comparisons):

```
copyall ≜ {A = P} ; R -> B.start ; W -> A.end ; {R on B, W on A} ; copy ; {A = P + C} ; F -> C.start ; cleave
copyback(Y, X) ≜ copyoff(X, Y)
copycut ≜ copyoff(A, B) ; {B = K + U} ; F -> K.end ; cleave
cut ≜ {B = K + U} ; F -> K.end ; cleave
  ⊑ {B = K + U, K = H + T, K.end = T.end} ; F -> T.end ; cleave
park ≜ {A = P} ; F -> B.end ; R -> F ; {R @ B.end} ; F -> A.start ; toggle F ; {F @ B.end} ; toggle F ; {F @ P.start}
mine(P) ≜ copyoff(P, B)

table demo
  M1 ⋗ M2 ≜ copyoff(A, B)
  M2 ⋗ M1 ≜ skip
  M1 ▶ M1
end
```

- `copyall` (bare `copy`, `on`), with P16 as A and Par as B: P16 and Par unchanged, product Par.
- `copyback(A, B)` (parameters passed on): B copies A, so the product is P16.
- `copycut` (a use followed by more steps), with K = Par without its end tag: product Par, then Par is cut, giving a
  45-symbol B and a 5-symbol product (the tag).
- `cut` (a split of a part, equal places), with Par as A and P16 as B; level 1 given K = P16's head, level 2 given K
  and T = `WWRE`: both leave P16's head as B and release the 47-symbol tail.
- `park` (pointer to pointer, toggle there and back): all its facts hold; nothing changes.
- `mine(A)` (no capture): same outcome as `copyoff(A, B)`.
- `table demo` (made-up M1, M2): `skip` (binds, nothing changes), `▶` (no binding), and M2 ⋗ M2 left out.

The static check rejects (messages from the interpreter):
`{R = A.start}` (write `R @ PLACE`); `copyoff(P, B)` outside a definition with parameter P (P is not a strand);
`{A = B + C}` (B is reserved); `{R on P}` (P is not a strand); `bad(X) ≜ {A = X + C}` (a strand parameter cannot be a
part); `{B = M1 + U}` in a file whose table names M1 (a part named like a molecule); `{A = P, P.bind = A.bind}` (bind
is on strands only).

## ZP Step 9: names lists, one move, def_name

Susan, 27 Dec 2026. Exploratory throughout. Interpreter `zymeplan.py` (ZP Step 9 form; copy `zymeplan_zp9.py`).
Parasite example `zymeplan_example_zp9.txt`, checked by `zp9_example.py`; other constructs
`zymeplan_constructs_zp9.txt`, checked by `zp9_constructs.py`.

18. **Arguments are names, not concatenations.** No need found. A parameter stands for a strand, and an argument
    is a whole strand, which is always a single name: A, B, or a parameter of the enclosing definition. A
    concatenation such as `H + T` describes the structure of a string; it is not a strand that pointers can be on.
    The only use for passing structure would come with *part* parameters, which ZymePlan does not have, e.g.
    `cutat(S, X) ≜ F -> X.end ; cleave` used as `cutat(B, K)`. Even then the argument is a single name, and
    `cutat(B, H + T)` would only abbreviate `{K = H + T} ; cutat(B, K)`. So parameters and arguments are both
    `<names>`. Part parameters are parked: nothing needs them yet. `copyoff(A, B + C)` is a syntax error.
19. **One move.** `<ptr> "->" ( <ptr> | <place> )`. No ambiguity: a place always has a `.`, and a `<name>` is never
    R, W or F. (The interpreter already read both forms this way.)
20. **`<def_name>`.** Plans and tables share one kind of name. Suggested name: `<def_name>`, "the name of a
    definition", with a table made a kind of definition in the grammar. A plan and a table may not share a name,
    a name may not be defined twice, and a use must name a plan (not a table). All checked.

The syntax now:

```
<plans>       := { <definition> }
<definition>  := <def_name> [ "(" <names> ")" ] "≜" <chain>         % a plan; the names are strand parameters
               | "table" <def_name> <entry> { <entry> } "end"      % a reaction table
<entry>       := <name> "⋗" <name> "≜" <chain>                     % molecule names; one entry per line;
               | <name> "▶" <name>                                 % a pair may be left out (anything)
<chain>       := <plan> { "⊑" <plan> }
<plan>        := <step> { ";" <step> }
<step>        := <assertion> | <action> | <use>
<use>         := <def_name> [ "(" <names> ")" ]                    % a plan; each name A, B or a strand parameter
<names>       := <name> { "," <name> }

% ---- declarative
<assertion>   := "{" <fact> { "," <fact> } "}"
<fact>        := <ptr> "@" <place>
               | <ptr> "on" <name>
               | <place> "=" <place>
               | <name> "=" <name> { "+" <name> }                  % split
<place>       := <name> "." ( "start" | "end" | "bind" )           % bind: strands only

% ---- procedural
<action>      := <ptr> "->" ( <ptr> | <place> )
               | "toggle" <ptr>
               | "copy" [ "to" <place> ]
               | "cleave"
               | "skip"

<ptr>         := "R" | "W" | "F"
<name>        := upper { upper | digit }                           % not R, W, F; A, B are the strands
<def_name>    := lower { lower | digit | "-" }
```

Name rules (as in ZP Step 8, plus): a `<def_name>` is defined once, as a plan or a table; a use names a plan.

The parasite example is unchanged from ZP Step 8 (nothing in it used the changed parts), and so are its results
(`zp9_example.py`): every level gives smol's modal outcome (94/100, 100/100), parasitic and virulent true,
self-replication undetermined, hypercycle false. The other constructs (`zymeplan_constructs_zp9.txt`) are also
unchanged and give the same interpreter outputs (`zp9_constructs.py`). New static errors: `demo ≜ skip` in a file
with `table demo` (a plan and a table share a name), `copyoff(A, B + C)` (an argument is a name), and the use `demo`
(not a defined plan).

## ZP Step 10: renames, and the language frozen

Susan, 27 Dec 2026. (She also confirmed that ZP Step 9's `<ptt>` meant `<ptr>`, as implemented.)

- `<plans>` is renamed `<plan>`: the single overall plan to implement the reaction network in the table.
- `<plan>` is renamed `<stage>`: one stage in the refinement chain from specification to code.

Nothing else changes. The language is **frozen** at this version: the definition is `zymeplan_definition.md`
(grammar, name rules, meaning in plain English, example, parked items). Interpreter `zymeplan_zp10.py` (the same as
`zymeplan.py` at the freeze); examples `zymeplan_example_zp10.txt` and `zymeplan_constructs_zp10.txt`, checked by
`zp10_example.py` and `zp10_constructs.py`, with the same results as at ZP Step 9.

## ZP Step 11: subscripts and copies in names, so ZymePlan matches the SStr text form; frozen again

Susan, 28 Dec 2026 (items 9–11 of "follow up part 2", after ZPA Step 7). Exploratory design work.

- **9.** A `<name>` may carry an optional subscript, a substring number, and an optional copy superscript:
  `<name> := <base> [ "_" <nat> ] [ "^" "c" <nat> ]`, typeset S<sub>i</sub> and N<sup>ck</sup>.
  - `S_i` (S a strand: A, B or a strand parameter) is the i-th substring of S's starting contents, named first in a
    split of S while S is unchanged. No index when S is not divided.
  - `N^{c1}` is a copy of N, `N^{c2}` a copy of `N^{c1}`; the run checks a copy equals its parent.
  - A plain strand name on the right of a split means its starting contents (as in the text form), so
    `{A = A + B^{c1}}` replaces ZP10's `{A = P} … {A = P + C}`.
  - Clarified: a copy's stop place is fixed when the copy starts (this is what ZP10's interpreter already did).
- **10.** Checked: `zymeplan_zp11.py` runs every ZP10 design unchanged (ZPA1 20/20, ZPA2 36/36, ZPA5 18/18 cases
  against smol), and `zp11_translate.py` rewrites all 30 ZPA designs in the new names (`zp11_designs.txt`): all
  pass the static check, the 29 schematic cases give the same outcomes as the old designs, and the 74 in vivo
  reactions give smol's outcome. One design splits in two: ZPA2's shedover has two in vivo outcomes that the old
  parts covered by one place and the new names cannot, so `shedover-keep` (provisional name) keeps the copy.
  **Frozen** at this version: `zymeplan_definition_zp11.md` (ZP10's `zymeplan_definition.md` is kept as it was).
- **11.** The examples are redone in the new names: `zymeplan_example_zp11.txt` (the parasite pair; every stage
  still gives smol's modal outcome, 94/100 and 100/100 seeds; ZymeSpec props unchanged), checked by
  `zp11_example.py`; `zymeplan_constructs_zp11.txt` with a copy of a copy (`recopy`), run by `zp11_constructs.py`
  with four new error examples for the ZP11 rules.
- Open: the ZymePlan designs still do not write in-place identity copies (the text form keeps them, ZPA Step 7);
  and a strand parameter used as a split part (`bad(X) ≜ {A = X + C}`) is still not flagged, as in ZP10.

## ZP Step 12: plans with SStr lines as assertions

Susan, 28 Dec 2026. Exploratory design work. Proposal: write a refinement chain with SStr textual lines as the
declarative assertions and ZymePlan's actions between them, every string name referring to the original state. Her
copyoff(A, B) chain goes from a specification (start and end lines), to a design step (adding the intermediate
line), to high-level actions, to lower-level actions with the precondition {B.bind = B.start}.

`zp12_cast.py` recasts every plan so far in this form: 30 ZPA designs, the parasite pair, 7 constructs and Susan's
chain, 41 chains in all. The full listing is `zp12_cast.md`. All can be written this way. What more is needed:
- **Facts besides SStr lines**: place equalities (B.bind = B.start), pointer facts (R @ p, R on B). These are in 6
  chains, including Susan's stage 4.
- **Atoms for named parts**: a part the plan names for a place, such as a tag, must be an atom even when the SStr
  lines would not divide the strand. In replicase B = B₁ + B₂ with B₂ = OYHOB; virulent and cut name WWRE. The atoms
  are fixed for the whole chain, so an abstract stage also uses a later stage's finer atoms.
- **Strand names mean the original strand**: 14 places in 12 designs that ZP11 named by a strand as it is now are
  renamed by an atom. All could be named.
  - After a cleave: retail W → B₁.end, not B.end.
  - After an extension: regrow copy to B₁ᶜ¹.end, not A.end.
- ZP11's splits of a changed strand agree with the SStr lines, so they are dropped.
- Not arising here, but would need more:
  - two separate first copies of one atom (both Xᶜ¹);
  - a place on an empty strand ⊥;
  - in-place identity copies, which no plan action yet makes.
- Susan's stage 3 has `F -> B^{c1}.end ; cleave`, which releases nothing, because cleave releases what lies after
  F. It should be `F -> B^{c1}.start` (or A.end, the same place in that line). With that, both her stages match the
  specification on P16 ⋗ PAR.

## ZP Step 13: kinds of assertion, tags, places, copy names

Susan, 28 Dec 2026, comments on ZP Step 12. Exploratory design work.

- **Three kinds of assertion**, all written {…} for now:
  - (a) SStr lines, which the plan's actions must establish;
  - (b) facts that follow from ZymeCode semantics and act as checks;
  - (c) conditions that the implementation must establish.
  The facts in the 41 recast chains fall into these kinds as follows:
  - B.bind = B.start is (c).
  - R @ B.start (replicase), R on B and W on A (copyall), and park's pointer facts are (b).
  - cut's B₂.end = B₃.start follows from the SStr line, so it is (b).
  - Other (c) candidates: a search template first matching where the plan means (ZP10's parked "first occurrence"
    fact), and a POINTERS variant that fixes a pointer to one strand.
- **Tags are not needed in the plan.** In every case the tag's place is already an SStr atom edge.
  - replicase: OYHOB is Par's last 5 symbols, so B₂.end = B.end.
  - virulent and cut: the end of WWRE is the cut, which is B₁.end of the SStr line B₁ + B₂.
  - So the tag is a ZymeCode detail, and so is the stage that named it: those stages equal the stage before at plan
    level. ZP Step 12's chain-wide finer atoms go away with it.
- **"The strand as it is now" is not needed.** The 14 renamed places fall into two patterns:
  - 6 are the end of something copied on: regrow and its variants, copy to B₁ᶜ¹.end.
  - 8 are named by the atoms that survive a cleave or overwrite: retail ×4, pinch, shed-regrow ×2, regrow-all's R.
  - The only remaining uses would be a bare `copy`, which could equally name the last atom, and a definition used
    after its strands have changed. Neither arises in the 41.
- **Copy names.** ᶜᵏ is a generation count. Susan proposed B^{c1,2} for a second first-generation copy of B. It works if:
  - the instance number counts copies of the same atom and generation, in order of creation, over the whole
    reaction, products included;
  - it is omitted when it is 1.
  - The name does not record which copy a later generation came from; the line where it appears does.
  - A lighter alternative is a prime: Bᶜ¹, Bᶜ¹′.
- **A place on ⊥ is never needed.** Withdrawn from ZP Step 12. In smol, a cleave that leaves either strand empty ends
  the reaction (`src/reaction.rs` 695–699, ActiveDestroyed / PassiveDestroyed), so no step follows ⊥.
- **The in-place copy needs no new action.** R → A.start ; W → A.start ; copy to A.end gives { Aᶜ¹ , B } in ZP11. It
  belongs only in a ZymeCode-level stage that mirrors the code (for example release's code copies A₃ over itself,
  giving A₁+A₂+A₃ᶜ¹), which matters for in vivo mutation.

## ZP Step 14: assertions after every copy and cleave, copy-tree superscripts, sem: and req:

Susan, 28 Dec 2026. Exploratory design work.

- **i) Static semantics, not syntax.** Every copy and cleave must be followed at once by an SStr assertion saying
  what it achieves.
- **ii) Copy names follow the copy tree.** B¹ is the first copy of B and B² the second. B<sup>1,1</sup> is the first
  copy of B¹ (the old Bᶜ²). The generation is the length of the list, and the parent is the list minus its last
  number.
- **iii) Marked facts.** `{sem: …}` is a fact established by the semantics, kept as a check. `{req: …}` is a
  condition ZymeCode must make hold. A plain `{…}` is an SStr line.

Checked by `zp14_tree.py`, a small interpreter for plans in the new syntax that follows every symbol's copy-tree
path. It uses ZymePlan's action semantics as in `zymeplan_zp11.py`.
- Every SStr assertion in the four worked plans matches the state.
- Every sem: fact holds, and every req: condition holds on the test strings.
- The final strings equal those of the ZP11 designs copyoff, regrow and autocopyoff-run.
- Assertion-only stages (the specification and design stages) agree with the first and last lines of the actions
  stage and keep their order.
- A plan ending in a bare cleave is flagged by the static check.

Two points about the naming:
- Numbering is per atom, so one copy event can give mixed numbers. If B₂ is copied alone and then B₁ + B₂ together,
  the second copy is B₁¹ + B₂² (checked).
- A superscript without the c can read like a power (B₁²).

<p><img src="zp14_copyoff.png" alt="copyoff(A, B), four stages, in the new syntax" style="max-width:100%"></p>
<p><img src="zp14_twocopy.png" alt="twocopy(A, B): two copies of B and a copy of part of the first" style="max-width:100%"></p>
<p><img src="zp14_regrow.png" alt="regrow(A, B) in the new syntax" style="max-width:100%"></p>
<p><img src="zp14_autocopyoff_run.png" alt="autocopyoff-run(A, B) in the new syntax" style="max-width:100%"></p>

## ZP Step 15: final syntax frozen, and an interpreter

Susan, 28 Dec 2026. Exploratory design work.

- Agreed:
  - per-atom copy numbering is fine, because the SStr lines show what was copied where;
  - a superscript that reads like a power is acceptable, because an X¹ always comes before an X².
- **New static rule:** the initial SStr line has no superscripts (and no products or ⊥).
- **Frozen** as `zymeplan_definition_zp15.md`, which covers the grammar, names, static semantics, the meaning as
  symbolic execution, refinement, implementability and the parked items. ZP11's and ZP10's definitions are kept.
- **Interpreter** `zymeplan_zp15.py`. It executes plans symbolically: atoms, with no strings. It reports five kinds
  of problem (syntax, static, dynamic, refinement, implementable) with line numbers and, where it can, a suggested
  fix.
  - **Implementable** follows smol's opcodes (`src/reaction.rs`): F is moved only by a search on its own strand; R
    and W move only to F; any pointer can toggle.
  - Magic moves in a final stage are lowered automatically.
- **Existing plans** all pass. `zymeplan_examples_zp15.txt` has 11 chains: copyoff in four stages, the parasite pair
  and its table, copyback, twocopy, copyall, recopy, copycut and park. `zp15_designs.txt` has the 30 ZPA designs,
  each as specification ⊑ design ⊑ lowered. Both are written by `zp15_make.py`.
  - The interpreter caught one error in my own twocopy example: `B.bind = B.start` with B divided, so it must be
    `B_1.start`.
- **Errors:** `zp15_errors.py` makes 24 small changes and shows what the interpreter says.
- **Length conditions:** each copy that writes over atoms needs a length condition. For example, shedover needs
  |X| = |Y<sub>2</sub>|, and regrow needs |Y + X<sub>1</sub><sup>1</sup>| ≥ |X<sub>3</sub>|. The interpreter reads
  these from the SStr lines and reports them for 8 designs.

## ZP Step 16: a web editor and interpreter

Susan, 28 Dec 2026. Exploratory design work.

- **Editor** at `tango-qa/zymeplan-editor/` (sources in `analyses/web/zymeplan-editor/`, built by
  `zp16_build_editor.py`).
- **Interpreter:** the browser runs the same file, `zymeplan_zp15.py`, under Pyodide, so the stand-alone and web
  interpreters cannot drift apart. The new functions `web_check`, `web_state` and `web_lower` (and `add_lowered`,
  now also used by `zp15_make.py`) are the web app's interface. The stand-alone output is unchanged.
- **Syntax-directed editing:**
  - ZP15 highlighting.
  - Problems in the gutter and in a tab, with suggested fixes.
  - A palette offering only the steps that make sense at the cursor, given the interpreter's state there.
  - After a copy or cleave, the SStr line is filled in when it is the only one possible.
  - The state at the cursor, an automatic lowered stage, and a typeset view.
- **Plans drop-down:** 45 plans (the worked examples, the ZPA designs, the 24 error cases, and a blank plan).
- **Sync check:**
  - The build records the interpreter's sha256.
  - It also records the stand-alone checker's result for every plan.
  - In the browser, all 45 web results matched those.

## ZP Step 17: editor changes

Susan, 28 Dec 2026. Exploratory design work.

- **Gutter:** the line numbers now scroll with the text, and the gutter is the height of the text box.
- **Pretty-printing as you go**, by the new `format_plan` in `zymeplan_zp15.py`:
  - actions 2 spaces in, assertions 4;
  - ⊑ on a line by itself at the definition's margin (a table's entries 2 in, their stages 2 further);
  - trailing comments kept in their column where they fit.
- **Editor behaviour:**
  - The caret's line is laid out when the cursor leaves it.
  - The Typeset pane shows the laid-out plan.
  - `--format` on the command line prints the same layout.
- **Highlighting:** `end` and the places `.start`/`.end`/`.bind` are plain; R, W and F are bold (and coloured in
  Typeset too).
- **Sync check:** `zp16_build_editor.py` checks that layout changes nothing the interpreter says (problems at the
  moved lines, length conditions) and that layout is idempotent. All 45 editor plans pass, and the web results
  match the stand-alone ones (45/45).

## ZP Step 18: more editor changes

Susan, 28 Dec 2026. Exploratory design work.

- **New plan:** the drop-down starts with "new plan (an empty editor)" and "new plan from a template".
- **Layout and undo:**
  - Every change the editor makes (Add lowered stage, New definition, palette inserts, Enter with the layout of the
    line left, Tab) goes through one path. That path lays the text out first, then replaces only the part that
    changed as one undoable edit.
  - So a lowered stage is laid out at once, and one Ctrl+Z removes it.
  - After an undo or redo, the layout waits for the next real edit.
- **Download** as plain text (laid out; pastes back into the editor) or as LaTeX:
  - The LaTeX is a `longtable` of code and comments, needing amssymb, longtable and array, with its style in
    `\providecommand` macros. (It was a `tabular` at first.)
  - It is written by `latex_plan` in `zymeplan_zp15.py` (`--latex` on the command line).
- **Compiled check** (David, the same day, once LaTeX was installed): `zp18_latex_check.py` builds every editor
  plan's LaTeX with `latexmk -pdf` in a minimal article.
  - All 46 build, with no errors and no overfull boxes. Pasting two fragments into one document also builds.
  - The first tabular version also built, but 4 long plans ran off the bottom of the page (a tabular cannot break)
    and 5 had lines too wide.
  - It is now a longtable, which breaks across pages: the 30 designs take 17 pages.
  - The comment column takes the width LaTeX measures as left beside the widest code, at least a quarter of the
    line, and long comments wrap. `\zpcmwidth` overrides it.
  - An empty plan gives a one-line note instead of an empty table.
  - Below, copyoff as compiled by pdflatex (`zp18_copyoff_latex.tex`):

<p><img src="zp18_copyoff_latex.png" alt="copyoff's LaTeX, compiled by pdflatex" style="max-width:100%"></p>

## ZP Step 19: LaTeX tweaks, a new indentation rule, reloading a plan

Susan, 28 Dec 2026. Exploratory design work.

- **New indentation rule (editor, Typeset pane and LaTeX):** assertions one unit in (2 spaces, 1em) and actions two
  units (4 spaces, 2em). `format_plan` in `zymeplan_zp15.py`; Enter now starts a line at action depth.
- **LaTeX (`latex_plan`):**
  - no editor header lines: they are no longer in the plans at all;
  - pointers `\widehat{\mathtt{R}}`;
  - commas plain `,` (math spacing);
  - a `%-------------------` line after the `\providecommand` list;
  - rows end `\\*`, so a page cannot break inside a stage; it may break after a ⊑ line, and also at the blank line
    between two definitions.
- **Reloading:** after a load the Plan menu goes back to "Load a plan…", so choosing a plan, even the one already
  loaded, always replaces the whole editor. The plan loaded is named beside the menu. A load is one undoable edit,
  so Ctrl+Z brings back what it replaced.
- **Checks:**
  - `zp18_latex_check.py`: all 46 plans compile with latexmk, with no errors and no overfull boxes; the 30 designs
    take 19 pages (17 before, because breaks are now only between stages).
  - The build: interpreter copy identical, and layout changes no results (46/46).
  - In the browser, the web results match the stand-alone ones (46/46).

<p><img src="zp19_copyoff_latex.png" alt="copyoff's LaTeX, compiled by pdflatex" style="max-width:100%"></p>

## ZP Step 20: download names, typeset hats, breaks confirmed

Susan, 28 Dec 2026. Exploratory design work.

- **Download names:** `zymeplan.<name>.txt` or `.tex`. The name is the definition at the cursor, else the plan's
  first definition or table, else `plan`. For example, `zymeplan.copyoff.tex`.
- **Typeset hats:** the CSS hat over R, W and F was drawn as a v. Its two halves were swapped; it is now ^ (below,
  zoomed from the Typeset tab).
- **Page breaks between definitions:** Susan confirmed the ZP19 rule. In the compiled PDFs, every one of the 26
  page breaks in the multi-page plans falls after a ⊑ line or between definitions (checked with `pdftotext`).

<p><img src="zp20_hats.png" alt="pointer hats in the Typeset tab, now ^ shaped" style="max-width:360px"></p>

## ZP Step 21: the ZymeCode compiler

Susan, 28 Dec 2026. Exploratory design work: a compiler from a ZymePlan final stage to Stringmol strands, checked in
the real smol.

**The compiler** (`zymecode_zp21.py`) takes the final stage of a definition, or every X ⋗ Y entry of a table. It
works towards each copy and cleave, rather than translating each step:

- Before a copy it puts R and W where the stage says, and before a cleave it puts F there. It uses the cheapest
  opcodes: nothing if the pointer is already there; a toggle (`^B`, `^C`, `^D`) if the pointer's remembered place on
  the other strand is right; otherwise a search (`$` + label, after `^D` if F must change strands) and then `>B` or
  `>C`. So a pointer moves, or changes strands, only when the next copy or cleave needs it.
- **A copy to the end of R's strand** is smol's loop `$=?>A`. It is exact for any length.
- **A copy that stops inside a strand** is unrolled: one `=` per symbol. It is exact for the lengths the compiler
  chose, and the length conditions the plan derives (such as |X| = |Y<sub>2</sub>|) are met by padding the fillers.
- **A copy that includes the code itself** (the autocopyoff family) cannot be counted. It loops until R reaches a tag,
  `$=?lab>A`, and then copies the tag with `===`, as Simon's replicase does.
- **Strand layout.** Each strand has a binding site at its start (8 letters: `EEFFEEFF` and its complement
  `RRSSRRSS`). Both sites start at index 0, so binding ties and the initiator executes, as X ⋗ Y says. The code
  follows the executor's site. Each atom whose end a search must find gets a 3-letter tag there. A search lands one
  past its tag.
- **Alphabets.** Separate letter sets are used for code arguments (A–D), binding (E F / R S), tags (G–K), labels
  (their complements T–X) and fillers (L M), so no stray match can occur.
- **Strand starts.** A strand's start is reached through its binding site, or by `$L`, a search for a letter that is
  absent (smol then sets F to 0 with P = 1).

**Stochastic stops.** smol's `?lab` test passes with P = (score/len)<sup>len</sup>. When R is one symbol before a
3-letter tag, P = (2/3)<sup>3</sup> ≈ 0.30, so a single test often stops the copy early. The compiler therefore
repeats the test (`?lab>A?lab>A…`): a false stop then needs every repeat to pass at the same R. It adds repeats until
the chance the whole reaction is exact is at least 0.999, which took 6 or 7. That chance is computed exactly in the
Python copy of smol, by following every branch of every `?` test and merging branches that reach the same machine
state.

**Tested in smol** (`zp21_test.py`; smol-react, mutation off):

- All 40 compiled definitions and tables do exactly what their final SStr line says (`--exact-p1 --final`). This
  includes both entries of the parasite table and all 30 designs. The Python copy of smol gives the same strands and
  products in every case.
- **The five self-copies, over 2000 seeds:**
  - with the repeated tests, 1998–2000 of 2000 were exact (predicted 0.9993);
  - with a single test, autocopyoff gave 1321/2000 (predicted 0.678), autocopyoff-run 989/2000 (0.479),
    autocopyoff-shed 625/2000 (0.311) and shed-regrow 1374/2000 (0.678).

  The predictions agree with smol to within sampling error.
- **Reactions the plan does not mention.** In 9 designs (the regrow family, retail2, spit2 and pinch), the executor
  also binds a copy of itself, with P = 0.55–0.70. Long runs of `=` and other opcodes are self-complementary. In 5 of
  these the self-reaction releases a product. The plans say nothing about such reactions; they would matter on the
  grid.

**In the editor:** a *ZymeCode strands* button and a *ZymeCode* tab. They compile the definition or table at the
cursor and show:

- the strands, coloured by binding site, code, filler and tag;
- each piece of code with what it is for;
- the result of running the strands in the Python copy of smol, with the chance of an exact result;
- a smol-react pairs file to download.

The editor runs `zymecode_zp21.py` itself (Pyodide). The build checks that the copy is identical, and that every
definition in the menu compiles and runs as planned (62/62).

**Limits.** In a table, each molecule may execute in only one entry, and only end-of-strand copies are compiled
there. A binding site inside a strand (a `req:` that ties `.bind` to an interior edge) is laid out with padding, but
none of the plans needs it.

<p><img src="zp21_zymecode_tab.png" alt="the ZymeCode tab for the parasite table" style="max-width:760px"></p>

The compiled strands (from `data/zp21/results.json`):

- **copyoff** (worked example): Y = `EEFFEEFF^B$TUV>C$=?>A$TUV%}LMLGHI` , X = `RRSSRRSSMLM`. smol: as planned
- **replicase** (worked example): A = `EEFFEEFF^B$TUV>C$=?>A$TUV%}LMLGHI` , B = `RRSSRRSSMLM`. smol: as planned
- **virulent** (worked example): A = `EEFFEEFF^D$TUV%}LML` , B = `RRSSRRSSMLMGHILLL`. smol: as planned
- **parasite** (worked example): P16 = `EEFFEEFF^B$TUV>C$=?>A$TUV%}LMLGHJMLMGHI` , PAR = `RRSSRRSS^D$TUW%}MMM`. smol: as planned
- **copyback** (worked example): X = `EEFFEEFF^B$TUV>C$=?>A$TUV%}LMLGHI` , Y = `RRSSRRSSMLM`. smol: as planned
- **twocopy** (worked example): A = `EEFFEEFF^B$TUV>C$=?>A^D>B$=?>A$TUX%$TUW>B^D$TUX>C$=?>A$TUV%}LMLGHI` , B = `RRSSRRSSMLMGHJLLLGHK`. smol: as planned
- **copyall** (worked example): A = `EEFFEEFF^B$TUV>C$=?>A$TUV%}LMLGHI` , B = `RRSSRRSSMLM`. smol: as planned
- **recopy** (worked example): A = `EEFFEEFF^B$TUV>C$=?>A$TUV>B^D$TUW>C$=?>A}LMLGHI` , B = `RRSSRRSSMLMGHJ`. smol: as planned
- **copycut** (worked example): A = `EEFFEEFF^B$TUV>C$=?>A$TUV%^D$TUW%}LMLGHI` , B = `RRSSRRSSMLMGHJLLL`. smol: as planned
- **park** (worked example): A = `EEFFEEFF}LML` , B = `RRSSRRSSMLM`. smol: as planned
- **copyoff** (design): Y = `EEFFEEFF^B$TUV>C$=?>A$TUV%}LMLGHI` , X = `RRSSRRSSMLM`. smol: as planned
- **shed** (design): Y = `EEFFEEFF^B$TUW>C$=?>A$TUV%}LMLGHIMLMGHJ` , X = `RRSSRRSSLLL`. smol: as planned
- **shedpart** (design): Y = `EEFFEEFF^D$TUX>B^D$TUW>C$=?>A$TUV%}LMLGHIMLMGHJ` , X = `RRSSRRSSLLLGHKMMM`. smol: as planned
- **shedall** (design): Y = `EEFFEEFF^B$TUV>C$=?>A$L%}LMLGHI` , X = `RRSSRRSSMLM`. smol: as planned
- **retail** (design): Y = `EEFFEEFF^D$TUV%>C$=?>A}LML` , X = `RRSSRRSSMLMGHILLL`. smol: as planned
- **retailpart** (design): Y = `EEFFEEFF^D$TUW%>C^D$TUV>B$=?>A}LMLGHIMLM` , X = `RRSSRRSSLLLGHJMMM`. smol: as planned
- **retail2** (design): Y = `EEFFEEFF^D$TUV%>C$=?>A^D%}LML` , X = `RRSSRRSSMLMGHILLL`. smol: as planned
- **retailpart2** (design): Y = `EEFFEEFF^D$TUX%>C^D$TUV>B$=?>A^D$TUW%}LMLGHIMLM` , X = `RRSSRRSSLLLGHJMMMGHKLML`. smol: as planned
- **regrow** (design): Y = `EEFFEEFF^B$TUV>C===========^B^D$TUW>C$=?>A^D%}LMLGHI` , X = `RRSSRRSSMLMLLLGHJMMM`. smol: as planned
- **regrow-onto** (design): Y = `EEFFEEFF^B$TUV>C===========^B^D$TUW>C$=?>A^D%}LMLGHI` , X = `RRSSRRSSMLMLLLGHJ`. smol: as planned
- **regrow-from** (design): Y = `EEFFEEFF^B$TUW>C===========$TUV>B^D$TUX>C$=?>A^D%}LMLGHIMLMGHJ` , X = `RRSSRRSSLLLMMMGHKLML`. smol: as planned
- **regrow-over** (design): Y = `EEFFEEFF^B$TUW>C===========$TUV>B^D$TUX>C$=?>A^D%}LMLGHIMLMGHJLLL` , X = `RRSSRRSSMMMLMLGHKMLM`. smol: as planned
- **inert** (design): A = `EEFFEEFF}LML` , B = `RRSSRRSSMLM`. smol: as planned
- **copyoffpart** (design): Y = `EEFFEEFF^D$TUW>B^D$TUV>C===%}LMLGHI` , X = `RRSSRRSSMLMGHJLLLMMM`. smol: as planned
- **graft** (design): Y = `EEFFEEFF^B$TUV>C$=?>A$TUW%}LMLGHI` , X = `RRSSRRSSMLMGHJLLL`. smol: as planned
- **spit2** (design): Y = `EEFFEEFF^B$TUW>C===========$TUV>B===$TUW%}LMLGHIMLMLLLGHJ` , X = `RRSSRRSSMMMLML`. smol: as planned
- **shedover** (design): Y = `EEFFEEFF^B$TUV>C$=?>A$TUV%}LMLGHIMLMLMLMLMLMLLL` , X = `RRSSRRSSMMM`. smol: as planned
- **pinch** (design): Y = `EEFFEEFF^B$TUW>C===========$TUV%===}LMLGHIMLMGHJ` , X = `RRSSRRSSLLLMMMLML`. smol: as planned
- **donateshed** (design): Y = `EEFFEEFF^D$TUW>C$=?>A$TUV%}LMLGHIMLM` , X = `RRSSRRSSLLLGHJ`. smol: as planned
- **regrow-over-onto** (design): Y = `EEFFEEFF^B$TUW>C===========$TUV>B^D$TUX>C$=?>A^D%}LMLGHIMLMGHJLLL` , X = `RRSSRRSSMMMLMLGHK`. smol: as planned
- **regrow-all** (design): Y = `EEFFEEFF^B$TUV>C===========^B^D$TUW>C$=?>A^D$L%}LMLGHIMLM` , X = `RRSSRRSSLLLMMMGHJ`. smol: as planned
- **release** (design): Y = `EEFFEEFF$TUV%}LMLGHIMLM` , X = `RRSSRRSSLLL`. smol: as planned
- **releaseall** (design): Y = `EEFFEEFF%}LML` , X = `RRSSRRSSMLM`. smol: as planned
- **autocopyoff** (design): Y = `EEFFEEFF$TUV>C$=?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A===$TUV%}LMLGHI` , X = `RRSSRRSSMLM`. smol: as planned; 1999/2000 seeds exact
- **autocopyoffpart** (design): Y = `EEFFEEFF$TUV>B$TUW>C===%}LMLGHIMLMLLLGHJ` , X = `RRSSRRSSMMM`. smol: as planned
- **autocopyoff-run** (design): Y = `EEFFEEFF$TUW>C$=?TUW>A?TUW>A?TUW>A?TUW>A?TUW>A?TUW>A===$=?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A===$TUW%}LMLGHIMLMGHJ` , X = `RRSSRRSSLLL`. smol: as planned; 1998/2000 seeds exact
- **autocopyoff-over** (design): Y = `EEFFEEFF$TUW>C$=?TUW>A?TUW>A?TUW>A?TUW>A?TUW>A?TUW>A===$=?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A===$TUW%}LMLGHIMLMGHJLLL` , X = `RRSSRRSSMMM`. smol: as planned; 1998/2000 seeds exact
- **autocopyoff-shed** (design): Y = `EEFFEEFF$TUW>C$=?TUW>A?TUW>A?TUW>A?TUW>A?TUW>A?TUW>A?TUW>A===$TUV%}LMLGHIMLMGHJ` , X = `RRSSRRSSLLL`. smol: as planned; 1999/2000 seeds exact
- **shed-regrow** (design): Y = `EEFFEEFF$TUV%>C$=?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A===}LMLGHIMLM` , X = `RRSSRRSSLLL`. smol: as planned; 2000/2000 seeds exact
- **shedover-keep** (design): Y = `EEFFEEFF^B$TUV>C$=?>A$TUW%}LMLGHIMLMLMLMLMLMLMLLLL` , X = `RRSSRRSSMMMGHJ`. smol: as planned

## ZP Step 22: a final stage with no actions is not implementable

Susan, 28 Dec 2026. Exploratory design work.

- **Item 4.** Susan loaded copyoff and deleted its last two stages, leaving only the specification and the design
  (SStr lines only). The Problems tab said every final stage was implementable, but the ZymeCode tab correctly
  refused to compile it.
- **The fix.** `check_chain` in `zymeplan_zp15.py` now reports an *implementable* problem when a chain's final stage
  has no actions and its SStr lines change the strands. Such a stage is a specification or a design, so there is
  nothing for Stringmol to carry out. The suggested fix is to refine the stage (⊑) to a stage of actions.
- **What is not flagged.** A stage whose lines are all the same is still implementable. The *inert* design is one
  such stage, and the compiler gives it just `}`.
- **Checks.**
  - The worked examples and the 30 designs still have no problems.
  - The only menu entry whose result changes is "new plan from a template". It now shows this problem, which is
    correct, since its design stage has no actions yet.
  - The editor copy of `zymeplan_zp15.py` is identical, and the build reports "LaTeX written for 46/46 plans" and
    "pretty-printing kept the result for 46/46 plans".
  - ZymeCode still compiles 62/62 menu definitions.
  - In the browser, Susan's case now shows: "copyoff, final stage: it has no actions, only SStr lines (a
    specification or design), so there is nothing for Stringmol to carry out".

## ZP Step 23: the problem kind is renamed "implementation"

Susan, 28 Dec 2026. Exploratory design work.

- Susan pointed out that the tag on the problem read "implementable". That seems to say the stage *is*
  implementable, so not a problem. The problem is that the stage is *not* implementable, so it is now an
  **implementation** problem.
- The change is in `zymeplan_zp15.py` (the problem kind, and its entry in the list of checks), in the editor's help
  text and problem colour, and in the error cases in the menu (`zp15_errors.py`).
- The wording "every final stage is implementable" stays when there are no problems, because there it is true.
- Checks:
  - the editor copy of the interpreter is identical;
  - layout and LaTeX are unchanged for 46/46 plans;
  - ZymeCode still compiles 62/62;
  - in the browser, Susan's ZP22 case now shows the tag IMPLEMENTATION.

## ZP Step 24: a founder plan

Susan, 28 Dec 2026: "Write a plan that says A copies itself (like the founders do), in order to design a new
founder". Exploratory design work.

A Tango founder does not copy its own strand. It binds a second molecule of its own kind, copies that one, and
releases the copy. So the plan is a table with one entry, a molecule reacting with itself, and the definition says
what that reaction does (`zp24_founder.txt`, also in the editor's Plan menu):

```
founder ≜
  { A , B }                    %-- A executes; B is another copy of the same molecule
  { A , B , B^1 }              %-- A and B unchanged; the product is a copy of B, a new founder
⊑ { A , B }
  { A+B^1 , B }                %-- design: copy B onto the end of A
  { A , B , B^1 }
⊑ { req: B.bind = B.start }    %-- needed by toggle R; ZymeCode's binding must give it
  { A , B }
  F -> A.end                   %-- a search: the end of A
  W -> F                       %-- W writes after A
  toggle R                     %-- R to where it last was on B: B.bind
  { sem: R @ B.bind }
  copy                         %-- all of B
  { A+B^1 , B }
  F -> B^1.start               %-- where to cleave
  cleave                       %-- release the new founder
  { A , B , B^1 }

table founders
  FND ⋗ FND ≜ founder
end
```

`FND ⋗ FND` is what makes it a founder. Without the table, `founder` is just "A copies B" (it is copyoff).
ZymePlan already accepts an entry whose two molecules are the same.

**Compiling it.** The compiler now handles X ⋗ X.

- **Binding site.** One molecule must bind a copy of itself. So its binding site is self-complementary,
  `EEEEEERRRRRR`: the E half of one molecule pairs with the R half of the other.
- **Offset binding.** That binding is offset by 6. The executor's pointers start inside its own site, which is not an
  atom edge, so the compiler does not rely on them. The partner's pointers start at its start, which gives the
  plan's `req: B.bind = B.start`. Either molecule may execute; they are the same, so the outcome is the same.
- **Tags.** The two strands are the same string, so one tag serves both. A search for "the end of A" finds A's tag
  before the copy's, which is what `F -> B^1.start` needs.

The result is one 37-symbol molecule:

FND = `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLGHI`

Its code is the founder engine `^B $TUV >C $=?>A $TUV %`:

- `^B`: R to the partner (at its start);
- `$TUV >C`: W to the end of the executor (its tag `GHI`);
- `$=?>A`: copy all of the partner;
- `$TUV %`: cleave just after the executor's tag, which releases the copy.

**In smol-react** (mutation off): FND with FND binds with P = 1.000 (alignment s1=0–6, s2=6–12, score 6). In 132
steps it releases an exact copy of FND and leaves both molecules unchanged. This held with `--exact-p1` and over
seeds; there are no stochastic tests in this code. 42/42 compiled plans now pass `zp21_test.py`.

**Not yet tested.**

- It is compiled for the default pointers (2222). Under the Tango POINTERS conditions, where some pointers cannot
  change sides, `^B` may not reach the partner.
- It has not been run on the grid, with mutation on copy.

## ZP Step 25: ZymeCode tab tweaks

Susan, 28 Dec 2026. Exploratory design work.

- **Search targets.** Each search's explanation now names its target, the complement of its label. For example,
  `$TUV`: "F to FND.end (search for FND's end tag GHI): for W". The tag-stop loops of the self-copies name their tag
  in the same way. The strand-start search `$L` says that it searches for `Y`, which is nowhere on the strand.
- **Binding-site colours.** A binding site (`EEFFEEFF`, or the E half of a self-binding site) and its complement
  (`RRSSRRSS`, or the R half) are now shown in different colours, blue and purple. This holds whether they are on
  different strands or both on one self-binding strand, as with FND below.
- **Self-pairs.** For an X ⋗ X entry the tab now says "either molecule may execute (they are the same)". It used to
  say "the partner executes". A note explains that X′ in the explanations is the other copy of X.
- The strands are unchanged. Checks:
  - zp21_test.py: 42/42 compiled plans still behave in smol-react as their final SStr line says;
  - the editor build: the compiler copy is identical, and 64/64 menu definitions compile.

<p><img src="zp25_zymecode_founder.png" alt="the ZymeCode tab for the founder table" style="max-width:760px"></p>

## ZP Step 26: a decompiler, closing the loop

Susan, 28 Dec 2026. Exploratory design work.

**The decompiler** (`zymedecode_zp26.py`) takes two strands, x initiating with y. It runs the reaction in
zymecode_zp21's Python copy of smol (classic chemistry, mutation off), traces what each instruction does, and writes
a ZymePlan definition:

- **Specification:** the initial line and the final line.
- **Literal stage:** every move, toggle, copy and cleave the reaction made, in order. Each step's comment gives the
  code that did it (`$BLUBO`, or "the 56 = of a copy loop").
- **Optimised stage** (when it differs): the literal stage with redundant moves, toggles and `req:` facts removed.
  Steps are dropped greedily, as long as the ZP15 interpreter still runs the stage to the same SStr lines and the
  stage stays implementable. It is the final stage of the plan, and the literal stage comes before it.

How the plan is built:

- **Coarse atoms.** A strand is divided only where the plan needs an atom edge: where a copy starts or stops, where
  W starts or stops writing, where F is put, where a cleave cuts, and at a binding place that is used.
  - Each symbol's origin is followed through copies, so a copy of part of an atom divides the original.
  - When x and y are the same molecule, both strands get the same division. The plan then also gets a table
    `M ⋗ M ≜ …` (as for the founder, ZP Step 24), so it compiles to one molecule.
- **Code mechanics are left out:** the instruction pointer (`>A` jumps, `^A`), the `?` tests, and F when it is only
  a loop's anchor (a `$` that a `>A` jumps back to).
- **Copies.** All the `=` of one copy become one `copy to …`, whether they come from a loop, an unrolled run or both.
  A copy run is split where R reaches what that copy wrote. ZymePlan copies never read their own output.
- **F after a copy.** ZymePlan says F is unknown after a copy. If the code then uses F where the copy loop left it,
  the plan says where that is, with an explicit `F -> …` step.

**What ZymePlan cannot say, and what the decompiler does instead:**

- **A copy of a strand onto itself.** Here R and W are at the same place, so every symbol is written over itself.
  - The code-first molecules all start with such a loop, `$=?>`, over their own strand. It changes nothing, but it
    moves R and W to the end.
  - ZymePlan's copy cannot have W inside what it reads. So the decompiler writes a stage saying what the loop
    amounts to, `R -> A.end ; W -> A.end` (magic moves). It follows that with the ZP15 lowering of the stage, then
    the lowering optimised.
  - That final stage is implementable, but it is not the molecule's own mechanism. This happened in 26 of the 53
    pairs.
- **Choice.** A reaction with probabilistic tests is decompiled along its most likely path, and the plan gives that
  path's chance. Four pairs had such tests, all in repl1_b and repl1_c, and in each the path's chance is 1.0000.
- **A reaction that does not end.** repl2_a's B with A and B with B run out of steps (20000) in smol-react too, so
  there is no final line. These are the only 2 of the 55 pairs that cannot be decompiled.
- **Which molecule executes.** smol decides this, not the plan: the molecule whose binding alignment starts later
  executes. In 8 pairs the partner executes, and the plan's A is then the second molecule.

**A. Strands from the orig 2222 runs.** The 19 examples in `data/orig2222_examples.json` give 55 ordered pairs.

- **53 decompiled.**
  - For all 53 original pairs, the real smol-react gives the same result as the Python copy.
  - All 53 plans pass the ZP15 checker with no problems (`data/zp26/decompiled_plans.txt`).
  - 19 have an optimised stage, and 26 have a copy onto itself.
- **All compiled.** Every plan's final stage compiles, as do the 19 optimised stages. All 53 + 19 compiled
  molecules do exactly what their plan says in the real smol-react (`--exact-p1`).
- **The compiled strands are longer:** 36.4 symbols on average, against 26.2. They have a binding site, tags and
  fillers, and they spell out mechanisms the originals get from tricks.
- **Self-binding at the same index.** Six molecules bind a copy of themselves at the same index on both strands,
  through self-complementary opcodes (`>$$$`). They are jumper1_b A and B, jumper2_a A and B, and para12_a R and P.
  - The compiler now gives such a molecule the site `????????`. Opcodes are self-complementary, and a bare `?` does
    nothing as code unless R is at the end.
  - That site binds with P = 0.56–0.58, not 1.

**Example 1: selfrep_a with itself.** The original is `$=?>$VB^BC$=?>$B%O`. The plan has the copy onto itself as
magic moves, then their lowering, then the optimised stage:

```
%-- decompiled by zymedecode_zp26.py (ZP Step 26)
%-- A = $=?>$VB^BC$=?>$B%O
%-- B = $=?>$VB^BC$=?>$B%O
decomp ≜
  { A , B }
  { A , B , B^1 }
⊑
  { req: A.bind = A.start }        %-- where the binding puts the pointers on A
  { req: B.bind = B.start }        %-- where the binding puts the pointers on B
  { A , B }
    R -> A.end                     %-- the 18 = of a copy of A onto itself: nothing changes, R and W move on
    W -> A.end
    F -> A.end                     %-- $VB
    toggle R
    copy to B.end                  %-- the 18 = of a copy loop
  { A+B^1 , B }
    F -> B^1.start                 %-- $B
    cleave
  { A , B , B^1 }
⊑
  { req: A.bind = A.start }        %-- where the binding puts the pointers on A
  { req: B.bind = B.start }        %-- where the binding puts the pointers on B
  { A , B }
    F -> A.end
    R -> F
    F -> A.end
    W -> F
    F -> A.end                     %-- $VB
    toggle R
    copy to B.end                  %-- the 18 = of a copy loop
  { A+B^1 , B }
    F -> B^1.start                 %-- $B
    cleave
  { A , B , B^1 }
⊑
  { req: B.bind = B.start }        %-- where the binding puts the pointers on B
  { A , B }
    F -> A.end
    W -> F
    toggle R
    copy to B.end                  %-- the 18 = of a copy loop
  { A+B^1 , B }
    F -> B^1.start                 %-- $B
    cleave
  { A , B , B^1 }

table decomp-self
  M ⋗ M ≜ decomp
end
```

It compiles to M = `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLGHI`, a founder like FND in ZP Step 24. M ⋗ M makes an exact copy in smol-react.

**Example 2: repl1_a, A with B.** A is `$EB^$B%>C$==?>GCQDO$RO$EB^$B%>C$==?>GCQDO` and B is `$RO`. A copies itself
onto B and cuts the copy off. The optimised stage drops four redundant searches and a `W -> F`:

```
%-- decompiled by zymedecode_zp26.py (ZP Step 26)
%-- A = $EB^$B%>C$==?>GCQDO$RO$EB^$B%>C$==?>GCQDO
%-- B = $RO
%-- A_1 = $EB + A_2 = ^$B%>C$==?>GCQDO$RO + A_3 = $EB^$B%>C + A_4 = $==?>GCQDO
decomp ≜
  { A_1+A_2+A_3+A_4 , B }
  { A_1+A_2+A_3+A_4 , B , A_1^1+A_2^1+A_3^1+A_4^1 }
⊑
  { req: A.bind = A_1.start }      %-- where the binding puts the pointers on A
  { A_1+A_2+A_3+A_4 , B }
    toggle F
    F -> B.end                     %-- $B
    W -> F
    copy to A_4.end                %-- the 41 = of a copy loop
  { A_1+A_2+A_3+A_4 , B+A_1^1+A_2^1+A_3^1+A_4^1 }
    F -> A_1^1.start               %-- $B
    cleave
  { A_1+A_2+A_3+A_4 , B , A_1^1+A_2^1+A_3^1+A_4^1 }
  { A_1+A_2+A_3+A_4 , B , A_1^1+A_2^1+A_3^1+A_4^1 }
⊑
  { req: A.bind = A_1.start }      %-- where the binding puts the pointers on A
  { A_1+A_2+A_3+A_4 , B }
    F -> A_3.start                 %-- $EB
    toggle F
    F -> B.end                     %-- $B
    W -> F
    copy to A_4.end                %-- the 41 = of a copy loop
  { A_1+A_2+A_3+A_4 , B+A_1^1+A_2^1+A_3^1+A_4^1 }
    toggle F                       %-- F changes strand
    F -> A_2.start                 %-- $RO
    F -> A_3.start                 %-- $EB
    toggle F
    F -> A_1^1.start               %-- $B
    cleave
  { A_1+A_2+A_3+A_4 , B , A_1^1+A_2^1+A_3^1+A_4^1 }
    W -> F
    toggle F                       %-- F changes strand
    F -> A_4.start                 %-- $  (F to the $ itself)
  { A_1+A_2+A_3+A_4 , B , A_1^1+A_2^1+A_3^1+A_4^1 }
```

It compiles to A = `EEFFEEFF^D$TUV>C$=?>A^D%}LMLMLMLLLMMM` and B = `RRSSRRSSLMLGHI`.

**Test 2: does decompile then compile give back the strands?** Not the original strands: 0 of 53, and it can't.

- The compiler chooses its own binding sites, tags and fillers, and its own mechanisms. It never copies a strand
  onto itself. Where an evolved trick reuses a pointer, it searches for a tag instead.
- A plan records what a reaction does to the strands, not how the code does it, so many strands share one plan.
- **The loop does reach a fixed point.** Write S₀ for the original strands, P₁ = decompile(S₀) and S₁ = compile(P₁).
  - In 27 of 53 pairs, S₂ = S₁. From the first compiled strands on, decompile then compile gives the same strands.
  - The other 26 need one more round (S₃ = S₂). P₁'s atoms carry divisions that only the original code needed (the
    place of a redundant F move, or the end of a copy onto itself), and these go once compiled.

**Test 1: does compile then decompile give back the plan?** Yes, up to names and moves. I tested the final stages of
the 11 worked examples, the 30 designs and the founder. Stages are compared by what each step does, with places
resolved to edges, so `B_1.end` and `B_2.start` are the same place. `sem:` facts are left out.

| Result | Plans |
|---|---|
| Same | 1 |
| Same up to the order of independent steps (e.g. `toggle R` before or after `F -> A.end ; W -> F`) | 6 |
| Same copies, cleaves and SStr lines, but different moves | 31 |
| Different (park and inert) | 2 |

- **Why the moves differ:** the compiler keeps only what each copy and cleave needs, and picks the cheapest way. For
  example, it uses `toggle R` with `req: B.bind = B.start` rather than the lowered `toggle F ; F -> B.start ; R -> F`.
  So decompile(compile(P)) is the compiler's normal form of P.
- **park and inert** have no copy or cleave. Their moves change nothing, so the compiled code is just `}` and the
  decompiled plan has no steps.
- **Fixed point:** after one round, all 40 are fixed. decompile(compile(P′)) = P′, and compile(decompile(S)) = S for
  every compiled S.

**So both tests hold on the compiled side of the loop.** Compiled strands and the compiler's normal-form plans map
onto each other exactly. They do not hold for the first step from an evolved molecule. The plan abstracts away the
mechanism, and the decompiler takes its atoms from the original code.

**Compiler changes** (ZP Step 26, in `zymecode_zp21.py`):

- An X ⋗ X table is now laid out like a definition, so it can have copies that stop inside a strand, and tag-stop
  loops.
- The self-complementary site's two halves may be apart: the partner binds at the E half, the executor at the R
  half, and the code follows the R half. `????????` is used for a same-index binding.
- The Python copy of smol can record what each instruction did.
- At a probabilistic test, it now takes the likelier branch. Before, it always took the failure branch, which is
  still the likelier one at a copy loop's early stop.
- Checks: the 42 ZP21 plans still behave as planned in smol-react, and the self-copy seed results are unchanged. The
  editor's compiler copy is identical, and all 64 menu definitions compile.

All 55 pairs (`data/zp26/table.md`):

| pair (x initiates with y) | original strands | plan | compiled strands (A / B) | compiled runs as planned in smol-react | rounds to a fixed point |
|---|---|---|---|---|---|
| selfrep_a: A with A | `$=?>$VB^BC$=?>$B%O` / `$=?>$VB^BC$=?>$B%O` | selfrep-a-aa: copy onto itself, lowered | `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLGHI` / `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLGHI` | yes | 1 |
| selfrep_b: A with A | `^=?==?>UTBJC^BQ$=?A>^$BB%O` / `^=?==?>UTBJC^BQ$=?A>^$BB%O` | selfrep-b-aa: copy onto itself, lowered | `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLGHI` / `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLGHI` | yes | 1 |
| selfrep_c: A with A | `=^=?>DD?M=BP^B$=?>$LU%}Y` / `=^=?>DD?M=BP^B$=?>$LU%}Y` | selfrep-c-aa: copy onto itself, lowered | `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLGHI` / `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLGHI` | yes | 1 |
| repl2_a: A with B | `$=?>$VB^BC$=?>$B%O` / `$=K>$VA^BC` | repl2-a-ab: copy onto itself, lowered | `EEFFEEFF^B$TUV>C$=?>A$TUV%}LMLGHI` / `RRSSRRSSMLM` | yes | 1 |
| repl2_a: B with A | `$=K>$VA^BC` / `$=?>$VB^BC$=?>$B%O` | no: the reaction does not end normally (ran out of steps, after 20000 steps) (ran out of steps after 20000 steps in smol-react too) | | | |
| repl2_a: B with B | `$=K>$VA^BC` / `$=K>$VA^BC` | no: the reaction does not end normally (ran out of steps, after 20000 steps) (ran out of steps after 20000 steps in smol-react too) | | | |
| repl2_b: A with B | `=^=?>DD?M=BP^B$=?>$LU%}Y` / `=^=?>DD?M=BP^B` | repl2-b-ab: copy onto itself, lowered | `EEFFEEFF^B$TUV>C$=?>A$TUV%}LMLGHI` / `RRSSRRSSMLM` | yes | 1 |
| repl2_b: B with A | `=^=?>DD?M=BP^B` / `=^=?>DD?M=BP^B$=?>$LU%}Y` | repl2-b-ba: copy onto itself, lowered | `EEFFEEFF}LML` / `RRSSRRSSMLM` | yes | 1 |
| repl2_b: B with B | `=^=?>DD?M=BP^B` / `=^=?>DD?M=BP^B` | repl2-b-bb: copy onto itself, lowered | `EEEEEERRRRRR}LML` / `EEEEEERRRRRR}LML` | yes | 1 |
| repl2_c: A with A | `$=?>$U^ANO$=?>$A^BA$=?>$$BU%O` / `$=?>$U^ANO$=?>$A^BA$=?>$$BU%O` | repl2-c-aa: copy onto itself, lowered | `EEEEEERRRRRR$TUV%}LMLGHIMLMLLLMMM` / `EEEEEERRRRRR$TUV%}LMLGHIMLMLLLMMM` | yes | 2 |
| repl2_c: A with B | `$=?>$U^ANO$=?>$A^BA$=?>$$BU%O` / `$=?>$A^BA$=?>$$BU%O` | repl2-c-ab: copy onto itself, lowered | `EEFFEEFF$TUV%}LMLGHIMLMLLLMMM` / `RRSSRRSSLML` | yes | 2 |
| repl2_c: B with A | `$=?>$A^BA$=?>$$BU%O` / `$=?>$U^ANO$=?>$A^BA$=?>$$BU%O` | repl2-c-ba: copy onto itself, lowered; partner executes | `EEFFEEFF$TUV%}LMLGHIMLMLLLMMM` / `RRSSRRSSLML` | yes | 2 |
| repl2_c: B with B | `$=?>$A^BA$=?>$$BU%O` / `$=?>$A^BA$=?>$$BU%O` | repl2-c-bb: copy onto itself, lowered | `EEEEEERRRRRR}LMLMLMLLL` / `EEEEEERRRRRR}LMLMLMLLL` | yes | 2 |
| repl1_a: A with A | `$EB^$B%>C$==?>GCQDO$RO$EB^$B%>C$==?>GCQDO` / `$EB^$B%>C$==?>GCQDO$RO$EB^$B%>C$==?>GCQDO` | repl1-a-aa: optimised; partner executes | `EEEEEELMLMLMGHIRRRRRR^D$TUV%>C$=?>A}LLLMMM` / `EEEEEELMLMLMGHIRRRRRR^D$TUV%>C$=?>A}LLLMMM` | yes | 2 |
| repl1_a: A with B | `$EB^$B%>C$==?>GCQDO$RO$EB^$B%>C$==?>GCQDO` / `$RO` | repl1-a-ab: optimised | `EEFFEEFF^D$TUV>C$=?>A^D%}LMLMLMLLLMMM` / `RRSSRRSSLMLGHI` | yes | 2 |
| repl1_a: B with A | `$RO` / `$EB^$B%>C$==?>GCQDO$RO$EB^$B%>C$==?>GCQDO` | repl1-a-ba: optimised | `EEFFEEFF}LML` / `RRSSRRSSMLM` | yes | 1 |
| repl1_a: B with B | `$RO` / `$RO` | repl1-a-bb: optimised | `EEEEEERRRRRR}LML` / `EEEEEERRRRRR}LML` | yes | 1 |
| repl1_b: A with A | `HHHR?UYFWJJJRJUUVDGHLSWXRE$BLUBO^B>C$^=?>$DBLUO%}OY$OYHU` / `HHHR?UYFWJJJRJUUVDGHLSWXRE$BLUBO^B>C$^=?>$DBLUO%}OY$OYHU` | repl1-b-aa: optimised; partner executes | `EEEEEELMLMLMRRRRRR^B$TUV>C=========^B^D$TUV>C$=?>A^D%}LLLGHIMMM` / `EEEEEELMLMLMRRRRRR^B$TUV>C=========^B^D$TUV>C$=?>A^D%}LLLGHIMMM` | yes | 1 |
| repl1_b: A with B | `HHHR?UYFWJJJRJUUVDGHLSWXRE$BLUBO^B>C$^=?>$DBLUO%}OY$OYHU` / `UUVDGHLSWXRE$BLUBO^B>C$^=?>$DBLUO%}OY$OYH` | repl1-b-ab: optimised | `EEFFEEFF^B$TUV>C===========^B^D$TUW>C$=?>A^D%}LMLGHIMLM` / `RRSSRRSSLLLMMMGHJ` | yes | 1 |
| repl1_b: B with A | `UUVDGHLSWXRE$BLUBO^B>C$^=?>$DBLUO%}OY$OYH` / `HHHR?UYFWJJJRJUUVDGHLSWXRE$BLUBO^B>C$^=?>$DBLUO%}OY$OYHU` | repl1-b-ba: optimised; partner executes | `EEFFEEFF}LMLMLM` / `RRSSRRSSLLL` | yes | 2 |
| repl1_b: B with B | `UUVDGHLSWXRE$BLUBO^B>C$^=?>$DBLUO%}OY$OYH` / `UUVDGHLSWXRE$BLUBO^B>C$^=?>$DBLUO%}OY$OYH` | repl1-b-bb: optimised; partner executes | `EEEEEERRRRRR}LMLMLM` / `EEEEEERRRRRR}LMLMLM` | yes | 2 |
| repl1_c: A with A | `U?IRVOHJVO^$B%>C$=?Q>` / `U?IRVOHJVO^$B%>C$=?Q>` | repl1-c-aa: as traced; partner executes | `EEEEEELMLGHIRRRRRR^D$TUV%>C$=?>A}MLM` / `EEEEEELMLGHIRRRRRR^D$TUV%>C$=?>A}MLM` | yes | 1 |
| repl1_c: A with B | `U?IRVOHJVO^$B%>C$=?Q>` / `HJVOU?IRVOHJVO^$B%>C$=?Q>` | repl1-c-ab: as traced | `EEFFEEFF^D$TUV%>C$=?>A}LML` / `RRSSRRSSMLMGHILLL` | yes | 1 |
| repl1_c: B with A | `HJVOU?IRVOHJVO^$B%>C$=?Q>` / `U?IRVOHJVO^$B%>C$=?Q>` | repl1-c-ba: as traced; partner executes | `LMLEEFFEEFF^D$TUV%>C$=?>A}MLM` / `RRSSRRSSLLLGHIMMM` | yes | 1 |
| repl1_c: B with B | `HJVOU?IRVOHJVO^$B%>C$=?Q>` / `HJVOU?IRVOHJVO^$B%>C$=?Q>` | repl1-c-bb: as traced | `EEEEEELMLGHIRRRRRR^D$TUV%>C$=?>A}MLM` / `EEEEEELMLGHIRRRRRR^D$TUV%>C$=?>A}MLM` | yes | 1 |
| jumper1_a: A with A | `$=?DDBB%O` / `$=?DDBB%O` | jumper1-a-aa: copy onto itself, lowered | `EEEEEERRRRRR$L%}LMLMLM` / `EEEEEERRRRRR$L%}LMLMLM` | yes | 2 |
| jumper1_b: A with A | `%$=?>$U^^ZBC>B^C$=?>D$LUOI%OY` / `%$=?>$U^^ZBC>B^C$=?>D$LUOI%OY` | jumper1-b-aa: as traced | `????????%}LML` / `????????%}LML` | yes | 1 |
| jumper1_b: A with B | `%$=?>$U^^ZBC>B^C$=?>D$LUOI%OY` / `%$=?>$U^^ZCC>B^C$=?>D$LUOI%OY` | jumper1-b-ab: as traced | `EEFFEEFF%}LML` / `RRSSRRSSMLM` | yes | 1 |
| jumper1_b: B with A | `%$=?>$U^^ZCC>B^C$=?>D$LUOI%OY` / `%$=?>$U^^ZBC>B^C$=?>D$LUOI%OY` | jumper1-b-ba: as traced | `EEFFEEFF%}LML` / `RRSSRRSSMLM` | yes | 1 |
| jumper1_b: B with B | `%$=?>$U^^ZCC>B^C$=?>D$LUOI%OY` / `%$=?>$U^^ZCC>B^C$=?>D$LUOI%OY` | jumper1-b-bb: as traced | `????????%}LML` / `????????%}LML` | yes | 1 |
| jumper2_a: A with A | `>$$$LMVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y>` / `>$$$LMVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y>` | jumper2-a-aa: optimised | `????????^B$TUW>C$=?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A===^B^D$TUW>C$=?>A^D%}LMLGHIMLMLLLGHJMMM` / `????????^B$TUW>C$=?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A===^B^D$TUW>C$=?>A^D%}LMLGHIMLMLLLGHJMMM` | yes | 2 |
| jumper2_a: A with B | `>$$$LMVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y>` / `>$$$LMVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y` | jumper2-a-ab: optimised | `EEFFEEFF^B$TUV>C===========^B^D$TUW>C$=?>A^D%}LMLMLMLLLGHIMMM` / `RRSSRRSSLMLMLMLLLGHJ` | yes | 2 |
| jumper2_a: B with A | `>$$$LMVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y` / `>$$$LMVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y>` | jumper2-a-ba: optimised | `EEFFEEFF^B$TUV>C===========^B^D$TUW>C$=?>A^D%}LMLMLMLLLGHI` / `RRSSRRSSMMMLMLMLMGHJLLL` | yes | 2 |
| jumper2_a: B with B | `>$$$LMVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y` / `>$$$LMVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y` | jumper2-a-bb: optimised | `????????^B$TUW>C$=?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A===^B^D$TUW>C$=?>A^D%}LMLGHIMLMLLLGHJ` / `????????^B$TUW>C$=?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A===^B^D$TUW>C$=?>A^D%}LMLGHIMLMLLLGHJ` | yes | 2 |
| mutual_a: A with B | `$=?>$VB^BC$=?>$B%O` / `$=?>D^ZC$=?R$VA^BC$=?F>$B%O` | mutual-a-ab: copy onto itself, lowered | `EEFFEEFF^B$TUV>C$=?>A$TUV%}LMLGHI` / `RRSSRRSSMLM` | yes | 1 |
| mutual_a: B with A | `$=?>D^ZC$=?R$VA^BC$=?F>$B%O` / `$=?>$VB^BC$=?>$B%O` | mutual-a-ba: copy onto itself, lowered | `EEFFEEFF^B$TUV>C$=?>A$TUV%}LMLMLMGHI` / `RRSSRRSSLLL` | yes | 2 |
| mutual_a: B with B | `$=?>D^ZC$=?R$VA^BC$=?F>$B%O` / `$=?>D^ZC$=?R$VA^BC$=?F>$B%O` | mutual-a-bb: copy onto itself, lowered | `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLMLMGHI` / `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLMLMGHI` | yes | 2 |
| mutual_b: A with A | `^=?>UDN=?>UNTBBJ^B$=?L>^$B%TBG%O` / `^=?>UDN=?>UNTBBJ^B$=?L>^$B%TBG%O` | mutual-b-aa: copy onto itself, lowered | `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLGHI` / `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLGHI` | yes | 1 |
| mutual_b: A with B | `^=?>UDN=?>UNTBBJ^B$=?L>^$B%TBG%O` / `^=?==?>VM$B^B$=?K>^$BTB%O` | mutual-b-ab: copy onto itself, lowered | `EEFFEEFF^B$TUV>C$=?>A$TUV%}LMLGHI` / `RRSSRRSSMLM` | yes | 1 |
| mutual_b: B with A | `^=?==?>VM$B^B$=?K>^$BTB%O` / `^=?>UDN=?>UNTBBJ^B$=?L>^$B%TBG%O` | mutual-b-ba: copy onto itself, lowered | `EEFFEEFF^B$TUV>C$=?>A$TUV%}LMLGHI` / `RRSSRRSSMLM` | yes | 1 |
| mutual_b: B with B | `^=?==?>VM$B^B$=?K>^$BTB%O` / `^=?==?>VM$B^B$=?K>^$BTB%O` | mutual-b-bb: copy onto itself, lowered | `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLGHI` / `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLGHI` | yes | 1 |
| hyper_a: A with A | `$RO$EB^$B%>C$==?>GCQDO` / `$RO$EB^$B%>C$==?>GCQDO` | hyper-a-aa: optimised; partner executes | `EEEEEELMLGHIRRRRRR^D$TUV%>C$=?>A}MLM` / `EEEEEELMLGHIRRRRRR^D$TUV%>C$=?>A}MLM` | yes | 1 |
| hyper_a: A with B | `$RO$EB^$B%>C$==?>GCQDO` / `$EB^$B%>C$==?>GCQDO$RO$EB^$B%>C$==?>GCQDO` | hyper-a-ab: optimised | `EEFFEEFF^D$TUV%>C$=?>A}LMLMLMLLL` / `RRSSRRSSMMMGHILML` | yes | 2 |
| hyper_a: B with A | `$EB^$B%>C$==?>GCQDO$RO$EB^$B%>C$==?>GCQDO` / `$RO$EB^$B%>C$==?>GCQDO` | hyper-a-ba: optimised | `EEFFEEFF^D$TUV%>C$=?>A^D%}LMLMLMLLLMMM` / `RRSSRRSSLMLGHIMLM` | yes | 2 |
| para2_b: R with R | `$=?>=$OBO^B$=?>$BLU%}GYH` / `$=?>=$OBO^B$=?>$BLU%}GYH` | para2-b-rr: copy onto itself, lowered | `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLMLMGHI` / `EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLMLMGHI` | yes | 2 |
| para2_b: R with P | `$=?>=$OBO^B$=?>$BLU%}GYH` / `$=?>=$O` | para2-b-rp: copy onto itself, lowered | `EEFFEEFF^B$TUV>C$=?>A$TUV%}LMLMLMGHI` / `RRSSRRSSLLL` | yes | 2 |
| para2_b: P with R | `$=?>=$O` / `$=?>=$OBO^B$=?>$BLU%}GYH` | para2-b-pr: copy onto itself, lowered | `EEFFEEFF}LML` / `RRSSRRSSMLM` | yes | 1 |
| para2_b: P with P | `$=?>=$O` / `$=?>=$O` | para2-b-pp: copy onto itself, lowered | `EEEEEERRRRRR}LML` / `EEEEEERRRRRR}LML` | yes | 1 |
| para2_c: R with P | `$=?>$A^BA$=?>$$BU%O` / `$=?$U^^AO` | para2-c-rp: copy onto itself, lowered | `EEFFEEFF^B$TUV>C$=?>A$TUV%}LMLMLMGHI` / `RRSSRRSSLLL` | yes | 2 |
| para2_c: P with R | `$=?$U^^AO` / `$=?>$A^BA$=?>$$BU%O` | para2-c-pr: copy onto itself, lowered | `EEFFEEFF^B$TUV>C$=?>A}LMLGHI` / `RRSSRRSSMLMLLL` | yes | 2 |
| para2_c: P with P | `$=?$U^^AO` / `$=?$U^^AO` | para2-c-pp: copy onto itself, lowered | `EEEEEERRRRRR}LMLMLM` / `EEEEEERRRRRR}LMLMLM` | yes | 2 |
| para12_a: R with R | `>$$$LDVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y` / `>$$$LDVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y` | para12-a-rr: optimised | `????????^B$TUW>C$=?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A===^B^D$TUW>C$=?>A^D%}LMLGHIMLMLLLGHJ` / `????????^B$TUW>C$=?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A===^B^D$TUW>C$=?>A^D%}LMLGHIMLMLLLGHJ` | yes | 2 |
| para12_a: R with P | `>$$$LDVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y` / `>$$$LDVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y>` | para12-a-rp: optimised | `EEFFEEFF^B$TUV>C===========^B^D$TUW>C$=?>A^D%}LMLMLMLLLGHI` / `RRSSRRSSMMMLMLMLMGHJLLL` | yes | 2 |
| para12_a: P with R | `>$$$LDVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y>` / `>$$$LDVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y` | para12-a-pr: optimised | `EEFFEEFF^B$TUV>C===========^B^D$TUW>C$=?>A^D%}LMLMLMLLLGHIMMM` / `RRSSRRSSLMLMLMLLLGHJ` | yes | 2 |
| para12_a: P with P | `>$$$LDVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y>` / `>$$$LDVCA^B>C$^=?D>VD$ALUAO%}QXHQ$Y>` | para12-a-pp: optimised | `????????^B$TUW>C$=?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A===^B^D$TUW>C$=?>A^D%}LMLGHIMLMLLLGHJMMM` / `????????^B$TUW>C$=?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A?TUV>A===^B^D$TUW>C$=?>A^D%}LMLGHIMLMLLLGHJMMM` | yes | 2 |

