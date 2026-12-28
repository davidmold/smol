# ZymePlan: language definition (frozen, ZP Step 11)

Frozen by Susan Stepney, 28 Dec 2026, at ZP Step 11: ZP Step 10 (frozen 27 Dec, `zymeplan_definition.md`) with
names that may carry a substring subscript and a copy superscript, so that ZymePlan and the SStr textual form use
the same names. "ZymePlan" is a provisional name. Everything here is exploratory design work, not a confirmatory
result. History: `zymeplan_steps.md`, ZP Steps 1–11. Interpreter and static check: `zymeplan_zp11.py`. Examples:
`zymeplan_example_zp11.txt` (the parasite pair, checked against smol by `zp11_example.py`),
`zymeplan_constructs_zp11.txt` (the other constructs, run by `zp11_constructs.py`) and `zp11_designs.txt` (all the
ZPA designs in the new names, checked by `zp11_translate.py`). ZP Step 10 text still parses and runs unchanged.

## What a plan is

A **plan** is the single overall plan for implementing the reaction network in its table. It is a set of
definitions: named refinement chains, and the reaction table. A **chain** runs from specification to code, and
each **stage** of a chain refines the stage before it (`⊑`). A stage is a sequence of steps for one reaction A ⋗ B.
In it, A is the strand of the molecule that binds first and executes, and B is its partner's strand.

## Grammar

```
<plan>        := { <definition> }
<definition>  := <def_name> [ "(" <names> ")" ] "≜" <chain>         % the names are strand parameters
               | "table" <def_name> <entry> { <entry> } "end"      % the reaction table
<entry>       := <name> "⋗" <name> "≜" <chain>                     % molecule names; one entry per line
               | <name> "▶" <name>
<chain>       := <stage> { "⊑" <stage> }
<stage>       := <step> { ";" <step> }
<step>        := <assertion> | <action> | <use>
<use>         := <def_name> [ "(" <names> ")" ]
<names>       := <name> { "," <name> }

% ---- declarative
<assertion>   := "{" <fact> { "," <fact> } "}"
<fact>        := <ptr> "@" <place>
               | <ptr> "on" <name>
               | <place> "=" <place>
               | <name> "=" <name> { "+" <name> }                  % split
<place>       := <name> "." ( "start" | "end" | "bind" )

% ---- procedural
<action>      := <ptr> "->" ( <ptr> | <place> )
               | "toggle" <ptr>
               | "copy" [ "to" <place> ]
               | "cleave"
               | "skip"

<ptr>         := "R" | "W" | "F"
<name>        := <base> [ "_" <nat> ] [ "^" "c" <nat> ]           % ZP11: S_i a substring, N^{ck} a copy
<base>        := upper { upper | digit }
<nat>         := digit { digit }                                  % from 1
<def_name>    := lower { lower | digit | "-" }
```

**Layout.**
- A definition may run over several lines. A line continues the one before if that line ends in `;`, `,` or `≜`,
  or if the new line starts with `⊑`.
- Table entries go one per line.
- `--` starts a comment.

**Typesetting** (Susan's convention):
- pointers in courier with a wide hat: R̂, Ŵ, F̂
- every `<name>` in math italic
- ZP11: `S_i` typeset with a subscript, S<sub>i</sub>; `N^{ck}` with a superscript, N<sup>ck</sup>; so `B_1^{c1}`
  is B<sub>1</sub><sup>c1</sup>. In source either `B_1^c1` or `B_1^{c1}` may be written (TeX braces optional).

## Names (static rules, checked)

**Reserved names**
- R, W and F are the pointers: read, write and flow.
- A and B are the two strands.

**What a `<name>` can be.** A name's role comes from where it is introduced:
- A or B: one of the two strands.
- A definition's parameter: a strand inside that definition.
  - Parameters must be distinct and must not be reserved names.
  - The arguments of a use must be A, B, or parameters of the enclosing definition. An argument is always a whole
    strand, so it is always a single name.
- A name on the right of a split: a part.
  - A part may not be a reserved name, a strand parameter, or a molecule name.
  - A part named again means the same part, so a later split must agree with it.
  - A definition's parts are local to it: each use renames them, so they cannot capture the caller's names.
- A name in a table entry: a molecule.

**Subscripts and copies (ZP11).** These follow the SStr textual form (ZPA Step 7):
- `S_i`, where S is a strand (A, B or a strand parameter), is the i-th substring of S's *starting* contents. It must
  first be named in a split of S made while S is still as it started, e.g. `{B = B_1 + B_2}`. A subscript on
  anything other than a strand is an error. Indices count from 1, left to right.
- A strand that is not divided is written without an index (`B`, not `B_1`).
- `N^{ck}` is the k-th copy of N: `N^{c1}` a copy of N, `N^{c2}` a copy of `N^{c1}`. N may be a strand (meaning its
  starting contents) or a substring. A copy must equal what it is a copy of; the run checks this.
- On the right of a split a plain strand name stands for that strand's starting contents, so after a copy
  `{A = A + B^{c1}}` says A is now its starting contents followed by a copy of B. On the left it is the strand as
  it is now.
- A name that appears twice on the right of one split has no single place there, so its places cannot be used.
- Other part names (ZP10 style, such as `P` or `C`) are still allowed, with the ZP10 rules; the ZP11 names are the
  preferred form from now on.

**Where only a strand will do.** `X on S`, `S.bind` and `S_i` need S to be a strand.

**Definition names**
- A `<def_name>` is defined once, as either a chain or a table.
- A use must name a chain definition, not a table.

## Meaning

**Pointers**
- R reads, W writes, and F is where cuts and moves are aimed.
- Each pointer is on one strand at a time, and it remembers a position on each strand.
- At the start of a reaction every pointer is on A at `A.bind`, and its remembered position on B is `B.bind`.

**Places**
- `S.start` and `S.end` are the ends of strand S, or of part S where it lies on its strand.
- `S.bind` is the binding site on strand S.
- A part's place can be used only while the part is still where its split found it.

**Facts.** Facts are pure predicates: they change nothing, and a false fact means the stage is wrong.
- `X @ p`: pointer X is at place p, on p's strand.
- `X on S`: X is on strand S.
- `p = q`: the two places are the same.
- `S = N1 + … + Nk`: S's contents now are the concatenation of the parts N1 … Nk.
  - The split names the parts for *some* way of splitting S. Which way, and so the actual strings, is the
    implementation's choice.
  - Parts of a strand get places.

**Actions**
- `X -> p`: X moves to place p, changing strand if p is on the other one.
- `X -> Y`: X moves to Y's place.
- `toggle X`: X moves to the other strand, back to where it last was there (at first, that strand's bind).
- `copy to p`: R reads and W writes, one symbol at a time, until R reaches p. p must be on R's strand and not
  behind R. A bare `copy` copies to the end of R's strand.
  - The stop place p is fixed when the copy starts (ZP11 clarification). So `copy to Y.end` with R and W both on Y
    copies Y as it was, and stops; the growing copy does not move the stop.
  - After any copy, F's position is unknown on both strands, because in Stringmol the copy loop jumps back through
    F. F must be placed again before it is used.
- `cleave`: F's strand is cut at F, and the part after F is released as a new molecule.
- `skip`: nothing happens.

**Uses.** A use stands for the first (most abstract) stage of the named chain, with each parameter replaced by its
argument.

**Refinement.** In a chain `S1 ⊑ S2 ⊑ …`, each stage must have the same outcome as the one before it, with more
detail of how. The last stage is where ZymePlan hands over to ZymeCode, the actual strings and opcodes.

**The table**
- `X ⋗ Y ≜ chain` gives the reaction when molecule X binds Y and executes. Within the chain, A is X's strand and B
  is Y's.
- `X ▶ Y` means X does not bind Y as the first molecule.
- Each ordered pair may appear at most once.
- A pair that is not listed is unspecified: the reaction may do anything.
- So ZymeSpec properties evaluated on a table are three-valued: true, false, or undetermined.

## Example (the parasite pair)

```
copyoff(Y, X) ≜ W -> Y.end ; R -> X.start ; copy to X.end ; {Y = Y + X^{c1}} ; F -> X^{c1}.start ; cleave

replicase ≜ copyoff(A, B)
  ⊑ {B = B_1 + B_2} ; W -> A.end ; R -> B.start ; copy to B_2.end ; {A = A + B_1^{c1} + B_2^{c1}} ;
    F -> B_1^{c1}.start ; cleave
  ⊑ {B = B_1 + B_2, B.bind = B.start} ; F -> A.end ; W -> F ; toggle R ; {R @ B.start} ;
    copy to B_2.end ; {A = A + B_1^{c1} + B_2^{c1}} ; F -> B_1^{c1}.start ; cleave

virulent ≜ {B = B_1 + B_2} ; F -> B_1.end ; cleave
  ⊑ {B = B_1 + B_2 + B_3} ; F -> B_2.end ; cleave

table parasite
  P16 ⋗ PAR ≜ replicase
  PAR ⋗ P16 ≜ virulent
end
```

Against ZP10: `{Y = P}` before the copy is no longer needed (Y on the right means Y as it started), the copy is
`X^{c1}` rather than a new part C, and the parts of B are B<sub>1</sub>, B<sub>2</sub>, B<sub>3</sub> rather than
V, T, K, H, U. Each stage splits its strand afresh, so B<sub>1</sub> in virulent's first stage (P16's head up to
`WWRE`) is B<sub>1</sub> + B<sub>2</sub> of its second.

`zp11_example.py` checks this example against smol. The implementation's choices are:
- replicase: B<sub>2</sub> = `OYHOB`
- virulent: B<sub>1</sub> = P16's head up to `WWRE`, then B<sub>2</sub> = `WWRE`

Results (unchanged from ZP10):
- Every stage gives smol's most common outcome: P16 ⋗ PAR in 94/100 seeds, PAR ⋗ P16 in 100/100.
- On the table: parasitic(PAR, P16) and virulent(PAR, P16) are true, self-replication is undetermined, and
  hypercycle is false.

## Parked (not in the frozen language)

- part parameters
- a "first occurrence" fact, such as "H contains no T"
- `.init`
- a region-copy shorthand
- a header or pragma for variants such as POINTERS
- A ZymeCode grammar, and a translation between ZymeCode and ZymePlan. Until one exists, the older checks against
  smol (C2–C5) use the ZP Step 5 form (`zymeplan_zp5.py`).
