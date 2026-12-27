# ZymePlan: language definition (frozen)

Frozen by Susan Stepney, 27 Dec 2026, at ZP Step 10 (ZP Step 9 with `<plans>` renamed `<plan>` and `<plan>`
renamed `<stage>`). "ZymePlan" is a provisional name. Everything here is exploratory design work, not a
confirmatory result. History: `zymeplan_steps.md`, ZP Steps 1–9. Interpreter and static check: `zymeplan_zp10.py`
(the same as `zymeplan.py` at the freeze). Examples: `zymeplan_example_zp10.txt` (the parasite pair, checked
against smol by `zp10_example.py`) and `zymeplan_constructs_zp10.txt` (the other constructs, run by
`zp10_constructs.py`).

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
<name>        := upper { upper | digit }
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

**Where only a strand will do.** `X on S` and `S.bind` need S to be a strand.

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

`zp10_example.py` checks this example against smol. The implementation's choices are:
- replicase: T = `OYHOB`
- virulent: K = P16's head up to `WWRE`, then T = `WWRE`

Results:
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
