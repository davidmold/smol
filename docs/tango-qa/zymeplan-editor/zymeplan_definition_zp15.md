# ZymePlan: language definition (frozen, ZP Step 15)

Frozen by Susan Stepney, 28 Dec 2026, at ZP Step 15. "ZymePlan" is a provisional name, and all of this is
exploratory design work, not a confirmatory result.

This version replaces ZP11's splits and free part names with schemas (ZP Steps 12–15). The earlier
frozen versions are kept unchanged: `zymeplan_definition_zp11.md` (ZP11) and `zymeplan_definition.md` (ZP10).
History: `zymeplan_steps.md`.

**Amended at IDE Step 6** (Susan Stepney, 30 Dec 2026): a definition's head may be written `name(X ⋗ Y)`, and a
table entry's use may name the entry's own strands. Plans written before still mean the same. See
[Amendments](#amendments-ide-step-6).

Files:
- Interpreter and checker: `zymeplan_zp15.py`.
- Examples: `zymeplan_examples_zp15.txt` (copyoff in four stages, the parasite pair and its table, the other
  constructs) and `zp15_designs.txt` (the 30 ZPA designs). Both are written by `zp15_make.py`.
- Error examples: `zp15_errors.py`.

## What a plan is

A **plan** is a set of definitions: named refinement chains and reaction tables.
- A **chain** runs from a specification to code. Each **stage** refines the stage before it (`⊑`).
- A stage is a sequence of assertions and actions for one reaction.
  - Its first schema is the initial state.
  - Its last step is a schema: the result.
- The first stage is normally the **specification**: just the initial and final lines.
- A **design** stage adds intermediate lines.
- **Action** stages add the actions that establish the lines.
- The **final** stage is the one handed to ZymeCode, so it must be implementable.

## Grammar

```
<plan>        := { <definition> }
<definition>  := <def_name> [ "(" <name> ( "⋗" | "," ) <name> ")" ] "≜" <chain>   % two strand parameters, or none (A, B)
               | "table" <def_name> <entry> { <entry> } "end"
<entry>       := <mol> "⋗" <mol> "≜" <chain>                            % one entry per line
               | <mol> "▶" <mol>
<chain>       := <stage> { "⊑" <stage> }
<stage>       := <use> | <step> { <sep> <step> }                         % <sep> is ";" or a new line
<use>         := <def_name> [ "(" <name> "," <name> ")" ]
<step>        := <assertion> | <action>

% ---- declarative
<assertion>   := "{" <sstr> "}"                                          % (a) to be established by the actions
               | "{" "sem:" <fact> "}"                                   % (b) follows from the semantics: a check
               | "{" "req:" <fact> "}"                                   % (c) ZymeCode must establish it
<sstr>        := <strand> "," <strand> { "," <strand> }                  % the two strands, then the products
<strand>      := "⊥" | <subunit> { "+" <subunit> }
<subunit>        := <name> [ "_" <nat> ] [ "^" <path> ]
<path>        := <nat> | "{" <nat> { "," <nat> } "}"                     % the path down the copy tree
<fact>        := <ptr> "@" <place> | <ptr> "on" <name> | <place> "=" <place>
<place>       := <subunit> "." ( "start" | "end" ) | <name> ".bind"

% ---- procedural
<action>      := <ptr> "->" ( <ptr> | <place> )
               | "toggle" <ptr>
               | "copy" [ "to" <place> ]
               | "cleave"
               | "skip"

<ptr>         := "R" | "W" | "F"
<name>        := upper { upper | digit }         % a strand: A, B, or a parameter
<mol>         := upper { upper | digit }         % a molecule, in a table
<def_name>    := lower { lower | digit } { "-" ( lower | digit ) { lower | digit } }
<nat>         := digit { digit }                 % from 1
```

**Layout**
- Steps are separated by `;` or by a new line.
- A new definition starts on a line containing `≜`, or with `table`.
- `⊑` starts a new stage.
- Table entries go one per line.
- `%--` (or `--`) starts a comment.

**Typesetting**
- Pointers are written in courier with a wide hat: R̂, Ŵ, F̂.
- Names are written in math italic.
- `S_i` is set as S<sub>i</sub>, and `S^{p,q}` as S<sup>p,q</sup>. So `B_1^{1,1}` is B<sub>1</sub><sup>1,1</sup>.

## Names

- **Strands.**
  - A and B are the strands of the molecule that binds first and executes, and of its partner.
  - In a definition with parameters, the two parameters are its strands.
  - R, W and F are the pointers.
  - R, W and F are reserved (IDE Step 7: A and B are ordinary names, the default parameters).
- **Subunits.** Every string name refers to the original state.
  - The initial schema divides each strand into its subunits: `S` if it is not divided, otherwise `S_1 + … + S_n`.
  - A subunit is `S` or `S_i`, followed by an optional copy path.
- **Copies.** A copy path follows the copy tree:
  - `S^1` is the first copy of S, `S^2` the second, and `S^{1,1}` the first copy of `S^1`.
  - The generation (how much in vivo mutation to expect) is the length of the path, and the parent is the path
    without its last number.
  - A node's children are numbered in the order they are made, over the whole reaction, products included, so
    every name is unique.
  - Numbering is per subunit, so one copy can give mixed numbers, such as `B_1^1 + B_2^2`. The schemas show what
    was copied where.
- **Order in a schema.** A schema lists the strands in parameter order (A, B if there are none), then the products
  in the order they were released.

## Static semantics (checked)

- Definition names are unique. Parameters are distinct and are not pointer names.
- A use names a chain definition (not a table), with two arguments that are different strands of the caller. A use
  is a whole stage, and stands for the used definition's specification with the arguments substituted.
- A table lists each ordered pair at most once, and its strand names are not pointer names. (IDE Step 7: in an entry, a use names the entry's own strands.)
- The initial line has exactly the two strands, with no copies (no superscripts), no products and no ⊥. Only `req:`
  facts may come before it.
- Every stage of a chain has the same initial line.
- An index is used only on a divided strand, and only up to its number of subunits. A divided strand is always named by
  its subunits. `.bind` is only on a whole strand.
- Every copy and cleave is followed at once by a schema that says what it achieves.
- A stage ends with a schema.

## Meaning (dynamic semantics: symbolic execution)

**The state.** The state is symbolic: each strand is a list of subunits, and no strings are needed.
- Pointer positions are subunit edges.
- At the start, every pointer is on A at `A.bind`, and its remembered position on B is `B.bind` (as smol's
  `Pointers::at_bind`).
- A binding site is not known to be a subunit edge until a `req:` fact ties it to one.

**Places.**
- `X.start` and `X.end` are the edges of subunit X, which must be in the two strands exactly once at that point.
- `S.bind` is S's binding site.

**Assertions.**
- A schema must be the current state.
- A `sem:` fact must hold.
- A `req:` fact with a binding site ties the site to a subunit edge. ZymeCode's binding must then make it true.
  Any other `req:` fact must hold.

**Actions.**
- `X -> p`: X moves to p, on p's strand.
- `X -> Y`: X moves to where Y is.
- `toggle X`: X moves to the other strand, back to where it last was there.
- `copy to p`: R reads and W writes, one symbol at a time, overwriting, until R reaches p.
  - p must be on R's strand and not behind R. It is fixed when the copy starts.
  - A bare `copy` copies to the end of R's strand.
  - An in-place copy (W exactly at R, on R's strand) writes each subunit over itself: S becomes S^1 where it stands
    (the self-scan). Otherwise the copy may not read where it is writing (W inside the part being copied, after R),
    because symbolic execution cannot follow that without subunit lengths. (ZPA Step 9 amendment.)
  - How much the copy wrote over is read from the schema after it. The length condition this needs is reported,
    for example shedover needs |X| = |Y<sub>2</sub>|.
  - After a copy, F's position is unknown on both strands: the copy loop uses F.
- `cleave`: F's strand is cut at F, and the part after F is released.
  - A cleave at the end of a strand releases nothing, which is an error.
  - A cleave that empties a strand ends the reaction (smol: ActiveDestroyed / PassiveDestroyed), so no action may
    follow it.
- `skip`: nothing happens.

**Refinement.**
- Every stage goes from the specification's initial line to its final line.
- Every stage keeps the schemas of the stage before it, in order.
- So the final stage establishes the reaction the specification asks for.

**Implementable (the final stage).** Only what Stringmol's opcodes can do is allowed (smol `src/reaction.rs`):
- F is moved by a search (`$`), which looks only on F's own strand.
- R and W move only to F (`>`).
- Any pointer can toggle (`^`).
- Copy is a `=` loop, and cleave is `%`.
- So in a final stage, these are **magic** and are reported:
  - a direct move of R or W to a place;
  - a move of F to a place on the other strand;
  - a move of one pointer to another other than R or W to F.
- The checker suggests a lowering for the first two (`toggle F ; F -> p ; R -> F`, or `toggle F ; F -> p`). It
  applies them one at a time, because each changes where F is.

**The table.**
- `X ⋗ Y ≜ chain` gives the reaction when molecule X binds Y and executes. In the chain, A is X's strand and B is
  Y's. A use in the entry may name them X and Y (IDE Step 6), or A and B.
- `X ▶ Y` means X does not bind Y as the first molecule.
- An unlisted pair is unspecified, so ZymeSpec properties on a table are three-valued.

## Example

In the IDE Step 6 form (`zymeplan_examples_zp15.txt`):

```
copyoff(X ⋗ Y) ≜
  { X , Y }
  { X , Y , Y^1 }
⊑ { X , Y }
  { X+Y^1 , Y }
  { X , Y , Y^1 }
⊑ { X , Y }
  W -> X.end ; R -> Y.start ; copy to Y.end
  { X+Y^1 , Y }
  F -> Y^1.start ; cleave
  { X , Y , Y^1 }
⊑ { req: Y.bind = Y.start }
  { X , Y }
  F -> X.end ; W -> F ; toggle R
  { sem: R @ Y.bind }
  copy to Y.end
  { X+Y^1 , Y }
  F -> Y^1.start ; cleave
  { X , Y , Y^1 }

virulent(X ⋗ Y) ≜
  { X , Y_1+Y_2 }
  { X , Y_1 , Y_2 }
⊑ { X , Y_1+Y_2 }
  F -> Y_1.end ; cleave
  { X , Y_1 , Y_2 }
⊑ { X , Y_1+Y_2 }
  toggle F ; F -> Y_1.end ; cleave
  { X , Y_1 , Y_2 }

table parasite
  X ⋗ Y ≜ copyoff(X, Y)
  Y ⋗ X ≜ virulent(Y, X)
end
```

The search tags (OYHOB, WWRE) are ZymeCode detail (ZP Step 13), so they are not subunits.

## Amendments (IDE Step 6)

Asked for by Susan Stepney, 30 Dec 2026. The checker is still `zymeplan_zp15.py`; old plans mean the same.

1. **Parameters.** Name a definition's strand parameters X and Y, in alphabetical order, and write the head
   `name(X ⋗ Y)` when the order matters: X binds Y and executes, so X is strand A and Y is strand B. In ZymePlan a
   definition is always one reaction, so the order always matters. The older head `name(X, Y)` is still read, with
   the same meaning (the first parameter is strand A).
2. **Table entries name their own strands.** In an entry `X ⋗ Y ≜ chain`, a use may name the strands X and Y:
   `Y ⋗ X ≜ virulent(Y, X)` is the use `virulent(A, B)` with A the strand of Y. A and B still work. (In an entry
   `X ⋗ X`, the two strands have the same name, so the use must say A and B.)
3. **Generic table strands.** The parasite table names its strands X and Y, not P16 and PAR: the reactions are
   generic and can have different implementations. Rule T3 (A and B are not table names) is unchanged.

The worked examples and the 30 ZPA designs (`zp15_make.py`) are rewritten in this form; the compiled strands are
unchanged (`zp21_test.py`: 41/41 compiled plans behave in smol-react as their final line says).

## Terminology (Admin Steps 5–6)

The terms follow the Zyme book (zyme.tex): a molecule is a *strand*; a named part of a strand is a *subunit*
(was "atom"); a *schema* (was "SStr line") is a single line, the schema for one state of the reaction. The checker's
messages use these terms. In ZymeCode, a *template* is a non-empty sequence of letters, the thing a search or test
looks for (was "label").

## Amendments (IDE Step 7)

Asked for by Susan Stepney, 31 Dec 2026 ("parameters, not reserved names"). These amend items 1 to 3 above.

1. **Strand 1 and strand 2.** The strand that executes first (the initiator) is *strand 1*, and its partner is
   *strand 2*. These are descriptive names for roles, not part of the language. In a head `name(X ⋗ Y)`, X is
   strand 1 and Y is strand 2.
2. **A and B are ordinary names.** They are formal parameter names like X and Y, and may name a table's strands.
   A definition without parameters has the default parameters A ⋗ B. Only the pointer names R, W and F are
   reserved, and only in the text form: in the typeset form a pointer is its own category, set in typewriter
   with a hat (R̂, Ŵ, F̂).
3. **A table entry names its own strands.** In `X ⋗ Y ≜ d(…)` the use's arguments are X and Y (in either order).
   A and B no longer mean the entry's strands, so `X ⋗ Y ≜ copyoff(A, B)` is now a static error ("argument A is
   not a strand here (X, Y)"). In an entry `X ⋗ X` the use is `d(X, X)` or `d`, in the entry's order, and the
   chain must be a use. An entry whose chain is written out in full names its strands X and Y as well.
4. **Sides.** "Side 1" and "side 0" are used only in the language definitions (ZymeCode and the symbolic state),
   where a toggle is side := 1 − side. Strand 1 is side 1, and strand 2 is side 0.

None of the worked examples or designs used A or B in a table entry, so they are unchanged.

## Parked

- A use as one step inside a stage.
- A copy that reads where it is writing.
- A header or pragma for variants such as POINTERS, where a pointer is fixed to one strand.
- Conditions on search templates, such as a template first matching where the plan means. These would be `req:`
  facts.
- `.init`; part parameters.
- A ZymeCode grammar, and a translation from a final stage to code.

## Amendment (ZPA Step 9)

Adopted by Susan Stepney, 31 Dec 2026: **in-place copies.** A copy whose W is exactly at R, on the same strand,
overwrites each subunit with itself, so its result is determinate: every subunit it reads becomes its first (next)
copy where it stands, `S -> S^1`. This is the self-scan that evolved replicators use, notably in parasite defence
(Hickinbotham, Stepney & Hogeweg 2021, figure 4). The checker (`zymeplan_zp15.py`, `copy_start` / `copy_options`)
allows it and offers only that outcome; a W strictly inside the part being copied is still an error. Example: the
t3 plan in `zyme/listings/selfscan.zplan` (and `zpa8_defence.py`). All earlier plans mean the same.
