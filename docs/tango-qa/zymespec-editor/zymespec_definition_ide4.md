# ZymeSpec with refinement: language definition (IDE Step 4 form)

Proposed at IDE Step 4 (Susan Stepney's request, 30 Dec 2026). "ZymeSpec" is a provisional name, and all of
this is exploratory design work, not a confirmatory result. It extends the Step 13 form (`zymespec_steps.md`,
fixed by Susan on 26 Dec 2026). Every Step 13 item is still a valid item, with the same meaning.

Files:
- checker: `zymespec_ide4.py`;
- examples: `zymespec_examples_ide4.txt`;
- one example of each problem: `zs4_errors.py`;
- tests: `zs4_test.py`;
- the S&H 2021 and later definitions used as a library: `zymespec_defs.txt`.

## What changes

1. **A definition is a chain of stages**, as in ZymePlan: `name(…) ≜ stage ⊑ stage ⊑ …`. Each later stage
   *refines* the one before: it resolves some of its non-determinism. Examples:
   - it chooses a branch of a disjunction: `repl(A, B)` ⊑ `repl2(A ⋗ B)`;
   - it fixes a value left open: "more A" ⊑ "exactly one more A";
   - it names the outcome: `A ⋗ B → [A, B] + L where …` ⊑ `A ⋗ B → [A, B, B]`.
2. **A chain can end in a link to ZymePlan.** `⊑ plan copyoff(A, B)` says the ZymePlan definition copyoff
   implements the stage before it. `⊑ plan table parasite(P = PAR, R = P16)` does the same for a ZymePlan reaction
   table, naming which molecule each parameter is.
3. **Each stage has its own where-clause.** In Step 13 the where-clause closed the whole body.
4. **Layout.** An item starts on a line that is not indented. Indented lines, and lines starting with `⊑`,
   continue it. `\` at the end of a line still continues it, so every Step 13 file reads the same.

## Grammar

The notation is Susan's from Step 12: `<production>`, `"literal"`, `?phrase?`, `[ ]` optional, `{ }` zero or
more, `|` choice.

```
<spec>        := { <definition> | <formula> }
<definition>  := <property> "≜" <chain>
<chain>       := <stage> { "⊑" <stage> }                       % as in ZymePlan
<stage>       := <formula> [ "where" ?predicate over <name>s? ]
               | "plan" <use>                                  % last stage only: a link to a ZymePlan definition
               | "plan" "table" <def_name> [ "(" <name> "=" <name> { "," <name> "=" <name> } ")" ]
<use>         := <def_name> [ "(" <name> "," <name> ")" ]      % exactly ZymePlan's <use>
<property>    := <def_name> "(" <reactants> [ ";" <names> ] ")"
<reactants>   := <pair> | <names>
<pair>        := <name> ( "⋗" | "▶" ) <name>
<formula>     := <reaction> | <property> | ?predicate over <formula>s?
<reaction>    := <pair> [ "→" <outcome> ]
<outcome>     := "[" <names> "]" [ "+" <prod_list> ]
<prod_list>   := <name> | "[" [ <names> ] "]"
<def_name>    := lower { lower | digit | "-" }
<name>        := upper { upper | digit } { "′" } | "⊥"
<names>       := <name> { "," <name> }
```

The connectives and quantifiers are those of Step 13. In a where-predicate, the checker can evaluate:
- `=` and `≠`, between names or lists;
- `∈` and `∉`, with a list or a set `{…}`;
- `[ … ] + L` (lists are compared as multisets);
- `L \ {…}`;
- counts `#X in list`, with `+ n`, compared by `< > ≤ ≥ = ≠`;
- `¬ ∧ ∨ ⇒` and parentheses.

Anything else is allowed but not evaluated, and the checker says so. That covers string structure (`·`, `⊏`,
`|X|`), multisets (`⟅ ⟆`), `L_new`, and quantifiers inside the predicate.

You can type ASCII forms instead of the symbols:

| symbol | ASCII | symbol | ASCII | symbol | ASCII |
|---|---|---|---|---|---|
| `⋗` | `.>` | `→` | `->` | `⊑` | `[=` |
| `▶` | `\|>` | `≡` | `==` | `⊥` | `_\|_` |
| `≜` | `=def` | `⇒` | `=>` | `≠` | `!=` |
| `≤` | `<=` | `≥` | `>=` | `′` | `'` |
| `¬` | `not` | `∧` | `and` | `∨` | `or` |
| `∀` | `forall` | `∃` | `exists` | | |

The editor's layout step turns them into the symbols.

## Terms shared with ZymePlan

The two languages use the same names for the same ideas:

| term | ZymeSpec | ZymePlan |
|---|---|---|
| a file | `<spec>` | `<plan>` |
| a definition | `<definition>` | `<definition>` |
| its name | `<def_name>` (Step 13: `<pname>`) | `<def_name>` |
| the refinement chain | `<chain>` := `<stage> { "⊑" <stage> }` | the same |
| a stage | a formula (with its where) | a sequence of steps |
| the specification | the first stage | the first stage |
| using another definition | a property in a formula stands for its **first stage** | a use stands for its **specification** |
| a strand or molecule | `<name>` (Step 13: `<rname>`) | `<name>` |
| a table of reactions | a network property over several pairs | `table … end` |
| "binds as first molecule" | `X ⋗ Y` | `X ⋗ Y` (in a table) |
| "does not bind" | `X ▶ Y` | `X ▶ Y` (in a table) |
| layout | `⊑` at the left on its own line; stage lines indented | the same |
| comments | `--` or `%--` | the same |

Two Step 13 nonterminals are renamed to match ZymePlan: `<pname>` → `<def_name>` and `<rname>` → `<name>`. Each
language keeps what only it needs:
- ZymeSpec keeps outcomes, primes and where-clauses.
- ZymePlan keeps atoms, copies, pointers and actions.

## Static semantics (checked)

- S1–S4 are those of Step 13. Briefly:
  - an outcome's first list has at least two names, and ⊥ appears only among the first two;
  - `▶` has no outcome;
  - each property has one shape;
  - every name in a where-predicate is bound.
- S5: in a definition, the reactants of every reaction, and the arguments of every property used, are the head's
  parameters (or quantified).
- S6: a plan link is the last stage of a chain, and comes after at least one other stage. Its property has no
  extra components (`; Z`). For a definition link:
  - the head has one reaction (`X ⋗ Y`, or one or two names);
  - `(…)` names two of the head's parameters. Default: the head's reactants; for one name X, `(X, X)`.

  For a table link, `(P = PAR, …)` covers every parameter. Without it, the parameters must be the table's
  molecule names.
- A definition name is defined once.

## Meaning

**Models.** A model gives every ordered pair of strings (X, Y) either *no binding* (`X ▶ Y`) or one outcome
`[X′, Y′] + L`, where:
- X′ and Y′ are what X and Y become (⊥ if destroyed);
- L is the multiset of products.

X is the molecule that binds first and executes, as in a ZymePlan table entry `X ⋗ Y`.

**A stage** holds in a model under an assignment of strings to its parameters. Equal names are equal strings,
but two different parameters may still be the same string: `repl(A, B)` includes the case A = B.
- A reaction pattern's other names (A′, L, C, …) are bound by matching the pattern against the outcome. They may
  equal each other or a parameter, as in S&H.
- A property used in a formula stands for its first stage, with its arguments substituted, as a use does in
  ZymePlan.

**Refinement.** Stage *k+1* refines stage *k* when every model and assignment that satisfies stage *k+1* also
satisfies stage *k*. So the chain only ever removes possibilities, and the last stage is the most determined.
- A stage that no model satisfies is an error. Refining to "false" would satisfy everything vacuously.
- A stage equivalent to the one before is allowed, and noted.

**A link** `⊑ plan d(X, Y)` takes the specification of ZymePlan definition d: its first stage's initial and
final SStr lines. It reads them as a reaction X ⋗ Y:
- the plan's strands are X and Y, in d's parameter order;
- each final strand is named after removing copy superscripts (B¹ is the string B):
  - a strand equal to an initial strand is that parameter;
  - an empty strand is ⊥;
  - any other strand is a new string (different strands give different new strings).

The link holds if this reaction satisfies the stage before it, whatever the outcomes of any other pairs that
stage mentions. If the stage before allows only this outcome, the plan's specification is exactly that stage;
otherwise the plan resolves the rest of the non-determinism. A table link does the same for every listed entry:
- `X ⋗ Y ≜ chain` gives that entry's specification;
- `X ▶ Y` gives no binding;
- unlisted pairs stay open.

**Which plans a link can name.** In the IDE, these are the project's `.zplan` files, then those of the
libraries it imports. In the stand-alone editor, they are the ZymePlan editor's example plans. The first
definition with the name wins, and the result says which file it came from.

## The checker

`zymespec_ide4.py` decides refinement by **bounded model checking**:
- it tries every way the parameters can be equal or distinct;
- for every pair the stages mention, it tries every outcome built from the parameters and up to 3 new strings,
  with up to 3 products (more if a pattern names more, up to 5), counted up to renaming the new strings.

Its answers are exact within that bound, and the bound is stated with them. A refinement that fails only with
4 new strings, for example, would be missed. Each stage is compiled into facts about single reactions (atoms),
and the checker combines the possible truth values of each reaction's atoms, so a chain over several pairs stays
cheap.

Stages it cannot evaluate are reported as **not checked**, never as checked. These are:
- string structure in a where-predicate;
- quantifiers over sets (`∀X ∈ S`);
- a where-condition that ties two different reactions together.

A formula item whose top connective is `≡` or `⇒` is a law. The checker reports whether it holds within the
bound.

## Parked (from Step 13, still open)

- `carries(B; A)` (string structure, no reaction pattern).
- `same-outcome` (a relation between two reactions).
- autocat's minimality, which quantifies over subsets of S.
