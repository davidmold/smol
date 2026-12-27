# ZymeSpec grammar: the form at each numbered step (provisional name)

Notation from Step 12 on (Susan's): `<production>`, `"literal"`, `?phrase?` (not expanded further), `[ ]`
optional, `{ }` zero or more, `|` choice.

## Step 11 (26 Dec 2026): first draft, ISO EBNF

See `zymespec.ebnf` (kept unchanged as the Step 11 form).

## Step 12 (26 Dec 2026): Susan's simplifications, with fixes

```
<spec>       := { <definition> | <formula> }          % a bare formula is an example, or a law if it uses ≡
<definition> := <prop> "≜" <body>
<prop>       := <pname> "(" <reactants> [ ";" <rnames> ] ")"      % one production for both <head> and <apply>
<reactants>  := <pair> | <rnames>
<pair>       := <rname> ( "⋗" | "▶" | "♦" ) <rname>
<body>       := <formula> [ "where" ?predicate over <rname>s? ]
<formula>    := <reaction> | <prop> | ?predicate over <formula>s?
<reaction>   := <pair> [ "→" <outcome> ]
<outcome>    := "[" <rname> "," <rname> "]" "+" <prod_list>
<prod_list>  := <rname> | "[" [ <rnames> ] "]"
<pname>      := lower { lower | digit | "-" }
<rname>      := upper { upper | digit } { "′" } | "⊥"
<rnames>     := <rname> { "," <rname> }
```

Static semantics:
- `⊥` appears only as one of the first two names of an `<outcome>`.
- A `<reaction>` with `⋗` may have an outcome; `A ⋗ B` without one means "A binds as string1 with B"
  (S&H's react). A `<reaction>` with `▶` has no outcome. `♦` appears only in a `<prop>`.
- For a parser, `?predicate over <formula>s?` is: `¬`, `∧`, `∨`, `XOR`, `⇒`, `≡`, parentheses, and
  `∀` / `∃` `<rnames>` `∈` `<rname>` `":"` `<formula>`.

Changes from Step 11: there is no list of pairs and no pairs among the extra components; `<head>` and
`<apply>` become one production, `<prop>`; no-bind becomes a `<reaction>` without an outcome; `⊥` becomes a
`<rname>`; connectives and quantifiers are left unexpanded; every outcome has an explicit `+ <prod_list>`.

Fixes to the suggested form: `<head>` closes with `")"`. `<rnames>` is `<rname> { "," <rname> }` (as written,
`{ "," <rname> }` starts with a comma), and `<prod_list>` allows the empty list `"[" "]"`.

## Step 13 (26 Dec 2026): ♦ becomes ",", general outcome, `<property>`

**Fixed by Susan, 26 Dec 2026: this is the ZymeSpec syntax in use until further notice.**

```
<spec>       := { <definition> | <formula> }
<definition> := <property> "≜" <body>
<property>   := <pname> "(" <reactants> [ ";" <rnames> ] ")"
<reactants>  := <pair> | <rnames>
<pair>       := <rname> ( "⋗" | "▶" ) <rname>
<body>       := <formula> [ "where" ?predicate over <rname>s? ]
<formula>    := <reaction> | <property> | ?predicate over <formula>s?
<reaction>   := <pair> [ "→" <outcome> ]
<outcome>    := "[" <rnames> "]" [ "+" <prod_list> ]
<prod_list>  := <rname> | "[" [ <rnames> ] "]"
<pname>      := lower { lower | digit | "-" }
<rname>      := upper { upper | digit } { "′" } | "⊥"
<rnames>     := <rname> { "," <rname> }
```

Static semantics:
- S1: the first list of an `<outcome>` has at least 2 names. Names after the first two are products, so
  `[A, B, C]` is `[A, B] + [C]`. `⊥` appears only as one of the first two names.
- S2: a `<reaction>` with `▶` has no outcome. `A ⋗ B` without an outcome means react.
- S3: each `<pname>` has one shape: a `⋗` pair, a `▶` pair, or n names; and k extra components.
  (The grammar would allow overloading by shape, e.g. `harm(A ⋗ B; Z)` and `harm(A, B; Z)`; Step 13 renames
  the second `harm2` instead.)
- S4: every name in a where-predicate is bound by the head, a reaction pattern in the body, or a quantifier.
- `?predicate over <formula>s?` is `¬ ∧ ∨ XOR ⇒ ≡`, parentheses, and `∀`/`∃` `<rnames>` `∈` `<rname>`
  [`":"`] `<formula>` (the colon may be dropped before a nested quantifier). Precedence, tightest first:
  `¬`, `∧`, `∨`, `XOR`/`⇒`, `≡`.

Changes from Step 12: `<prop>` renamed `<property>`; `♦` replaced by `","` (`repl(A, B)`, `hyperparasite(H, P, R)`);
`<outcome>` generalised with `"+" <prod_list>` optional (S&H's own `[A, B, C]` and `[A′, B′]` forms).

Checked with `zymespec.py` on `zymespec_defs.txt`: 97 items (58 definitions, 39 examples and laws) from S&H,
Step 2, Step 7 and Step 9 all parse and pass S1–S4, except `autocat`, whose minimality clause quantifies over
subsets of S, which the formula language cannot do (left in the where clause).

Parked (Susan, Step 13): `carries(B; A) ≜ ∃U: B = U·A` (string structure and no reaction pattern: a possible
special case); `same-outcome` (a relation between two reactions).
