# rmix: how the original founder's I2R2W2F2 survivors copy with R mixed (probe, 16 Dec 2026)

Read-only on aida (`~/gpuruns/tango/t2c/orig`, confirmatory runs). t2c_frozen and run data untouched,
no binary rebuilt; in-vitro work used the local `target/release/smol-react` (`--steptrace`,
POINTERS 2222, mutation off, seeds 1-3, identical traces for every seed).

Scripts: `dominant.py` (dominant executor in (1.99M, 2M], from exec.tsv + species.tsv),
`trace.py` (per-instruction trace; product positions mapped through W's positions and the `%` cut),
`annotate.py` (toggle positions and diff against the founder), `who.py` (arena: which reactant the
R-mixed copies equal). Outputs: `trace_out.txt`, `annotate_out.txt`, `who_out.txt`.

Founder `WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$BLUBO^B>C$=?>$$BLUBO%}OYHOB` (64): `^B`@42, `>C`@44.

| world | executor (len) | exact copies in window / world | R code | toggles | R strand changes | product read from | exact copy of |
|---|---|---|---|---|---|---|---|
| W1 RND17 | `?=?>K$O^BC=?F>$UQ%}HD` (21) | 8092/51069 | m | `^B`@7; no `>C`, no `>B` | once, step 66, `^B` at I act:7, R act:21 -> pas:0; never back | passive 0-20 (all 21) | itself (the passive) |
| W3 RND19 | `==?>$VBO^BR$=?>$BO%}OB` (22) | 4617/50296 | m | `^B`@8; no `>C`, no `>B` | once, step 67, `^B` at I act:8, R act:22 -> pas:0; never back | passive 0-21 (all 22) | itself (the passive) |
| W3 RND32 | `$=?>$=^BB$=?>$ZUO%}OXNH` (23) | 4623/37471 | m | `^B`@6; no `>C`, no `>B` | once, step 71, `^B` at I act:6, R act:23 -> pas:0; never back | passive 0-22 (all 23) | itself (the passive) |
| W1 RND23 | `$UL^W$B%>C$=?>ABLO$HYO$UL^W$B%>C$=?>ABLO` (40) | 301/15757 | a | `^W`@3,25 (F), `>C`@8,30; no `^B` | none | active 0-39 (with `$HYO`) | itself (the active) |
| W1 RND29 | `?$^CBAT^$AB>CM$=C?D>D^D%O` (25) | 7343/53354 | a | `^C`@2 (W), `^$`@7 (F), `^D`@21 (F), `>C`@11; no `^B` | none | active 0-24 | itself (the active) |

Diffs against the founder (difflib; `=`kept[founder positions], `-`deleted, `+`inserted, `x->y`replaced)
are in `annotate_out.txt`. All five lost the 36-symbol letter prefix. The three R-mixed executors keep
`$`, `^B`, the `=?>` loop and `%}` but lost the founder's `>C` (W to F) right after `^B`, and each has
two copy loops (`=?>` before `^B`, `=?>` again after it). W1 RND29 and W1 RND23 lost `^B` and move W
to the passive instead (`^C`, or `^W`+`$B` then `>C`).

## What the trace shows

R-mixed executors (all three the same): W starts at the active's position 0 and no instruction moves
it to the partner or to F. Loop 1 runs with R on the active: each `=` writes the active's own symbol
back onto the same position (21/22/23 writes, W position = R position every time, content unchanged),
which leaves R and W at the active's end. `?` (R at end) exits the loop, `^B` moves R to the
passive's position 0, and loop 2 appends the passive's symbols to the active's tail (21/22/23 writes
at the active's end). `$` sets F to the old end, `%` cuts there and releases the tail: every product
symbol was read from the passive. With itself as partner this is an exact self-copy.

Contrasts: W1 RND29 (same/act) and W1 RND23 never move R; W is sent to the passive's end (`^C`/`>C`,
or `^W`,`$B`,`>C`), one loop copies the active onto the passive's tail, and `%` on the passive releases
it: every product symbol read from the active. W1 RND23's executor gives no copy with itself
(85 steps, 0 counted `=`, releases its 22-symbol back half `$HYO$UL^W$B%>C$=?>ABLO` by a cut); its
arena copies are made mostly with the 4-symbol `$HYO` as passive (249/301 in the window), and that
pair, traced, gives an exact copy of the executor.

Arena check (`who.py`, R-mixed copies by the three executors in the window): when the partner is a
different species, the product equals the passive in 3547 / 1970 / 1792 placed copies, the active
in 0 / 0 / 0, neither (mutants) in 21 / 16 / 236; the rest are executor-with-itself.

## Reading

Observed: in these executors the strand switch is how R reaches the template. R reads the active
first only to walk W to the active's end (an in-place rewrite that changes nothing), then `^B` puts R
on the passive, which is the molecule copied. So "R mixed" here means "copies the passive, with W on
the active", the founder's own scheme (R to partner, write on own tail, cut) minus `>C`.

Hypothesis (not tested): losing `>C` made the first pass the way to move W to the end; R mixed is the
exec log's label for that two-pass route, not a mixture of templates.
