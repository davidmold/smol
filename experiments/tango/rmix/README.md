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
the active", not a mixture of templates.

Hypothesis (founder not traced here): this is the founder's scheme (`^B` R to partner, write on own
tail, cut) with `>C` lost, and the first pass replaced `>C` as the way to put W at the end.

## All 35 survivors (extension, 16 Dec 2026)

The original founder's 35 I2R2W2F2 survivors (`worlds35.txt`, alive in `t2c/results/worlds.tsv`).
The window ends at 2M, as above. Read-only on aida. In vitro: local `smol-react`, POINTERS 2222,
mutation off.

- `survey.py` (aida) lists executors in order of exact copies made, until they cover ≥ 50% of the
  world's exact copies, with at most 40 per world. Each row gives the executor's I and R codes, its
  most frequent partner and the arena check.
  - **Deviation from net_family:** where I was mixed or no copy instruction ran (I `-`), net_family
    gives no executor. Here the copy goes to the active, on whose strand execution starts. Without
    this, 9 worlds could not reach 50%, because most of their exact copies have I mixed. The column
    "I mixed/none" gives that share.
- `classify.py` traces each executor with itself (seeds 1–3, via `trace.py`). The class comes from
  the exact copy of the executor:
  - **pas** (partner-copier): every product symbol was read from the passive;
  - **act** (self-copier): every product symbol was read from the active;
  - **cut:** some or all of the product was never written. It is a piece of a reactant cut loose: a
    dimer's half, or the whole active cut at 0 after one in-place `=`. It is not a copy.
- Where the executor's most frequent arena partner is another species, `classify.py` traces that
  pair too, and the class comes from the pair if the self trace gives no exact copy.
- An executor's copies with I `-` count as cut releases whatever its class. The arena check counts
  only rows where a copy instruction ran.
- Every executor got the same class on all three seeds.
- World call, among the pas and act copies: partner-copying if pas ≥ 0.8, self-copying if
  pas ≤ 0.2, else mixed.
- Outputs: `survey_out.tsv`, `classify_out.txt` (per executor) and `summary_out.txt` (`summary.py`).

Shares are of the listed executors' exact copies. "cover" is their share of the world's exact copies.
| world | executors | cover | I mixed/none | partner-copiers | self-copiers | cut releases | arena diff-partner: = passive / = active | call |
|---|---|---|---|---|---|---|---|---|
| WORLD1 RND01 | 16 | 0.519 | 0.115 | 1.000 | 0.000 | 0.000 | 10987 / 4 | partner-copying |
| WORLD1 RND02 | 1 | 0.656 | 0.001 | 1.000 | 0.000 | 0.000 | 2486 / 0 | partner-copying |
| WORLD1 RND03 | 2 | 0.600 | 0.088 | 1.000 | 0.000 | 0.000 | 10448 / 1 | partner-copying |
| WORLD1 RND04 | 8 | 0.532 | 0.007 | 1.000 | 0.000 | 0.000 | 11670 / 11 | partner-copying |
| WORLD1 RND07 | 18 | 0.501 | 0.151 | 0.970 | 0.000 | 0.030 | 11080 / 166 | partner-copying |
| WORLD1 RND08 | 6 | 0.505 | 0.639 | 1.000 | 0.000 | 0.000 | 8331 / 0 | partner-copying |
| WORLD1 RND11 | 1 | 0.718 | 0.062 | 1.000 | 0.000 | 0.000 | 2837 / 0 | partner-copying |
| WORLD1 RND14 | 1 | 0.505 | 0.001 | 1.000 | 0.000 | 0.000 | 3230 / 0 | partner-copying |
| WORLD1 RND15 | 3 | 0.527 | 0.001 | 1.000 | 0.000 | 0.000 | 10642 / 0 | partner-copying |
| WORLD1 RND17 | 5 | 0.566 | 0.006 | 1.000 | 0.000 | 0.000 | 11986 / 8 | partner-copying |
| WORLD1 RND19 | 6 | 0.526 | 0.038 | 0.991 | 0.000 | 0.009 | 5426 / 0 | partner-copying |
| WORLD1 RND20 | 19 | 0.510 | 0.242 | 1.000 | 0.000 | 0.000 | 9970 / 1 | partner-copying |
| WORLD1 RND21 | 8 | 0.521 | 0.168 | 1.000 | 0.000 | 0.000 | 11796 / 6 | partner-copying |
| WORLD1 RND22 | 40 | 0.383 | 0.978 | 0.952 | 0.000 | 0.048 | 10240 / 9 | partner-copying |
| WORLD1 RND23 | 40 | 0.376 | 0.538 | 0.000 | 0.411 | 0.589 | 0 / 2430 | self-copying |
| WORLD1 RND29 | 7 | 0.523 | 0.002 | 0.000 | 0.997 | 0.003 | 0 / 3702 | self-copying |
| WORLD1 RND30 | 4 | 0.546 | 0.000 | 0.761 | 0.000 | 0.239 | 9345 / 1464 | partner-copying |
| WORLD1 RND33 | 40 | 0.273 | 0.808 | 0.000 | 0.364 | 0.636 | 0 / 754 | self-copying |
| WORLD1 RND35 | 2 | 0.523 | 0.273 | 0.682 | 0.000 | 0.318 | 1947 / 3 | partner-copying |
| WORLD1 RND39 | 12 | 0.515 | 0.656 | 1.000 | 0.000 | 0.000 | 12462 / 2 | partner-copying |
| WORLD1 RND40 | 17 | 0.508 | 0.001 | 1.000 | 0.000 | 0.000 | 11114 / 1 | partner-copying |
| WORLD3 RND07 | 40 | 0.380 | 0.908 | 1.000 | 0.000 | 0.000 | 10487 / 10 | partner-copying |
| WORLD3 RND08 | 8 | 0.528 | 0.393 | 0.994 | 0.000 | 0.006 | 9009 / 3 | partner-copying |
| WORLD3 RND09 | 3 | 0.584 | 0.000 | 1.000 | 0.000 | 0.000 | 13286 / 1 | partner-copying |
| WORLD3 RND19 | 8 | 0.504 | 0.000 | 1.000 | 0.000 | 0.000 | 11622 / 0 | partner-copying |
| WORLD3 RND24 | 23 | 0.505 | 0.848 | 1.000 | 0.000 | 0.000 | 11962 / 7 | partner-copying |
| WORLD3 RND25 | 12 | 0.502 | 0.004 | 1.000 | 0.000 | 0.000 | 13024 / 6 | partner-copying |
| WORLD3 RND28 | 6 | 0.535 | 0.002 | 0.830 | 0.169 | 0.000 | 7388 / 1782 | partner-copying |
| WORLD3 RND29 | 6 | 0.519 | 0.001 | 0.679 | 0.000 | 0.321 | 5885 / 759 | partner-copying |
| WORLD3 RND31 | 40 | 0.339 | 0.997 | 0.000 | 0.000 | 1.000 | 0 / 0 | no copiers |
| WORLD3 RND32 | 9 | 0.523 | 0.045 | 1.000 | 0.000 | 0.000 | 7053 / 0 | partner-copying |
| WORLD3 RND33 | 3 | 0.502 | 0.000 | 1.000 | 0.000 | 0.000 | 11276 / 0 | partner-copying |
| WORLD3 RND35 | 3 | 0.517 | 0.000 | 1.000 | 0.000 | 0.000 | 11103 / 1 | partner-copying |
| WORLD3 RND39 | 4 | 0.518 | 0.002 | 1.000 | 0.000 | 0.000 | 12828 / 0 | partner-copying |
| WORLD3 RND40 | 9 | 0.516 | 0.001 | 0.999 | 0.000 | 0.001 | 11004 / 0 | partner-copying |

Summary: **31 of 35 worlds mainly partner-copying, 3 mainly self-copying (WORLD1 RND23, RND29,
RND33), none mixed, and 1 with no copiers (WORLD3 RND31).**

Executor classes: 298 partner-copiers, 36 self-copiers, 96 cut. The arena check, by in-vitro class,
counts copies with a different-species partner that equal the passive or the active:

| class | = passive | = active |
|---|---|---|
| partner-copiers | 291,924 | 235 |
| self-copiers | 0 | 8,509 |
| cut | 0 | 2,387 |

So the in-vitro class matches the arena for all but 235 copies, under 0.1%.

Notes:
- **Lowest partner share:** among the partner-copying worlds it is 0.830, in WORLD3 RND28. That
  world has one self-copying executor, `$=?>$IG%OPY`.
- **Cut releases:** they are a quarter to a third of the listed executors' exact copies in WORLD1
  RND30 (0.239), WORLD1 RND35 (0.318) and WORLD3 RND29 (0.321).
  - In WORLD1 RND30 they come from one executor, `$=?>CBLUAO%}OZH$`. With itself it runs one `=`
    (an in-place rewrite of position 0), then `%` at position 0 releases the whole active ("active
    destroyed").
  - In WORLD1 RND35 they are the executors' copies with I `-`, where no copy instruction ran.
- **WORLD1 RND23 and RND33:**
  - Their self-copiers are long molecules, dimer-like with two copies of a code block. Each copies
    itself onto the tail of a short passive, usually a 4-symbol `$HYO`, `$HYGO` or `$HYH…` piece.
  - Their cut executors are those molecules' halves, released by cuts. That is why these are the
    two worlds where "cover" stops at the 40-executor cap.
  - In WORLD1 RND23, this window's listed executors have R `a` (2430 copies) or no copy instruction
    (3488); none has R on the passive. The post-hoc note's per-world line (R on the passive, 0.88)
    pools the three C3 windows; the difference is not reconciled here.
- **WORLD3 RND31:** 1153 exact copies in the window, and every listed one is a cut release (I `-`)
  from very long molecules. This is the world with no eligible C3 copies.
- **Worlds with I mixed in most copies** (e.g. WORLD1 RND22 0.978, WORLD3 RND07 0.908): their
  executors, traced, are partner-copiers like the rest. Copies with I mixed are attributed to the
  active, as above.

Reading (observed): in 31 of the 35 survivors, the main executors copy their passive partner (the
other/act route of the founder's level), and the arena agrees. Self-copying (same/act) dominates
only in WORLD1 RND29 and in the two dimer-like worlds, WORLD1 RND23 and RND33.

## C3 sensitivity: cut releases excluded (exploratory, 17 Dec 2026)

**Exploratory, written after the confirmatory results; changes no test or decision.** The C3
endpoints (measured self and hypercycle shares) recomputed with cut releases dropped, for orig, sr4
and P16 in their C3 conditions (203 survivors, `c3_worlds.txt`). t2c_frozen untouched: the repo
copies of `t2_analysis.py` and `net_family.py` (md5 equal to the frozen ones) ran from a scratch
directory on aida.

Method:
- `c3cut.py` reimplements `measured_shares` (same three 10k windows ending at 1.5M, 1.75M, 2M,
  same copies, same family and edge rules), with a row filter. With nothing dropped it reproduces
  `t2c/results/worlds.tsv` m_self and m_hyper in all 203 worlds (0 mismatches).
- The copies come in 226,079 distinct (condition, active, passive, product) combinations, 17.9M
  copies in all. `c3classify.py` classes each in vitro:
  - local `smol-react --steptrace`, that condition's POINTERS, mutation off, seeds 1–3;
  - the reaction used is the one in which the arena's active is the active;
  - the product counts as a real copy only if every symbol was written by a `=` in that reaction,
    with writes mapped through W's positions and the `%` cut at F, as `trace.py`.
- Only combinations that are **cut** on every seed that made the product are dropped. The rest are
  kept:
  - mixed (copy on some seeds, cut on others): 53 combinations, 330 copies;
  - none (product not made in vitro): 3,071 combinations, 32,536 copies.
- `c3effects.py` gives the effects as t2_confirm.py's statistic: per-layout difference of survivor
  means, weighted by n_A + n_B. With nothing dropped it reproduces the confirmatory effects.
- Outputs are in `c3cut_out/`:
  - `shares.tsv`: per world, old and new shares and copies dropped;
  - `effects.txt`;
  - `cut.tsv`: the 1,089 cut combinations;
  - `class_totals.tsv`.

Dropped: 128,310 of 17.9M copies (0.7%).

| founder | condition | survivors | self, old → new | hypercycle, old → new | copies | dropped |
|---|---|---|---|---|---|---|
| orig | I2R0W2F2 | 10 | 0.1801 → 0.1801 | 0.2063 → 0.2063 | 722,988 | 54 (0.01%) |
| orig | I2R2W2F2 | 34 | 0.6673 → 0.6652 | 0.0127 → 0.0127 | 2,163,357 | 17,549 (0.81%) |
| sr4 | I2R0W2F2 | 25 | 0.6759 → 0.6763 | 0 → 0 | 2,400,200 | 2,087 (0.09%) |
| sr4 | I0R1W2F2 | 40 | 0.6839 → 0.6868 | 0 → 0 | 4,282,071 | 90,894 (2.12%) |
| sr4 | I2R2W2F2 | 40 | 1.0000 → 1.0000 | 0 → 0 | 4,593,125 | 16,411 (0.36%) |
| P16 | I2R0W2F2 | 13 | 0.1199 → 0.1199 | 0.1170 → 0.1170 | 852,515 | 31 (0.00%) |
| P16 | I2R2W2F2 | 40 | 0.9999 → 1.0000 | 0 → 0 | 2,915,474 | 1,284 (0.04%) |

The survivor counts are those with a value; the means are survivor means.

| C3 effect (A − B) | with cut releases | without |
|---|---|---|
| C3-orig-self | −0.5163 | −0.5144 |
| C3-orig-hyper | +0.2301 | +0.2301 |
| C3-sr4-self | −0.3189 | −0.3169 |
| C3-sr4-hyper | 0.0000 | 0.0000 |
| C3-P16-self | −0.8877 | −0.8878 |
| C3-P16-hyper | +0.1275 | +0.1275 |

Reading: cut releases are rare among the C3 copies (at most 2% of a condition's copies, in sr4
I0R1W2F2), and excluding them moves no C3 effect by more than 0.002. The confirmatory C3 effects
do not depend on them.

## Dead worlds too

`death/`: all 80 orig I2R2W2F2 confirmatory worlds (exploratory). R-mixed first pass: survived 29/35 (measured at 2M), dead 16/45 (measured just before extinction), Fisher p 3.2e-5; **time-matched** (survivors measured in each dead world's window): 16 dead R-mixed against 20.0 expected, p 0.23. Survivors' R-mixed share rises from 0/35 at ~30k to 29/35 at 2M. See death/README.md.

`p16exec/`: batch-2 copier rule vs measured executor on the 13 confirmatory P16 I2R0W2F2 survivors (exploratory, 18 Dec). I on the active in 0.957 of 858,425 exact copies; ^A-carrying actives execute ^A but toggle back before copying. The rule fails in 2 worlds (I on the partner in 0.44 and 0.24 of copies: same-species 0 → 0.44 / 0.24, cross-family down, family cycle lost). See p16exec/README.md.
