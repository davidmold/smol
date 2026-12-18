# P16 I2R0W2F2: measured executor vs the batch-2 copier rule (18 Dec 2026, exploratory)

Why: batches 1–2 have no exec.tsv. Their copier rule (`net_family.copier_of`) credits every copy
made under a toggleable I to the active, and calls a copy exact if the product equals either
reactant. In batch 2, many P16 other/act survivors have most late copies made by actives that carry
`^A` (Open checks, page 9). The 13 confirmatory P16 `I2R0W2F2` survivors have exec.tsv, so the rule and
the measurement can be compared on the same reactions. No new runs; read-only on
`~/gpuruns/tango/t2c/P16`.

Method:
- **Windows and copies.** The three C3 windows (10k steps ending 1.5M, 1.75M and 2M). Copies of
  abundant species (≥ 1% and ≥ 20 molecules at each point), pooled. Frozen `net_family.py` and
  `families.py` (`t2c_frozen/scripts`), unchanged.
- **Measured:** copier = the molecule on I's strand during the copy instructions (exec.tsv). Exact =
  the product equals the molecule on R's strand. I mixed or no copy instruction: no copier.
- **Rule** (batch 2): copier = the active; exact = the product equals either reactant.
- **Measures.** Same-species share: of exact copies with a copier, those whose copier is the copied
  species, as the confirmatory measured self share. Cross-family share and family cycles: as
  net_family.
- **In vitro.** `trace_i.py`: smol-react `--steptrace --pointers 2022`, mutation off, seeds 1–3,
  the arena's active as active (local `target/release/smol-react`).
  - Per seed, it records each change of I's strand and the op that caused it: `^` is a toggle,
    i.e. an executed `^A`; `>` is a move of I to F. It also records I's strand at each counted `=`.
  - Pairs traced:
    - `acarry_pairs.tsv`: per world, the 15 most-copied pairs whose active carries `^A` or whose
      copies had I off the active;
    - `offactive_pairs.tsv`: the pairs with I off the active, until they cover 80% of the world's
      off-active exact copies (at most 60 pairs).

## Results

**(1) Measured executor.**

| | Exact copies | I = active | I = partner | I mixed | No copy instruction |
|---|---|---|---|---|---|
| All 13 worlds | 858,425 | 0.957 | 0.036 | 0.0004 | 0.006 |

The batch-2 rule credits all of them to the active.
- **11 of the 13 worlds:** ≥ 0.92 of copies with I on the active; the rest is no copy instruction.
- **The other two:**
  - WORLD1 RND19: I on the partner in 0.439 of exact copies;
  - WORLD3 RND09: I on the partner in 0.236.

**(2) Copies from `^A`-carrying actives:** 0.907 of the exact copies (778,543).
- I was on the active in 0.969 of them, the partner in 0.024 and no copy instruction in 0.007.
- **Traced: 183 pairs with I on the active in the arena (215,641 copies).**
  - In every seed, `^A` is executed: I goes to the partner once and toggles back.
  - Every counted `=` ran with I on the active's own strand.
  - So `^A` is carried and executed, but it does not move the copying: these copies are the
    active's, as the rule says.
- **Traced: pairs with I off the active in the arena.**
  - The trace agrees with exec.tsv: every counted `=` ran with I on the partner. The exception is WORLD3 RND18's
    8 traced copies, with no copy instruction in either.
  - How I got there:
    - WORLD1 RND19 (11,079 of its 19,265 off-active copies traced):
      - `^A` toggle, 8,035;
      - `>` move of I to F on the partner, 3,044.
    - WORLD3 RND09 (9,488 of 11,829 traced): all by a `>` move; its actives do not carry `^A`.
  - So the rule's error does not come only from `^A`.
- **WORLD1 RND12, not reconciled.** Its 5,554 exact copies with no copy instruction in the arena
  are made in vitro (4,355 traced) with I on the partner after a `^A` toggle.

**(3) Effect on the batch-2 measures, rule → measured.**

| world | same-species share | cross-family share | points with a family cycle |
|---|---|---|---|
| WORLD1 RND19 | 0 → 0.441 | 0.141 → 0.087 | 1 → 0 |
| WORLD3 RND09 | 0 → 0.237 | 0.196 → 0.115 | 2 → 0 |
| WORLD1 RND13 | 0.009 → 0.0002 | 0.674 → 0.680 | 3 → 3 |
| other 10 | changes ≤ 0.0004 | unchanged (≤ 0.0001) | unchanged |
| median over 13 | 0 → 0.008 | 0.084 → 0.084 | worlds with a cycle: 8 → 6 |

- Mean same-species share: 0.069 → 0.120.
- Mean cross-family share: 0.175 → 0.166.
- **Where the rule fails:** the two worlds with I on the partner. There it calls partner-run
  self-copying cross-family copying, and it finds a family cycle that the measured executors do not
  give.

## Caveats

- **Condition.** One condition (`I2R0W2F2`) and 13 confirmatory worlds. The batch-2 worlds with
  most `^A`-carrying copies are mostly in `I2R0W1F1` and `I2R0W2F1`, which have no exec.tsv.
- **Seeds.** Different seeds from batch 2.
- **Windows.** The same three 10k windows as C3, not batch 2's late windows.
- **Same-species measure.** Batch 2's same-species share uses placed copies; this one uses exact
  copies with a copier.

## Files

- `p16exec.py`: arena extraction, run on aida:
  `~/smenv/bin/python p16exec.py ~/gpuruns/tango/t2c_frozen/scripts OUT <13 world dirs>` in
  `~/gpuruns/tango/t2c/P16`.
- `p16exec.json`: per world: I codes, ^A-carrying subset, measures (rule, measured).
- `trace_i.py`: in-vitro tracer: `trace_i.py target/release/smol-react PAIRS.tsv`.
- `acarry_pairs.tsv` → `trace_i.tsv`, `offactive_pairs.tsv` → `trace_off.tsv`.
