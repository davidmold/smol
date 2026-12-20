# P16 and S16: survivors in T1-non-viable conditions (20 Dec 2026, exploratory)

This repeats the pi1 check (`../pi1_nv/`, TANGO_PLAN "pi1: the 8 T1-non-viable I0 conditions") for the two
founders that also have survivors outside their viable lists: **P16, 80 worlds** and **S16, 33**. It is
read-only on `~/gpuruns/tango/t2b2_{P16,S16}`, and no analysis was rerun.

## The conditions

All are I0 (I fixed on the partner). A world counts as a survivor if popdy has a sample at 2M.

| founder | condition | survivors | what T1's self-reaction does (20/20 seeds) | early mechanism (all survivors, ≤ 10k) |
|---|---|---|---|---|
| P16 | I0R0W0F2 | 1/40 | nothing written into new space: W overwrites the partner in place; both reactants unchanged | `^` point mutant (H→^ at 28) |
| P16 | I0R0W2F2 | 3/40 | copy left on the active's tail (dimer, 166); nothing released | dimer (3/3) |
| P16 | I0R2W0F0 | 39/40 | releases a 67-symbol truncation (founder minus its first 16) | truncation (39/39) |
| P16 | I0R2W2F0 | 37/40 | the same 67-symbol truncation | truncation (37/37) |
| S16 | I0R0W1F2 | 3/40 | dimer (161–162), nothing released | dimer (3/3) |
| S16 | I0R0W2F2 | 9/40 | dimer | dimer (9/9) |
| S16 | I0R1W2F2 | 2/40 | dimer | dimer (2/2) |
| S16 | I0R2W0F2 | 2/40 | in-place overwrite, as P16 I0R0W0F2 | `^` point mutant (H→^ at 7; H→^ at 28) |
| S16 | I0R2W1F2 | 1/40 | dimer | dimer (1/1) |
| S16 | I0R2W2F2 | 16/40 | dimer | dimer (16/16) |

Totals 80 and 33, as each founder's report gives. Every survivor falls into one of the three mechanisms; none is
"other" (`early.py`, `early.log`).

## 1. Why T1's self-reaction fails (`selfcheck.sh`, `selfcheck.log`, `traces/`)

The rerun matches T1: smol-react (T2 build) `--final --self`, step cap 20,000, seeds 1–20.
- In every condition: P(bind) 0.723, the reaction ends normally (≈ 257–307 steps), and the outcome is
  the same in all 20 seeds.
- So it is not the step cap, not the seed and not binding. The self-reaction never releases an exact
  copy. This is the same finding as for pi1.

From the step traces (`tsum.awk` compacts them). The founders' code runs on the partner (I0), and the
label-less `$` moves F to I's position on the partner.
- **Dimer (F2, W on the active, or toggled there).** `>C` sends W to the active's end, so the copy
  loop writes the whole founder onto the active's tail. The final `%` cuts the partner at F = its own
  end, so nothing is released. The active is left as the founder twice. In S16's five dimer
  conditions the I and F columns of the traces are identical; R reads the partner or its own strand,
  and in a self-reaction those are the same sequence.
- **In-place overwrite (P16 I0R0W0F2, S16 I0R2W0F2).** W is fixed on the partner at position 0, and
  F is still on the active's strand when `>` runs, so W cannot jump to the tail. The copy loop
  rewrites the partner over itself (positions 0–79, the same symbols), and `%` cuts at the partner's
  end. Nothing new is made.
- **Truncation (P16 F0).** `>B` puts R on the partner. P16's `^B` then toggles it back to the
  active's strand, at its start position 16. R copies the active from 16, W writes onto the partner's
  tail, and `%` at F = 83 releases a 67-symbol copy without `WWGEWLHHHRLUEUWJ`. As with pi1's F0,
  this is a truncation, not the founder.

## 2. What sustains the worlds (`invitro.sh`, `invitro.log`; smol-react --compat as pi1_nv)

- **Dimer helper (all F2 dimer conditions, both founders; as pi1).** With the founder as string1 and
  its dimer as passive, the dimer's code runs.
  - The copy goes onto the founder's tail, so the founder becomes the dimer.
  - The `%` cuts the old dimer at 83: one founder is released and the old dimer is left as a founder.
  - Founder units go from 3 to 4. This matches the arena's top early reaction in every sampled
    world: founder × dimer → founder (about 70–80% of placed products by 10k).
  - The dimer itself appears from the founder's self-reaction.
- **Truncation pair (P16 F0; as pi1's F0).**
  - P16 × truncation gives P16 (290 steps); truncation × P16 gives the truncation (256 steps).
  - The truncation does not copy itself: truncation × truncation binds (P(bind) 1.0) but makes
    nothing, and its T1 self-test passes 0/20.
- **`^` point mutant (new: P16 I0R0W0F2, S16 I0R2W0F2).** Here the founder alone makes nothing, so no
  helper appears. The worlds are carried from 1k–10k by a one-symbol mutant that changes an `H` in the
  label region to `^`.
  - The mutants: P16 `…DYGR^JLR…` (position 28); S16 `…WLH^HRL…` (position 7) in RND04, and
    position 28 in RND05.
  - In vitro the mutants pass T1 in their condition: P16m28 20/20 (also 20/20 in I0R0W2F2), S16m28
    19/20, S16m7 19/20. The founder passes 0/20.
  - Why, from the trace: the new `^J` / `^H` toggles **F onto the partner** at step 28 / 8, before any
    jump. The `>` jumps then send the partner-fixed W (and R) to the partner's end. The copy goes onto
    the partner's tail, and the `%` at F = the partner's end cuts it off: an exact copy is released.
  - So these worlds are founded by a mutant that is T1-viable, not by a helper.

## 3. Early and late (`worlds.py` = pi1_nv's with ROOT from the environment; `worlds_out.txt`)

20 worlds (8 P16, 12 S16; WORLD1 and WORLD3 where both exist, all where there are ≤ 3); placed
products from copies.tsv.
- **1k–10k.** Exact copies are 62–95% of placed products: 0.89–0.95 in the mutant worlds, 0.70–0.84
  in the dimer worlds, and in the truncation worlds 0.62–0.63 (WORLD1) and 0.92–0.94 (WORLD3). The
  first 1000 steps of the mutant worlds have 0–1 placed products.
- **100k (`late_self.sh`, `late_self.log`).** In 15 of the 20 worlds both top species are
  T1-viable self-copiers in their own condition (18–20/20): all 8 P16 worlds and 7 of the 12 S16. Most have gained a control change: a new
  `^` at 28, 6–7, 32–33 or 65–68, or, in P16's F0 worlds, the `>` of `>B` at 38 replaced by `R` or
  `Q`. In the other 5 (all S16) neither top species self-copies (0/20):
  - S16 I0R1W2F2 (both worlds) and I0R2W1F2: the founder-length species still forms a dimer, and a
    64-symbol truncation binds itself but copies nothing.
  - S16 I0R0W1F2 RND20: its top species is a 160-symbol dimer.
  - S16 I0R2W2F2 WORLD1: P(bind) 1, no copy.
- **2M.** Exact copies are 19–98% of placed products.
  - Most sampled worlds are dominated by exact self-pairs of evolved relatives (lengths 43–80).
  - Two worlds (P16 I0R0W2F2 RND06, S16 I0R0W2F2 RND02) have very short self-copiers (lengths 7–8)
    at the top.
  - The S16 I0R1W2F2 and I0R2W1F2 worlds are still carried by dimer-type pairs (77 × 154, 43 × 86;
    exact share 0.19–0.45).
  - S16 I0R0W1F2 RND20 ends with short cross-copying pairs (lengths 12–19).

## Summary for the viability question

- These survivors are replicating. T1 missed them for the reasons already found for pi1: a dimer
  helper (F2) or a truncation that copies back (P16 F0). There is also a third route not seen in pi1:
  a one-step `^` mutant that is itself T1-viable.
- P16's F0 conditions survive almost completely (39/40, 37/40). The dimer conditions survive at
  1–16/40, and the mutant conditions at 1–2/40.
- By David's pi1 rule ("add if they are genuinely replicating"), all 10 conditions qualify by the
  arena evidence. Two caveats for that decision:
  - The mutant conditions (P16 I0R0W0F2 1/40, S16 I0R2W0F2 2/40) are carried by a T1-viable mutant
    rather than by the founder with a helper.
  - Several S16 dimer-condition worlds are still helper-carried at 2M.
- No founder's analysis has been rerun.

Code and logs are in this folder. `nv_P16.txt` and `nv_S16.txt` list the survivors.
