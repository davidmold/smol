# Mechanism probe (exploratory, Dec 2026)

A mechanism-based alternative to QNN for innovation: classify the productive reactions of a world by
what the reaction does (whose code runs, what is read, where it is written, symbols per loop pass,
what is cut, the product relative to the inputs), and count mechanism types that establish
themselves. Steps 1 and 2 of the plan of 22 Dec 2026 (probe and validation); not yet run on the
exploratory Tango worlds, and not in the report. Builds on `docs/mechanisms.md` (M1, M3).

## Files

- `src/bin/smol-mech.rs`: replays `tag actseq passeq` lines under a run's own config (mutation
  off), K seeds per pair, the logged active kept active (roles as `World::bind`), and prints per
  reaction: products (A, P or nLEN), each product's exec.tsv letters computed exactly as EXECLOG
  does, the I path, copy modes, `=` count, loop passes, toggled pointers, opcode counts, and the end.
  A new binary: no existing output changes.
- `mechprobe.py WORLD SMOL_MECH OUT [--window 500000 --cover 0.95 --cap N --seeds 5]`: per window,
  the productive (act, pas) pairs by products (exec.tsv if present, else copies.tsv), taken in
  order until 95% of products or N pairs; replays them; writes `OUT.pairs.tsv` (modal key, seed
  stability, replay codes, in-world codes) and `OUT.windows.tsv` (coverage).
- `validate.py DIR`: agreement with exec.tsv, coverage, stability, keys per founder and condition.
- `check_vs_react.py`: gate, smol-mech's products equal smol-react `--steptrace`'s.
- `mechpilot.py`: the first pilot (top 25 pairs, smol-react per call); superseded.

## Mechanism key (first cut)

`I<path>|<copy modes>|pp<symbols per pass>|tog<pointers toggled>|<product relation>|<end>`
- path: sides I ran on, collapsed (`a` the active's own string, `p` the passive's);
- copy modes: (R side, W side) of `=` that read a symbol, e.g. `pa` = read the passive, write own;
- symbols per pass: `=` count / backward jumps of I, binned 0, 1, 2, 3+;
- toggled: pointers whose side a `^` changed;
- product relation: A (copy of the active), P (of the passive), frag (other, not longer than both
  inputs), long (longer than both), `-` none;
- end: done, actx / pasx (active / passive destroyed), max.
A pair's key is its modal key over 5 seeds.

## Step 2 results: 560 confirmatory worlds (t2c, 0-2M, 500k windows, cap 1000 pairs)

Run on aida, `~/mechpilot/v1` (binary `~/smol-mech`, separate checkout), about 20 minutes.

| founder | condition | worlds | coverage | exact | code | stable | keys >= 1% |
|---|---|---|---|---|---|---|---|
| P16 | I2R0W2F2 | 40 | 0.690 | 0.964 | 1.000 | 0.868 | 11 |
| P16 | I2R1W2F2 | 40 | 0.635 | 0.959 | 1.000 | 0.889 | 6 |
| P16 | I2R2W2F2 | 40 | 0.642 | 0.955 | 0.999 | 0.829 | 5 |
| S16 | I2R0W2F2 | 40 | 0.729 | 0.957 | 0.998 | 0.830 | 7 |
| S16 | I2R1W2F2 | 40 | 0.632 | 0.969 | 0.999 | 0.916 | 5 |
| S16 | I2R2W2F2 | 40 | 0.625 | 0.965 | 1.000 | 0.903 | 3 |
| orig | I2R0W2F2 | 80 | 0.720 | 0.992 | 0.999 | 0.999 | 9 |
| orig | I2R2W2F2 | 80 | 0.696 | 0.991 | 0.997 | 0.999 | 12 |
| sr4 | I0R1W2F2 | 40 | 0.891 | 0.971 | 1.000 | 0.961 | 6 |
| sr4 | I2R0W2F2 | 40 | 0.914 | 0.955 | 1.000 | 0.910 | 8 |
| sr4 | I2R1W2F2 | 40 | 0.901 | 0.972 | 1.000 | 0.937 | 7 |
| sr4 | I2R2W2F2 | 40 | 0.903 | 0.974 | 1.000 | 0.941 | 7 |
| all | | 560 | 0.781 | 0.969 | 1.000 | 0.926 | |

- coverage: share of products in replayed pairs; exact: share of in-world products whose (kind,
  I R W cut) the replay also makes (copies with 1-2 substitutions count as exact copies); code:
  exec letters alone; stable: share of replayed products whose pair gives the same key on all 5
  seeds; keys >= 1%: keys with at least 1% of the pooled covered products.
- Role failures: none.
- The exact mismatches are mostly in-world products that are neither input nor a 1-2 substitution
  copy, where the replay makes an exact copy: mutated copies (mutation is off in the replay).
- Gate against smol-react: 2,157 of 2,160 reactions equal (12 worlds, one per founder and
  condition, 60 pairs, 3 seeds). The 3 differences are one passive-active pair whose replay depends
  on the draws; smol-react seeds once per file and reacts a with a before a with b, so its draws
  for that reaction differ. Self-pairs and draw-free pairs match exactly.

## Open points before the full run

- Coverage with 1000 pairs is only 63-73% for P16, S16 and orig (long tails of rare pairs). Raise
  the cap, or replay a product-weighted sample of the tail.
- Toggle variants split otherwise identical keys (e.g. `togF` vs `tog-`). Whether that is a
  different mechanism needs the knockout test (does removing the `^` change the product?).
- Stability 83-92% for P16 and S16: those keys depend on the random draws; report "sometimes" keys
  separately or key on the distribution over seeds.
