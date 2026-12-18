# P16 I2R2W2F2: when strand use changes from other/act to same/act (18 Dec 2026, exploratory)

**Question.** In the standard condition, P16's founder copies other/act in vitro: R reads the passive. By
1.5M–2M, its confirmatory survivors copy same/act in the arena (0.999 of exact copies; Post-hoc note in
`docs/tango_confirmatory.md`). When does the change happen, and how? No new runs; read-only on
`~/gpuruns/tango/t2c/P16` (all 40 `I2R2W2F2` worlds, all alive at 2M).

**Method.**
- **Arena** (`p16switch.py`, frozen `net_family.copy_rows`, unchanged). Exact copies of abundant species
  (≥ 1% and ≥ 20 molecules at the window's end) in 10k-step windows ending every 10k up to 200k, then
  every 50k to 2M. Each copy is coded by its I and R strands from exec.tsv: aa = same/act, ap = other/act,
  pp = same/pas, pa = other/pas, other = mixed or no copy instruction.
- **Switch step:** the end of the first window from which every later window has same/act ≥ 0.5.
- **In vitro** (`trace_r.py`). The founder, and each world's most abundant species at 100k, react with
  themselves (smol-react `--self --steptrace --pointers 2222`, mutation off, seeds 1–3, local binary). The
  counted `=` ops are tallied by R's strand.

## Results

**When.** Every world switches between 30k and 70k steps (median 50k; WORLD1 median 60k, WORLD3 50k).

| window ending at | same/act | other/act |
|---|---|---|
| 10k | 0.004 | 0.992 |
| 30k | 0.133 | 0.811 |
| 50k | 0.577 | 0.369 |
| 70k | 0.918 | 0.064 |
| 100k | 0.979 | 0.008 |
| 120k on | ≥ 0.997 | ≤ 0.0004 |

Shares are pooled over the 40 worlds, weighted by copies. After 120k, same/act stays ≥ 0.997 to 2M.
One world has no exact copies of abundant species in the windows ending at 1M and 1.75M.

**How.** The founder carries `$BLUBO^B>C$=`, and `^B` moves R to the partner before the copy loop.

| what replaced `^B` in each world's top species at 100k | worlds |
|---|---|
| `^C` (toggles W instead) | 14 |
| `^` deleted (`B` left) | 10 |
| `^` → `H` | 9 |
| `^` → `I` | 5 |
| `^` → `G` | 1 |
| `^A` (toggles I instead) | 1 |

So no top species keeps `^B` at that site, and none carries `^B` anywhere.

**In vitro:**
- The founder's counted `=` ops all read with R on the partner (249 over 3 seeds).
- 38 of the 40 top species: all with R on their own strand.
- WORLD1 RND16 (72 symbols) and WORLD3 RND12 (70) are truncated at the front. They make no copy with
  themselves in vitro, though their worlds copy same/act in the arena (≥ 0.9998 at 100k). Not traced
  further.

**Reading.** In every world, the change from other/act to same/act happens early (30k–70k). It goes with
the loss of the founder's `^B`, which is the instruction that moves R to the partner. Without it, R stays
on the active, and the copy loop copies the active itself. This is shown for the top species at 100k
only. Whether `^B` is lost in one step or through intermediates was not traced.

## Files

- `p16switch.py`: arena extraction. Run on aida:
  `~/smenv/bin/python p16switch.py ~/gpuruns/tango/t2c_frozen/scripts OUT.tsv $(ls -d I2R2W2F2_*)`
  in `~/gpuruns/tango/t2c/P16`.
- `p16switch.tsv`: per world and window: exact copies, shares aa / ap / pp / pa / other, top species
  and its length.
- `top100k_seqs.tsv`: each world's most abundant species at 100k.
- `seqs.tsv`, `trace_r.py`, `trace_r.tsv`: in-vitro R-strand tallies (founder first).
