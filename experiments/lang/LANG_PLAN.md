# Language search: plan and decisions (docs/language_search.md, revision 2)

## Decisions after L1, before any evolution (David, 9 Dec 2026)

Taken after the first screen (`screen_v1/`, superseded) and before any L2 run. They change the
spec where it says otherwise.

1. **Seed-only basis.** The stop rule (section 3) and the choice of the 8 L2 languages (section 4)
   use each language's measures on the compiled seed, the L2 AGENT and the one reference viable in
   all 36 languages (76 of the 180 compiled references are viable: seed 36, e57 8, e21 12, e32 8,
   e36 12). Measures on the evolved references are reported as secondary. The screen summary also
   reports which axis makes compiled e57, e21, e32 and e36 non-viable.

2. **Executed-code variety replaces code-skeleton variety.** The skeleton (section 3) counted every
   opcode in the string; about 80% of the distinct skeletons along the walks differed only outside
   the core program (opcodes in letter regions that never run), and grouped mutation order halved
   the count. The new measure: the canonical sequence of instructions actually executed in each
   viable variant's self-copy reaction (smol-screen records the trace of the first passing seed:
   every instruction site the active executes, in order of first execution, as a token: the opcode;
   `^X`, `>X`, `+X` with the argument resolved to I, R, W, F in the language; `$L`/`?L` for a
   labelled search or test; a `p` prefix for a site on the partner's string; loop iterations and
   letters executed as no-ops do not count). Executed-code variety = distinct executed code among
   the accepted variants of the 100 walks by 200 steps (also by 50 and 100, and per walk). The
   screen is rerun and the 3x stop rule reapplied with robustness and executed-code variety; if
   neither reaches 3x, stop and report (the family needs widening before L2). Section 4's "lowest
   and highest in code-skeleton variety" and its readout (b) use executed code accordingly
   (readout (b) for L2 is to be fixed before L2).

3. **Coarse copy patched.** `L_COPY 0`'s `=` copies up to the template's length as it was when the
   instruction started (and still stops at MAXLEN), so a copy onto the same strand cannot run away
   to MAXLEN. Unpatched, coarse worlds filled with strands at the 2,000 cap (0010 at 50k: mean
   length 1678, 4513 of 8577 molecules at the cap; 0101: 809, 2799 of 8375), and ran at ~6 steps/s
   on the CPU and ~55 on the GPU. The L0 gates were rerun on the patched build (all of them; the
   coarse languages' resume tests never finished on the old one) and the coarse languages are in
   the new screen.

## Not yet fixed (before L2)

Window lengths and null replicates (section 4), the L2 readout (b) definition on executed code,
and the 8 languages (proposed by `summarise_screen.py`, to be confirmed).
