# A handshake between copiers, and why only one founder evolved it

*Draft for Susan and Simon, 31 December 2026. Exploratory: worked out after the Two to Tango runs, not part of the confirmatory analysis.*

**In short.** In the Tango worlds, one founder (orig) repeatedly evolves molecules that finish copying only partners of their own kind. It seems to do so
because it can't easily reach a better answer, copying itself, which the other founders start with or are one symbol change away from.

**The handshake.** In 24 of the 35 orig I2R2W2F2 worlds alive at 2M steps, and in no other group's, a new kind of copier takes hold. An example:
`$=?>LUA^AC$=?>LUA^BC$=K?>$DBLVBP%}OY`. Its extra `^A` hands control to side 0's code, which hands it back only if side 0 has the `^A` too. So it copies its own kind,
and releases nothing with orig's older type or with parasitic fragments. In 21 of the 24 worlds it arose when two molecules were joined.

**It wins because of what it does.** We added 20 molecules in a clump to three orig worlds, just before their own handshake appeared. The handshake molecule
took over in 51 of 60 runs; the same molecule with `^A` changed to `LA`, which removes the handshake, took over in 3 of 60. Scattered singly, it managed only 7 of 60:
it needs its own kind nearby.

**Why only orig?** David suggested that orig is the only founder that can't replicate itself. In this sense it holds:

| Founder (I2R2W2F2) | Copies at the start | Single-symbol changes that make it copy itself (side 1) |
|---|---|---|
| sr4, S16 | itself | already does |
| P16 | its partner (side 0) | 33 of 5,418 |
| orig | its partner (side 0) | 0 of 4,184 |

A molecule that copies its partner copies whatever it meets, so refusing strangers pays. If orig is made to read itself, its loop never ends, because the
new copy is added to the strand it is reading.

**Copying yourself looks better still.** We added a self-copier (P16 with its `^B` broken) to the same three worlds. It took over in 56 of 60 runs before the
handshake appeared, and in 44 of 60 once the handshake was established. The drop came only in the two worlds that had become more crowded. Unaltered P16, which copies its partner,
also took over (47 and 38 of 60), but nearly always by turning into a self-copier on the way.

**Counting new mechanisms is not enough.** Over all surviving worlds, 390 new mechanisms reached 1% of products after 500k steps. But in a 12-world pilot with a simpler
measure, the real worlds had 11, where random change among working copiers gave 21.6 (p = 0.02). A count alone is therefore not evidence of innovation. The handshake does stand
out: it never passed 5.4% of copiers in 60 drift runs.

**For the ZPA6 labels.** In the one world we checked, the handshake molecule has the same ZPA6 label as the founder (`copyoff`). The labels record what is copied
where, not which strand's code does the copying, so they can miss a change like this one.

**What we don't know**

- Whether self-copying wins by escaping parasites. The residents hardly ever copied the added molecules, so these tests can't say.
- How much of the self-copier's success is due to P16's other features.
- Whether the handshake and self-copiers can coexist. The handshake was still present in most worlds when the runs ended after 200k steps.
- Whether this holds beyond the three worlds used for the takeover tests.

**The broader point: worlds settle, they don't escalate.** Of the 390 new mechanisms, 364 had already been seen in the first 500k steps, and 22 of the other 26 were the
handshake. This fits our November tests on the published Stringmol worlds (`docs/findings.md`, sections 19 and 31-37). There we swapped parasites between times in 2,400 runs. In an arms
race, parasites from the future should do more harm than a world's own; typically they did no more, and less the further ahead they came from. That is turnover, not escalation. A recognition check
that we designed in did not produce a confirmed arms race either. Those tests left open whether a recognition step could evolve by itself. The handshake looks like one that did.

> Stringmol worlds settle on one of a few ways of copying, set mostly by the founder and pointer settings. Parasites cause turnover, not escalation. Even when a
> recognition step evolves by itself, we see no sequence of further innovations following it, within 2M steps.

The time-shift tests used the published worlds and variants of them, not the Tango worlds; the counts of mechanisms come from the Tango worlds.

*Details: `experiments/mechpilot/README.md` and `docs/mechanism_drift_null.md`, branch `mech`.*
