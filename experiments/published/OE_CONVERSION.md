# Partner conversion ("prions") across the paper's runs and ours

11 Dec 2026. Follow-up to the Gemini observer report (observe-build), which named a class of
molecule that, as the active partner, rewrites its partner in place into a copy of itself
(usually also releasing a copy) and is sterile with itself. Gemini's reaction-level claims were
checked with the engine and hold (W4 T350/T465, W1 T73579, W3 T24524, W5 T11840).

`oe_scan.py` adds a `conversion` flag to the 2024 paper's reaction classes: the two inputs differ
and one of them ends the reaction as an exact copy of the other's starting sequence. It also fixes
the pairing of observed reactions in the C++ files (the writer sometimes files a passive under
the previous reaction header): observed-reaction counts now equal their `rprops` exactly, and the
classes agree to within one reaction (run 2 and run 6, 4 record points).

Data: `scan_pub.tsv` (the 8 archive runs, every 20k steps), `scan_smol.tsv` (today's smol worlds
under the paper's rules, every kept checkpoint: 100k; the three new parasite-free worlds every
20k, to 680k at the time of the scan).

## Results

| | conversion, % of observed reactions | % of the paper's "parasitic" reactions that are conversions |
|---|---|---|
| Archive runs 1-8 | 0.1-5.5 (run 6: 5.5, run 1: 2.0, others 0.1-1.3) | 0.1-24 (run 6: 24, runs 1 and 5: 6, others 0.1-2) |
| smol, paper setup (14 worlds with checkpoints) | 0-5.3 | 0.4-41 (box 23023: 41) |
| smol, parasite-free | 0.00-0.02 | 0-0.1 |

- **Conversion is a recurrent reaction type, not a one-off.** It occurs in every run of the paper
  and in every smol world under the paper's rules, usually at 0.5-2% of reactions, peaking at
  5-15% at some record points.
- **The 2024 classification counts most of it as parasitism**: 70-97% of conversion reactions
  in most worlds are classed parasitic (in run 2 about half are mutual). In run 6 a quarter of
  the "parasitic" reactions are conversions.
- **No sign of conversion driving the extinctions we have data for.** The two dead smol worlds
  with checkpoints before death show 0.0% (box 24024, died 1.42M) and 2.0% (box 22022, died
  731k) over their last three checkpoints. W4 (died 42k, Gemini's prion case) has no checkpoint
  early enough to check.
- **Not checked yet**: whether conversion precedes the label-to-instruction binding transitions
  in other worlds, as in the three Gemini found.

## A side result about the "parasitic" class

In the parasite-free worlds (no product is placed unless it can copy itself), the 2024 scheme
still classes **10-12% of observed reactions as parasitic** (paper-setup worlds: 16-30%). The
pairwise definition (in the A-B reaction one partner gains a copy, and the other gains none in
either order) includes asymmetric copying between two molecules that can each copy themselves. So
roughly half of the "parasitic" signal at the paper's typical levels arises without any molecule
that cannot replicate. Caveat: the parasite-free worlds were scanned only to 680k steps, against
2M for the rest.
