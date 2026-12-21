# sr4: the 5 most abundant late species, which parts of the design are kept (21 Dec 2026)

Exploratory, read-only on the confirmatory runs (`~/gpuruns/tango/t2c/sr4`); no new runs, no in-vitro reactions.
All 145 surviving worlds of I2R0W2F2 (25), I2R1W2F2, I2R2W2F2 and I0R1W2F2 (40 each), both layouts pooled.
Top 5 per world by mean count over the 10 popdy samples in (1.99M, 2M]: 725 entries.

- `extract.py` (aida) -> `top5.tsv`; `motifs.py` -> `species.tsv`, `motifs.txt`; `cross.py` -> `cross.txt`.
- Motif tables use species of at least 25 symbols (666); the 59 shorter ones are counted apart.
- "worlds" = worlds where at least half of the long top-5 species have the feature. The top 5 of one world are
  often close relatives, so worlds, not species, are the independent units. No tests were done.
- What the changed parts do is read from the sequences, not traced or measured.
