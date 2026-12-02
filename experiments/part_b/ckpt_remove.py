#!/usr/bin/env python3
"""ckpt_remove.py CKPT OUTCKPT (--species ID,ID,... | --species-file F | --random N --seed S) -> a copy of a checkpoint
with molecules removed: every molecule of the listed species, or N molecules chosen at random (the
matched control). A removed molecule's partner, if it was mid-reaction, is freed. Removed slots go
on the free list. Under CELL_ENERGY a removed molecule's energy (string and tank) leaves the world
with it (an intervention, outside the energy ledger). Prints how many were removed."""
import sys, gzip, random, argparse
ap = argparse.ArgumentParser()
ap.add_argument("ckpt"); ap.add_argument("out")
ap.add_argument("--species"); ap.add_argument("--species-file"); ap.add_argument("--random", type=int); ap.add_argument("--seed", type=int, default=1)
a = ap.parse_args()
L = gzip.open(a.ckpt, "rt").read().split("\n")
i = next(k for k, l in enumerate(L) if l.startswith("MOLS "))
fi = next(k for k, l in enumerate(L) if l.startswith("FREE "))
n = int(L[i].split()[1]); mols = L[i + 1:i + 1 + n]
rows = [m.split(" ") for m in mols]
idx = [int(r[0]) for r in rows]
if a.species or a.species_file:
    txt = open(a.species_file).read() if a.species_file else a.species
    want = {int(x) for x in txt.replace("\n", ",").split(",") if x.strip()}
    drop = {int(r[0]) for r in rows if int(r[3]) in want}
else:
    drop = set(random.Random(a.seed).sample(idx, min(a.random, len(idx))))
keep = []
for r in rows:
    if int(r[0]) in drop:
        continue
    if r[5] in ("A", "P") and int(r[6]) in drop:
        # partner removed: this molecule is freed (keep position, species, string; tank if any)
        e = [t for t in r if t.startswith("e=")]
        r = r[:5] + ["F"] + e
    keep.append(" ".join(r))
free = L[fi].split()[2:]
free = free + [str(d) for d in sorted(drop)]
L[fi] = "FREE " + str(len(free)) + ("" if not free else " " + " ".join(free))
L[i] = f"MOLS {len(keep)}"
L[i + 1:i + 1 + n] = keep
with gzip.open(a.out, "wt") as f:
    f.write("\n".join(L))
print(f"removed {len(drop)} of {n} molecules")
