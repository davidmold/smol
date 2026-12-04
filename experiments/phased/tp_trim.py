#!/usr/bin/env python3
"""tp_trim.py COMM_DIR OUT_DIR -> OUT_DIR/checkpoint_2500000.txt.gz and a species.tsv.gz holding
only the species in that checkpoint (molecules' species and the species recorded in their bonds).

The communities' full species lists are ~1 GB each and ckpt_edit.py copies the list into every run
directory. The list only maps ids to sequences (for logs and the scan), not the dynamics; a resume
under SPECIESFORGET loads just the live species anyway. (PLAN_transplant.md)
"""
import gzip, os, shutil, sys

src, out = sys.argv[1], sys.argv[2]
ck = "checkpoint_2500000.txt.gz"
os.makedirs(out, exist_ok=True)
shutil.copy2(f"{src}/{ck}", f"{out}/{ck}")
ids = set()
with gzip.open(f"{src}/{ck}", "rt") as f:
    L = f.read().split("\n")
i = next(k for k, l in enumerate(L) if l.startswith("MOLS "))
for m in L[i + 1:i + 1 + int(L[i].split()[1])]:
    p = m.split()
    ids.add(int(p[3]))
    if len(p) > 8 and p[5] == "A":
        ids.update((int(p[7]), int(p[8])))
found = 0
with gzip.open(f"{out}/species.tsv.gz", "wt") as w:
    for name in ("species.tsv", "species.tsv.gz"):
        p = f"{src}/{name}"
        if not os.path.exists(p):
            continue
        try:
            for l in (gzip.open(p, "rt", errors="replace") if name.endswith(".gz") else open(p, errors="replace")):
                t = l.find("\t")
                if t > 0 and l[:t].isdigit() and int(l[:t]) in ids:
                    w.write(l)
                    found += 1
        except EOFError:
            pass
missing = len(ids) - found
print(f"{src}: {len(ids)} species in the checkpoint, {found} rows written" + (f", {missing} NOT FOUND" if missing > 0 else ""))
sys.exit(1 if missing > 0 else 0)
