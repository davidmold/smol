#!/usr/bin/env python3
"""inject.py CKPT SPECIES_TSV OUTDIR SEQ N [KEY=VALUE ...] -> copy a checkpoint into OUTDIR with N
molecules of SEQ added in the empty cells nearest the grid centre (free, tank 0), registered as a
new species (appended to OUTDIR/species.tsv), and config keys overridden (e.g. MUTATE=0).
Resume with: smol resume OUTDIR/checkpoint_<step>.txt.gz --nsteps <end> (run inside OUTDIR)."""
import sys, os, gzip, shutil
ck, sptsv, out, seq, n = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5])
over = dict(a.split("=", 1) for a in sys.argv[6:])
os.makedirs(out, exist_ok=True)
L = gzip.open(ck, "rt").read().split("\n")
i = 0; hdr = {}
while not L[i].startswith("MOLS "):
    k = L[i].split(" ", 1)[0]
    if k in ("STEP", "NEXTSPECIES", "SLOTS"): hdr[k] = (i, int(L[i].split()[1]))
    if k == "CONFIG":
        nc = int(L[i].split()[1]); cfg = L[i + 1:i + 1 + nc]
        keys = {c.split()[0]: j for j, c in enumerate(cfg) if c.split() and not c.startswith(("%", "#"))}
        for kk, v in over.items():
            if kk in keys: cfg[keys[kk]] = f"{kk} {v}"
            else: cfg.append(f"{kk} {v}")
        L[i + 1:i + 1 + nc] = cfg; L[i] = f"CONFIG {len(cfg)}"; i += len(cfg)
    i += 1
gx = gy = None
for c in cfg:
    p = c.split()
    if p and p[0] == "GRIDX": gx = int(p[1])
    if p and p[0] == "GRIDY": gy = int(p[1])
gx = gx or 125; gy = gy or 100
nm = int(L[i].split()[1]); mols = L[i + 1:i + 1 + nm]
occ = {(int(m.split()[1]), int(m.split()[2])) for m in mols}
cells = sorted(((x, y) for x in range(gx) for y in range(gy) if (x, y) not in occ),
               key=lambda c: (c[0] - gx // 2) ** 2 + (c[1] - gy // 2) ** 2)[:n]
step = hdr["STEP"][1]; sid = hdr["NEXTSPECIES"][1]; slots = hdr["SLOTS"][1]
energy = any(" e=" in m for m in mols)
new = [f"{slots + k} {x} {y} {sid} {seq} F" + (" e=0" if energy else "") for k, (x, y) in enumerate(cells)]
L[hdr["NEXTSPECIES"][0]] = f"NEXTSPECIES {sid + 1}"
L[hdr["SLOTS"][0]] = f"SLOTS {slots + len(new)}"
L[i] = f"MOLS {nm + len(new)}"
L[i + 1 + nm:i + 1 + nm] = new
with gzip.open(os.path.join(out, f"checkpoint_{step}.txt.gz"), "wt") as f:
    f.write("\n".join(L))
shutil.copy(sptsv, os.path.join(out, "species.tsv"))
with open(os.path.join(out, "species.tsv"), "a") as f:
    f.write(f"{sid}\t{step}\t-1\t-1\t{seq}\n")
print(f"injected {len(new)} x {seq} as species {sid} at step {step}")
