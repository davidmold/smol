#!/usr/bin/env python3
"""Per-world fate for every T2 world, read-only from each world's log.txt.

    world_fates.py TANGO_DIR > world_fates.tsv

Columns: source founder cond layout seed status step molecules
  status: alive (2M reached, no EXTINCT line), extinct (step = extinction step),
          incomplete (no 'done' file: run not finished; step = last step logged)
"""
import os, re, sys

T = sys.argv[1]
ROOTS = [("t2b1", "orig", "t2b1"), ("t2b2", "sr4", "t2b2_sr4"), ("t2b2", "P16", "t2b2_P16"),
         ("t2b2", "S16", "t2b2_S16"), ("t2b2", "sr4pad", "t2b2_padsr4"), ("t2b2", "pi1", "t2b2_pi1"),
         ("t2b2", "simon3", "t2b2_simon3")]
for f in ("orig", "sr4", "P16", "S16"):
    ROOTS.append(("t2c", f, "t2c/" + f))
print("source\tfounder\tcond\tlayout\tseed\tstatus\tstep\tmolecules")
for src, fd, rel in ROOTS:
    root = os.path.join(T, rel)
    if not os.path.isdir(root):
        print("missing", root, file=sys.stderr)
        continue
    for d in sorted(os.listdir(root)):
        m = re.match(r"(I.R.W.F.)_WORLD(\d)_RND(\d\d)$", d)
        if not m:
            continue
        p = os.path.join(root, d, "log.txt")
        if not os.path.exists(p):
            print(src, fd, m.group(1), "W" + m.group(2), m.group(3), "nolog", "-", "-", sep="\t")
            continue
        with open(p, "rb") as f:
            f.seek(0, 2)
            f.seek(max(0, f.tell() - 4000))
            t = f.read().decode(errors="replace")
        e = re.search(r"EXTINCT at step (\d+)", t)
        steps = re.findall(r"Step (\d+) done, number of molecules is (\d+)", t)
        done = os.path.exists(os.path.join(root, d, "done"))
        if e:
            st, step, mol = "extinct", e.group(1), "0"
        elif done:
            st, step, mol = "alive", steps[-1][0], steps[-1][1]
        else:
            st = "incomplete"
            step, mol = (steps[-1][0], steps[-1][1]) if steps else ("-", "-")
        print(src, fd, m.group(1), "W" + m.group(2), m.group(3), st, step, mol, sep="\t")
print("done", file=sys.stderr)
