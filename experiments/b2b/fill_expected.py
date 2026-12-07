#!/usr/bin/env python3
"""G3 fillers: the override each knockout filler should carry, computed independently of the
simulator (the spec's table, check_b2b.spec_table; the replaced molecule's strand from the
original checkpoint; f32 rounding), checked against the knockout checkpoint.

    fill_expected.py ORIG_CKPT KNOCKOUT_CKPT KEEP_CELLS W0.3_CELLS W3.0_CELLS RUN_CONF > expected.tsv

Writes "slot override_hex" per filler (slot labels of the knockout checkpoint); exits 1 if a
filler's w= differs, a listed cell is not a free AA, or any other molecule has a w=.
"""
import gzip, os, struct, sys
sys.argv, A = sys.argv[:1], sys.argv[1:]
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "check_b2b.py")).read().replace("\nmain()\n", "\n")
exec(compile(src, "check_b2b.py", "exec"))

def mols(p):
    L = gzip.open(p, "rt").read().split("\n")
    i = next(k for k, l in enumerate(L) if l.startswith("MOLS "))
    n = int(L[i].split()[1])
    return {(int(q[1]), int(q[2])): q for q in (l.split() for l in L[i + 1:i + 1 + n])}

orig, ko = mols(A[0]), mols(A[1])
cells = {}
for f, kind in ((A[2], "keep"), (A[3], 0.3), (A[4], 3.0)):
    for l in open(f):
        if l.strip():
            cells[tuple(map(int, l.split()))] = kind
cf = {}
for l in open(A[5]):
    p = l.split()
    if len(p) >= 2 and not l.startswith(("%", "#")):
        cf.setdefault(p[0], p[1])
tab = spec_table(float(cf["V_DECAY_CHEM"]), int(float(cf.get("V_DECAY_CHEM_SEED", 1))))
f32hex = lambda x: "%08x" % struct.unpack("<I", struct.pack("<f", x))[0]
bad = 0
for cell, kind in sorted(cells.items()):
    if kind == "keep":
        s = orig[cell][4].split(".")[0]
        w = sum(tab[ch] for ch in s.encode()) / len(s) if s else 1.0
    else:
        w = kind
    exp = f32hex(w)
    q = ko.get(cell)
    got = next((t[2:] for t in q if t.startswith("w=")), None) if q else None
    if q is None or q[4] != "AA" or q[5] != "F" or got != exp:
        bad += 1
        if bad <= 3:
            print(f"cell {cell}: expected AA F w={exp}, knockout has {' '.join(q[3:6]) if q else None} w={got}", file=sys.stderr)
    else:
        print(f"{q[0]} {exp}")
others = sum(1 for cell, q in ko.items() if cell not in cells and any(t.startswith("w=") for t in q))
if others:
    bad += 1
    print(f"{others} other molecules have a w=", file=sys.stderr)
nk = sum(1 for k in cells.values() if k == "keep")
print(f"{len(cells)} fillers ({nk} keep, {len(cells) - nk} fixed 0.3 / 3.0): {'all overrides as expected' if not bad else f'{bad} MISMATCHES'}", file=sys.stderr)
sys.exit(1 if bad else 0)
