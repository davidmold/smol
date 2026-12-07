import gzip, sys
def ck(p):
    L = gzip.open(p, "rt").read().split("\n")
    i = next(k for k, l in enumerate(L) if l.startswith("MOLS "))
    n = int(L[i].split()[1])
    head = [l for l in L[:i] if not l.startswith(("SLOTS", "FREE", "NEXTSPECIES"))]
    m = {(int(q[1]), int(q[2])): q for q in (l.split() for l in L[i + 1:i + 1 + n])}
    return head, m
h0, m0 = ck(sys.argv[1]); h1, m1 = ck(sys.argv[2])
cells = {tuple(map(int, l.split())) for l in open(sys.argv[3]) if l.strip()}
ok = h0 == h1 and set(m0) == set(m1)
slot0 = {q[0]: c for c, q in m0.items()}
freed = changed = 0
for c, q in m0.items():
    p = m1[c]
    if c in cells:
        ok &= p[4] == "AA" and p[5] == "F"
        continue
    if p == q:
        continue
    partner = slot0.get(q[6]) if len(q) > 6 and q[5] in "AP" else None
    if partner in cells and p[5] == "F" and p[:3] == q[:3] and p[4] == q[4]:
        freed += 1
    else:
        changed += 1
ok &= changed == 0
for c, q in m0.items():
    if c not in cells and len(q) > 6 and q[5] in "AP" and slot0.get(q[6]) in cells and m1[c][5] != "F":
        ok = False
print(f"filler check: {'PASS' if ok else 'FAIL'}: {len(cells)} cells -> AA free, {freed} partners freed, {changed} other molecules changed; molecules {len(m0)} -> {len(m1)}; header unchanged {h0 == h1}")
