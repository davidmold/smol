#!/usr/bin/env python3
"""Per-world table from classify_out.txt (markdown), with the arena check: for each in-vitro class,
the executors' exact copies with a different-species partner that equal the passive vs the active.

    summary.py classify_out.txt
"""
import collections, re, sys

W = []; ex = collections.defaultdict(list); cur = None
for l in open(sys.argv[1]):
    if l.startswith("== "):
        cur = l.split()[1].rstrip(":")
    m = re.match(r"\s+\d+ \S+ k=(\d+) .* self: (\S+) .*arena diff-partner pas/act (\d+)/(\d+)", l)
    if m:
        c = m.group(2).split("(")[0]
        ex[cur].append((int(m.group(1)), c, int(m.group(3)), int(m.group(4))))
    if l.startswith("WORLD\t"):
        W.append(l.rstrip("\n").split("\t")[1:])

print("| world | executors | cover | I mixed/none | partner-copiers | self-copiers | cut releases | arena diff-partner: = passive / = active | call |")
print("|---|---|---|---|---|---|---|---|---|")
calls = collections.Counter(); agree = collections.defaultdict(lambda: [0, 0])
for w, n, cov, nx, pas, act, cut, none, pp, call in W:
    ap = sum(e[2] for e in ex[w]); aa = sum(e[3] for e in ex[w])
    for k, c, p, a in ex[w]:
        agree[c][0] += p; agree[c][1] += a
    calls[call] += 1
    print(f"| {w.replace('I2R2W2F2_', '').replace('_', ' ')} | {n} | {cov} | {nx} | {pas} | {act} | {cut} | {ap} / {aa} | {call} |")
print()
print("calls:", dict(calls))
print("arena check by in-vitro class (diff-partner copies equal to passive / active):",
      {c: f"{p}/{a}" for c, (p, a) in agree.items()})
