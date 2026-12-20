"""Per world: exact copies and dominant reactions in a few windows, from copies.tsv (placed). pi1_nv/worlds.py with ROOT from the environment (P16/S16, 20 Dec 2026)."""
import gzip, sys, collections, os
ROOT = os.path.expanduser(os.environ.get('ROOT', '~/gpuruns/tango/t2b2_pi1'))
WINS = [(0, 1000), (1000, 10000), (90000, 100000), (990000, 1000000), (1990000, 2000000)]
NTOP = int(os.environ.get('NTOP', '4'))
for w in sys.argv[1:]:
    d = os.path.join(ROOT, w)
    seq = {}
    for l in gzip.open(os.path.join(d, 'species.tsv.gz'), 'rt'):
        f = l.rstrip('\n').split('\t')
        if len(f) >= 5 and f[0].isdigit():
            seq[int(f[0])] = f[4]
    C = {k: collections.Counter() for k in WINS}
    for l in gzip.open(os.path.join(d, 'copies.tsv.gz'), 'rt'):
        f = l.split('\t')
        s = int(f[0])
        if s > 2000000: break
        k = int(f[6])
        if k <= 0: continue
        for a, b in WINS:
            if a < s <= b:
                C[(a, b)][(int(f[1]), int(f[2]), int(f[3]))] += k
    pop = {}
    for l in gzip.open(os.path.join(d, 'popdy001.dat.gz'), 'rt'):
        t, sp, n = l.split(',')
        if int(t) in (1000, 10000, 100000, 1000000, 2000000):
            pop.setdefault(int(t), collections.Counter())[int(sp)] += int(n)
    print(f'## {w}')
    for (a, b), cn in C.items():
        tot = sum(cn.values()); ex = sum(v for (x, y, p), v in cn.items() if p in (x, y))
        P = pop.get(b, {}); N = sum(P.values())
        top = ', '.join(f'{sp}(len {len(seq[sp])}) {n}' for sp, n in P.most_common(3))
        print(f'  ({a},{b}] pop {N}: {top}')
        print(f'    placed {tot}, exact {ex} ({ex/tot:.2f})' if tot else '    placed 0')
        for (x, y, p), v in cn.most_common(NTOP):
            kind = 'self-pair' if x == y and p == x else ('act copied' if p == x else ('pas copied' if p == y else 'other'))
            print(f'    {x}(len {len(seq[x])}) x {y}(len {len(seq[y])}) -> {p}(len {len(seq[p])}) {v}  [{kind}]')
    tops = set()
    for (a, b), cn in C.items():
        for (x, y, p), v in cn.most_common(2): tops |= {x, y, p}
    for sp in sorted(tops): print(f'    seq {sp}: {seq[sp]}')
