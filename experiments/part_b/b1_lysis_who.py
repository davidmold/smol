#!/usr/bin/env python3
"""b1_lysis_who.py REPLAYDIR -> who dissolves whom, from a b1_lysis_replay.sh replay (lysis.tsv).

Victims (the cut species, as at the bind) are classed by a self-reaction probe as in the census
(F3 processive, F0 copier, NS non-self-copier), with non-self-copiers split by length into
fragments (< 10 symbols) and longer non-copiers. Reports, for dissolved symbols: the share by
victim class, the share where the eater dissolved its own species (kin), and the top eaters with
what they eat. Eaters are also classed, so a 'predator' (eats copiers) can be told from a
'scavenger' (eats fragments and other non-copiers)."""
import sys, os, gzip, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import b1_census as C

d = sys.argv[1]
eat = collections.Counter(); pair = collections.Counter(); released = 0; events = 0
with open(os.path.join(d, "lysis.tsv")) as f:
    next(f)
    for l in f:
        st, se, sc, cut, lb, dis = l.split()
        if dis == "1":
            eat[int(se)] += int(cut); pair[(int(se), int(sc))] += int(cut); events += 1
        else:
            released += 1
ids = {s for p in pair for s in p}
seqs = C.species_seqs(d, ids)
cls = C.probe(sorted(set(seqs.values())), True)
def kind(s):
    q = seqs.get(s)
    if q is None: return "unknown"
    c = cls[q]
    if c in ("F0", "F3"): return "copier" if c == "F0" else "processive"
    return "fragment (<10)" if len(q) < 10 else "non-copier (>=10)"
tot = sum(pair.values())
by = collections.Counter(); kin = 0
for (se, sc), n in pair.items():
    by[kind(sc)] += n
    if se == sc: kin += n
print(f"{d}: {events} dissolving cuts, {tot} symbols dissolved; {released} partner cuts released as products")
print("dissolved symbols by victim class: " + ", ".join(f"{k} {v / tot:.2f}" for k, v in by.most_common()))
print(f"eater dissolved its own species: {kin / tot:.2f}")
def ed(a, b):
    prev = list(range(len(b) + 1))
    for i in range(1, len(a) + 1):
        cur = [i] + [0] * len(b)
        for j in range(1, len(b) + 1):
            cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (a[i - 1] != b[j - 1]))
        prev = cur
    return prev[-1]
vic_tot = collections.Counter()
for (se, sc), n in pair.items():
    vic_tot[sc] += n
print("top victims (symbols dissolved, class, sequence):")
for sc, n in vic_tot.most_common(6):
    print(f"  {n:>9} {kind(sc):<18} {seqs.get(sc, '?')}")
# relatedness: edit distance between eater and victim, normalised by the longer length
rel = collections.Counter()
for (se, sc), n in pair.items():
    a, b = seqs.get(se), seqs.get(sc)
    if a and b:
        x = ed(a, b) / max(len(a), len(b))
        rel["same species" if se == sc else "close relative (<0.3)" if x < 0.3 else "distant (>=0.3)"] += n
print("eater-victim relatedness (share of dissolved symbols): " + ", ".join(f"{k} {v / tot:.2f}" for k, v in rel.most_common()))
print("top eaters (symbols dissolved, eater class, eater sequence) and what they eat:")
for se, n in eat.most_common(8):
    vic = collections.Counter()
    for (a, b), m in pair.items():
        if a == se: vic[kind(b)] += m
    print(f"  {n:>9} {kind(se):<18} {seqs.get(se, '?')}")
    print("            eats: " + ", ".join(f"{k} {v / n:.2f}" for k, v in vic.most_common()))
