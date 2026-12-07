#!/usr/bin/env python3
"""G4 analysis (docs/b2b_durability.md section 3): per arm (OUT/vd<V_DECAY>/t<table>/<cpl|dec>/w0..9):
w_seed per table (decay_weights.tsv), w_v over time (vesicles.tsv w_mean, w_p10, w_p90 at 100k,
250k, 500k: means over the living worlds), deaths per occupied vesicle-step against V_DECAY, and
the median steps between a vesicle's divisions over 400k-500k from divlog.tsv.gz (B2a V5's
definition: an interval starts when a slot receives a daughter, A staying or B placed, and ends at
that vesicle's next division; a death or an overwrite ends it uncounted; intervals already
running at 400k are not counted)."""
import gzip, os, sys
from collections import defaultdict

def alive(w):
    return not any(l.startswith("EXTINCT") for l in open(os.path.join(w, "log.txt")))

def vrows(w):
    L = [l.rstrip("\n").split("\t") for l in open(os.path.join(w, "vesicles.tsv"))]
    h = L[0]
    return {int(r[0]): dict(zip(h, r)) for r in L[1:]}

def intervals(w, lo, hi):
    start, out = {}, []
    with gzip.open(os.path.join(w, "divlog.tsv.gz"), "rt") as f:
        for l in f:
            p = l.split()
            t = int(p[0])
            if t > hi:
                break
            if p[1] == "D":
                start.pop(int(p[2]), None)
                continue
            v, u = int(p[3]), int(p[4])
            if t > lo and v in start:
                out.append(t - start[v])
            if t > lo:
                start[v] = t
                if u >= 0:
                    start[u] = t
            elif u >= 0:
                start.pop(u, None)
    return out

def main():
    O = sys.argv[1]
    for vd in sorted(x for x in os.listdir(O) if x.startswith("vd")):
        for t in sorted(os.listdir(os.path.join(O, vd))):
            for a in ("cpl", "dec"):
                d = os.path.join(O, vd, t, a)
                if not os.path.isdir(d):
                    continue
                ws = [os.path.join(d, f"w{k}") for k in range(10)]
                live = [w for w in ws if alive(w)]
                wseed = next(l.split("\t")[1].strip() for l in open(os.path.join(ws[0], "decay_weights.tsv")) if l.startswith("# w_seed"))
                print(f"{vd} {t} {a}: {len(live)}/10 alive at 500k; w_seed {float(wseed):.4f}")
                for step in (100000, 250000, 500000):
                    rs = [vrows(w).get(step) for w in live]
                    rs = [r for r in rs if r]
                    if rs:
                        m = lambda k: sum(float(r[k]) for r in rs) / len(rs)
                        print(f"   {step // 1000}k: w_v mean {m('w_mean'):.4f} (p10 {m('w_p10'):.4f}, p90 {m('w_p90'):.4f}); w_mean / w_seed {m('w_mean') / float(wseed):.3f}; occupied {m('occupied'):.0f}")
                occ = dsum = 0
                for w in live:
                    for s, r in vrows(w).items():
                        if 400000 < s <= 500000:
                            occ += int(r["occupied"]) * 1000; dsum += int(r["deaths"])
                iv = sorted(x for w in live for x in intervals(w, 400000, 500000))
                med = iv[len(iv) // 2] if iv else None
                print(f"   400k-500k: deaths per occupied vesicle-step {dsum / max(occ, 1):.6f} (V_DECAY {vd[2:]}); median division interval {med} steps ({len(iv)} intervals)")

main()
