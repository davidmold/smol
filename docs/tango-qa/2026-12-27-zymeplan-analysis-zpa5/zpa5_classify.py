#!/usr/bin/env python3
"""ZPA Step 5 (Susan Stepney, 27 Dec 2026; exploratory). Classify in vivo reactions by in vitro action signature.

Input: data/zpa5/FD_triples.tsv and FD_species.tsv (zpa5_aida.py). For founder FD, every distinct (side 1, side 0)
species pair of a run whose triples total >= NMIN products is run once in vitro (smol-react --pointers 2222, mutation
off, binding forced, seed 1; zpa1_explore.run), for each initiation in which side 1 executes on side 0. Each such
reaction gets its action signature (zpa5_signature.py). Each in vivo triple is then given the signature of the
initiation whose in vitro outcome contains its product (both, if both do and agree); "unmatched" when neither
initiation makes it in vitro (a mutant product or another seed's branch), "no reaction" when side 1 never executes on
side 0 in vitro.
Writes data/zpa5/FD_pairsig.tsv (run, side1, side0, initiator, signature, P(bind)) and data/zpa5/FD_triplesig.tsv
(run, side1, side0, product, n, signature).   Usage: zpa5_classify.py FD [NMIN [SAMPLE]]   (ends with "done")
With SAMPLE, only a uniform random sample (seed 1) of SAMPLE of the run pairs with >= NMIN products is classified:
product-weighted shares over the sample estimate those over all such pairs (a ratio estimator).
"""
import csv, os, sys
from collections import defaultdict
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zpa1_explore as E  # noqa: E402
import srl  # noqa: E402
import srl2_decompile as SDc  # noqa: E402
import zpa5_signature as G  # noqa: E402

D = os.path.join(HERE, "data", "zpa5")


def job(arg):
    A, B = arg
    try:
        res = E.run(A, B, 1)
    except Exception as ex:                        # smol-react failure or timeout
        return arg, {"?": ("error " + type(ex).__name__, 0.0, ())}
    out = {}
    for ini, (b, al) in res.items():
        bind, _ = SDc.site(*al)
        try:
            acts, _ = srl.trace_actions(A, B, b["rows"], bind[1], bind[0])
            sg = G.signature(A, B, acts, bind)
        except Exception as ex:
            sg = "trace error " + type(ex).__name__
        prods = tuple(x for x in b["prods"] if x)           # released products only
        out[ini] = (sg, b["p"], prods)
    return arg, out


if __name__ == "__main__":
    fd = sys.argv[1]
    nmin = int(sys.argv[2]) if len(sys.argv) > 2 else 20
    seq = {}
    for r in csv.DictReader(open(os.path.join(D, f"{fd}_species.tsv")), delimiter="\t"):
        seq[(r["run"], r["id"])] = r["seq"]
    tri = list(csv.DictReader(open(os.path.join(D, f"{fd}_triples.tsv")), delimiter="\t"))
    tot = defaultdict(int)
    for t in tri:
        tot[(t["run"], t["side1"], t["side0"])] += int(t["n"])
    pairs = [k for k, v in tot.items() if v >= nmin]
    if len(sys.argv) > 3:
        import random
        random.Random(1).shuffle(pairs)
        pairs = sorted(pairs[:int(sys.argv[3])])
    uniq = sorted({(seq[(r, a)], seq[(r, b)]) for r, a, b in pairs})
    print(f"{fd}: {len(tri)} triples, {len(pairs)} run pairs classified (>= {nmin} products"
          f"{', sampled' if len(sys.argv) > 3 else ''}; {sum(tot[k] for k in pairs) / sum(tot.values()):.1%} of triple "
          f"products), {len(uniq)} distinct sequence pairs",
          flush=True)
    res = {}
    with Pool(11) as pool:
        for i, (arg, out) in enumerate(pool.imap_unordered(job, uniq, chunksize=8)):
            res[arg] = out
            if (i + 1) % 2000 == 0:
                print(f"  {i + 1}/{len(uniq)}", flush=True)
    with open(os.path.join(D, f"{fd}_pairsig.tsv"), "w") as f:
        f.write("run\tside1\tside0\tinitiator\tsignature\tp_bind\n")
        for r, a, b in pairs:
            out = res[(seq[(r, a)], seq[(r, b)])]
            if not out:
                f.write(f"{r}\t{a}\t{b}\t-\tno reaction\t0\n")
            for ini, (sg, p, _) in sorted(out.items()):
                f.write(f"{r}\t{a}\t{b}\t{ini}\t{sg}\t{p:.3f}\n")
    keep = set(pairs)
    with open(os.path.join(D, f"{fd}_triplesig.tsv"), "w") as f:
        f.write("run\tside1\tside0\tproduct\tn\tsignature\n")
        for t in tri:
            k = (t["run"], t["side1"], t["side0"])
            if k not in keep:
                continue
            out = res[(seq[(k[0], k[1])], seq[(k[0], k[2])])]
            P = seq[(k[0], t["product"])]
            sgs = sorted({sg for sg, _, prods in out.values() if P in prods})
            lab = ("no reaction" if not out else " | ".join(sgs) if sgs else "unmatched")
            f.write(f"{t['run']}\t{t['side1']}\t{t['side0']}\t{t['product']}\t{t['n']}\t{lab}\n")
    print("done")
