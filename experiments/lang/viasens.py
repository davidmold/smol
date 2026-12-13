#!/usr/bin/env python3
"""Sensitivity of the replicator/no-replicator split for the exact-copying "collapsed" worlds:
the top late species (late A_w molecules summed over windows n-5..n-1, as in lang_readouts ab) and
the next two, each reacted with itself (smol-react --self, mutation off) under 10 seeds. A pass is
the viability rule per reaction: ends normally, >= 1 exact copy, and >= 3 exact molecules out
(products + surviving reactants). Viable here = >= 8 of 10 (the 15-of-20 rule's 75%).
    viasens.py CODE:WORLD ...   (ends with "done")"""
import sys, os, re, subprocess, tempfile, collections
sys.path.insert(0, os.path.expanduser("~/smol-lang/tools"))
import lang_readouts as lr


class All:
    def __contains__(self, x):
        return True


G = os.path.expanduser("~/gpuruns/lang/l2r3/gen"); L2 = os.path.expanduser("~/gpuruns/lang/l2")
EXE = os.path.expanduser("~/smol-lang/target/release/smol-react")
print("lang\tworld\trank\tspecies\tshare_late\tlen\tpasses_of_10\tviable\tseq", flush=True)
for arg in sys.argv[1:]:
    c, k = arg.split(":")
    W = lr.read_windows(f"{G}/{c}/windows.tsv"); b = W[k][1]; n = len(b) - 1; d = f"{L2}/{c}/{k}"
    A, _, _ = lr.abundant_sets(d, b, seq=All())
    summed = collections.Counter()
    for w in range(n - 5, n):
        summed.update(A[w])
    tot = sum(summed.values())
    top = [s for s, _ in summed.most_common(3)]
    seq = {}
    for l in lr.op(d, "species.tsv"):
        f = l.rstrip("\n").split("\t")
        if int(f[0]) in top:
            seq[int(f[0])] = f[4]
    for rank, s in enumerate(top, 1):
        q = seq[s]; passes = 0
        with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as fh:
            fh.write(f"R x {q}\n"); pf = fh.name
        for sd in range(1, 11):
            out = subprocess.run([EXE, pf, "20000", "--lang", c, "--self", "--final", "--seed", str(sd)],
                                 capture_output=True, text=True, check=True).stdout
            ended = "unbound normally" in out
            exact = sum(1 for m in re.finditer(r"-> product \S+\s+(\S+)", out) if m.group(1) == q)
            fm = re.search(r"final act=(\S+) pas=(\S+)", out)
            gain = exact + (fm is not None and fm.group(1) == q) + (fm is not None and fm.group(2) == q)
            passes += ended and exact > 0 and gain >= 3
        os.unlink(pf)
        print(f"{c}\t{k}\t{rank}\ts{s}\t{summed[s] / tot:.3f}\t{len(q)}\t{passes}\t{int(passes >= 8)}\t{q}", flush=True)
print("done", flush=True)
