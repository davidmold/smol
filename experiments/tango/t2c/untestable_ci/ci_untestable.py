"""95% block-bootstrap intervals for the confirmatory tests the frozen run marked "not testable".

Added 18 Dec 2026, after the frozen analysis. Amendment 2 says intervals are always reported, but
t2_confirm.py returns before computing an interval when an arm has < 10 survivors. This script
imports the frozen t2_confirm.py unchanged and runs exactly the interval code t_surv would have run
past that gate (same blocks, same redraw rule, NBOOT, default_rng(SEED)). Decisions are unchanged:
these tests still enter Holm with p = 1.

usage: python3 ci_untestable.py ../results    (reads worlds.tsv and tests.tsv there)
"""
import collections, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
import types
import numpy as np
# families.py (aida ~/stringmol) is only needed by the extract step; the interval code never calls it
sys.modules.setdefault("families", types.SimpleNamespace(cluster=None))
import t2_confirm as T

out = sys.argv[1]
W = T.load(out)
untestable = [l.split("\t")[0] for l in open(os.path.join(out, "tests.tsv")) if "not testable" in l]
spec = {tid: (f, A, B, ep) for tid, kind, f, A, B, ep in T.TESTS if kind == "surv"}
print("id\tn\teffect\tci_lo\tci_hi")
for tid in untestable:
    f, A, B, ep = spec[tid]
    Bk = T.blocks(W, f)
    def groups(ks):
        g = collections.defaultdict(lambda: ([], []))
        for k in ks:
            for c, r in Bk[k].items():
                if r["alive"] and r[ep] is not None and (c in A or c in B):
                    g[k[0]][0 if c in A else 1].append(r[ep])
        return g
    keys = sorted(Bk); g = groups(keys)
    nA = sum(len(a) for a, _ in g.values()); nB = sum(len(b) for _, b in g.values())
    had = {L for L, (a, b) in g.items() if len(a) and len(b)}
    byL = collections.defaultdict(list)
    for k in keys:
        byL[k[0]].append(k)
    def bstat(ks):
        gg = groups(ks)
        if any(not (len(gg[L][0]) and len(gg[L][1])) for L in had):
            return None
        return T.surv_stat(gg)
    ci = T.boot_ci(byL, bstat, np.random.default_rng(T.SEED))
    lo, hi = ("", "") if ci is None else (f"{ci[0]:.4f}", f"{ci[1]:.4f}")
    print(f"{tid}\tA {nA}, B {nB}\t{T.surv_stat(g):.4f}\t{lo}\t{hi}", flush=True)
print("done")
