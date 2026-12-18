"""P16 I2R0W2F2 confirmatory survivors: measured executor vs the batch-2 rule (18 Dec 2026, exploratory).

Batches 1-2 have no exec.tsv; their copier rule (net_family.copier_of) credits every copy under a
toggleable I to the active, and an exact copy is a product equal to either reactant. The 13 confirmatory
P16 I2R0W2F2 survivors have exec.tsv, so both can be computed on the same reactions.

Windows: the three C3 points (10k steps ending 1.5M, 1.75M, 2M), copies of abundant species at each point
(>= 1% and >= 20 molecules), pooled. Uses the frozen net_family.py / families.py unchanged.
  measured: net_family.copy_rows with exec.tsv (copier = molecule on I's strand, None if I mixed or no
            copy instruction; exact = product equals the molecule on R's strand)
  rule:     copier = the active; exact = product equals either reactant
Per world: exact copies by I code (all, and those whose active carries ^A), same-species share of exact
copies with a copier, cross-family share (net_family's cross_exact, pooled), points with a family cycle.
Also writes, per world, the 15 most-copied (active, passive) pairs whose active carries ^A or whose copies
had I off the active (p, m or -), for in-vitro tracing; and (offactive_pairs.tsv) the pairs with I off the
active, most such copies first, until they cover 80% of the world's off-active exact copies (at most 60).

usage: p16exec.py FROZEN_SCRIPTS_DIR OUTDIR WORLDDIR...
"""
import collections, json, os, sys
sys.path.insert(0, sys.argv[1])
import net_family as N  # noqa: E402

out = sys.argv[2]; dirs = sys.argv[3:]
PTS = N.TIMES; WIN = N.WIN
pairs_out = open(os.path.join(out, "acarry_pairs.tsv"), "w")
off_out = open(os.path.join(out, "offactive_pairs.tsv"), "w")
off_out.write("world\tact_carries_A\tact_seq\tpas_seq\texact_I_a\texact_I_p\texact_I_m\texact_I_-\n")
pairs_out.write("world\tact_carries_A\tact_seq\tpas_seq\texact_I_a\texact_I_p\texact_I_m\texact_I_-\n")
res = []
for d in dirs:
    w = os.path.basename(d.rstrip("/"))
    pop = {t: {} for t in PTS}
    for l in N.op(d, "popdy001.dat"):
        p = l.split(",")
        if len(p) >= 3 and int(p[0]) in pop:
            pop[int(p[0])][int(p[1])] = int(p[2])
    ab = {}
    for t, sp in pop.items():
        n = sum(sp.values()); lim = max(20, 0.01 * n)
        ab[t] = {s: c for s, c in sp.items() if c >= lim}
    rows = list(N.copy_rows(d, "2", min(PTS) - WIN, max(PTS)))
    need = set().union(*ab.values()) | {r[1] for r in rows} | {r[2] for r in rows}
    seq = {}
    for l in N.op(d, "species.tsv"):
        f = l.rstrip("\n").split("\t")
        if len(f) >= 5 and f[0].isdigit() and int(f[0]) in need:
            seq[int(f[0])] = f[4]
    carries = lambda s: "^A" in seq.get(s, "")
    icode = collections.Counter(); icode_A = collections.Counter(); allA = 0; allc = 0
    exm = {t: collections.Counter() for t in PTS}; exr = {t: collections.Counter() for t in PTS}
    disagree = 0; pairsA = collections.defaultdict(collections.Counter)
    for s, a, pz, x, k, c, exact, code in rows:
        for t in PTS:
            if not (t - WIN < s <= t and x in ab[t]):
                continue
            allc += k
            if carries(a):
                allA += k
            I = code[0]
            if exact:
                icode[I] += k
                if carries(a):
                    icode_A[I] += k
                if carries(a) or I != "a":
                    pairsA[(a, pz)][I] += k
                if c is not None:
                    exm[t][(c, x)] += k
                    if c != a:
                        disagree += k
            if x == a or x == pz:
                exr[t][(a, x)] += k
    def meas(ex):
        tot = sf = cr = exa = 0; cyc = 0
        for t in PTS:
            A = ab[t]
            if not A:
                continue
            F = N.cluster(sorted(A), seq, N.THRESH)
            g = N.fam_graph(A, F, ex[t])
            cyc += g["cycle"]; cr += g["cross"]; exa += g["exa"]
            for (a, x), k in ex[t].items():
                tot += k; sf += k if a == x else 0
        return dict(self=sf / tot if tot else None, cross=cr / exa if exa else None, cycle_points=cyc, copies=tot)
    m, r = meas(exm), meas(exr)
    res.append(dict(world=w, exact_by_I=dict(icode), exact_by_I_acarry=dict(icode_A),
                    placed_abundant=allc, placed_abundant_acarry=allA, copier_differs=disagree, measured=m, rule=r))
    for (a, pz), cnt in sorted(pairsA.items(), key=lambda kv: -sum(kv[1].values()))[:15]:
        pairs_out.write(f"{w}\t{int(carries(a))}\t{seq.get(a, '')}\t{seq.get(pz, '')}\t" + "\t".join(str(cnt.get(i, 0)) for i in "apm-") + "\n")
    offp = sorted(((k, c) for k, c in pairsA.items() if c["p"] + c["m"] + c["-"]), key=lambda kv: -(kv[1]["p"] + kv[1]["m"] + kv[1]["-"]))
    offtot = sum(c["p"] + c["m"] + c["-"] for _, c in offp); acc = 0
    for (a, pz), cnt in offp[:60]:
        if offtot and acc >= 0.8 * offtot:
            break
        acc += cnt["p"] + cnt["m"] + cnt["-"]
        off_out.write(f"{w}\t{int(carries(a))}\t{seq.get(a, '')}\t{seq.get(pz, '')}\t" + "\t".join(str(cnt.get(i, 0)) for i in "apm-") + "\n")
    print(w, json.dumps(res[-1]), flush=True)
json.dump(res, open(os.path.join(out, "p16exec.json"), "w"), indent=1)
print("done", flush=True)
