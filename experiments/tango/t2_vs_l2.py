#!/usr/bin/env python3
"""T2 R0 networks against L2's network worlds: copy-network shape, novelty and (if net_track.py
has run) how the networks formed.

    [REGIME=regime2/gen] t2_vs_l2.py T2AN_DIR L2_DIR L2FAM_PREFIX[,PREFIX..] [TRACK_PREFIX[,PREFIX..]] > report.txt

T2AN_DIR/alive_worlds.tsv (t2_analysis.py run; duplicates excluded), L2_DIR/regime/*.tsv and
L2_DIR/l2r3/gen/<lang>/ab/ab.tsv (L2's classify.py and novelty tables; same definitions and null
settings as T2's), TRACK_PREFIX.worlds.tsv from net_track.py (labels cond:regime:world, L2 ones
L2_<lang>:network:<world>).
L2FAM_PREFIX.worlds.tsv: net_family.py on L2's network worlds (T2's family measures are the fam_*
columns of alive_worlds.tsv, computed by the same net_family.family_net).
Groups: T2 R0 networks (R digit 0, regime network), all T2 R0 survivors, T2 control (2222), L2
networks (L2's own regime call, by its classify.py: top species not viable).
"""
import collections
import csv
import glob
import os
import statistics as st
import sys

from scipy.stats import mannwhitneyu, fisher_exact


def num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def rd(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def q(xs):
    xs = sorted(x for x in xs if x is not None)
    if not xs:
        return "-"
    k = lambda p: xs[min(len(xs) - 1, int(p * len(xs)))]
    return f"{st.median(xs):.3g} [{k(0.25):.3g}, {k(0.75):.3g}] n={len(xs)}"


def mw(a, b):
    a = [x for x in a if x is not None]; b = [x for x in b if x is not None]
    if len(a) < 3 or len(b) < 3:
        return "-"
    return f"{mannwhitneyu(a, b).pvalue:.2g}"


def main():
    t2, l2 = sys.argv[1], sys.argv[2]
    fam = {}
    for pre in sys.argv[3].split(","):          # several net_family outputs may be merged
        for r in rd(pre + ".worlds.tsv"):
            lang, _, w = r["label"].split(":")
            fam[(lang[3:], w)] = r
    # L2's regime: REGIME env names the regime directory (default regime/: L2's classify.py,
    # top-species rule; regime2/gen: the viable-share rule, as T2, reclass.py 14 Dec 2026)
    RG = os.environ.get("REGIME", "regime")
    new = {}
    for p in glob.glob(os.path.join(l2, RG, "*.tsv")):
        for r in rd(p):
            new[(r["lang"], r["world"])] = r["regime"]
    track = sys.argv[4] if len(sys.argv) > 4 else None
    G = collections.OrderedDict((k, []) for k in ("T2 R0 network", "T2 R0 all", "T2 control", "L2 network"))
    FK = ("families", "recip_fam", "scc_fam", "scc_species", "scc_mol_share", "exact_share", "cross_exact")
    for r in rd(os.path.join(t2, "alive_worlds.tsv")):
        if r["dup"]:
            continue
        c = r["cond"]
        row = dict(world=r["world"], cond=c, regime=r["regime"], abundant=num(r["abundant"]), cross=num(r["cross_share"]),
                   self=num(r["selfcopy_share"]), a_all=num(r["a_all"]), a_diff=num(r["a_diff"]),
                   exact=num(r["exact_share"]), **{k: num(r["fam_" + k]) for k in FK})
        if c[3] == "0":
            G["T2 R0 all"].append(row)
            if r["regime"] == "network":
                G["T2 R0 network"].append(row)
        elif c == "I2R2W2F2":
            G["T2 control"].append(row)
    ab = {}
    for p in glob.glob(os.path.join(l2, "l2r3/gen/*/ab/ab.tsv")):
        lang = p.split("/")[-3]
        for r in rd(p):
            ab[(lang, r["world"])] = r
    for p in sorted(glob.glob(os.path.join(l2, "regime/*.tsv"))):
        for r in rd(p):
            if new.get((r["lang"], r["world"]), r["regime"]) != "network":
                continue
            a = ab.get((r["lang"], r["world"]), {})
            fm = fam.get((r["lang"], r["world"]), {})
            G["L2 network"].append(dict(world=f"{r['lang']}/{r['world']}", cond="L2_" + r["lang"], regime="network",
                                        **{k: num(fm.get(k)) for k in FK}, abundant=num(r["abundant"]),
                                        cross=num(r["cross"]), self=num(r["self"]), a_all=num(a.get("a_all")),
                                        a_diff=num(a.get("a_all_diff")), exact=num(r["exact_share"])))
    keys = [("families (abundant)", "families"), ("recip. family pairs", "recip_fam"), ("largest cycle: families", "scc_fam"),
            ("  its species", "scc_species"), ("  its molecule share", "scc_mol_share"),
            ("exact share of copies", "exact_share"), ("cross-fam exact copies", "cross_exact"), ("abundant species", "abundant"),
            ("cross-family copying", "cross"), ("self-copying", "self"), ("exact-copy share", "exact"),
            ("novelty a_all", "a_all"), ("a_all - null", "a_diff")]
    print("== Copy networks by family (net_family.py: exact copies only, families at 0.25, three single time points spanning")
    print("   the late window -- T2 1.5M/1.75M/2M; L2 its own late window at matched generations, b[n-5]/mid/b[n], copy window")
    print("   scaled to 2% of it -- median over the three) and novelty: median [IQR] n; p = Mann-Whitney, T2 R0 networks vs L2 networks\n")
    print(f"{'measure':24s}" + "".join(f"{g:>34s}" for g in G) + f"{'p R0 vs L2':>12s}")
    for lab, k in keys:
        print(f"{lab:24s}" + "".join(f"{q([r[k] for r in G[g]]):>34s}" for g in G)
              + f"{mw([r[k] for r in G['T2 R0 network']], [r[k] for r in G['L2 network']]):>12s}")
    print("\nper L2 language (network worlds):")
    by = collections.defaultdict(list)
    for r in G["L2 network"]:
        by[r["cond"]].append(r)
    for c in sorted(by):
        rs = by[c]
        print(f"  {c}: n={len(rs)} cycle families {st.median([r['scc_fam'] for r in rs if r['scc_fam'] is not None] or [0]):.0f} recip {st.median([r['recip_fam'] for r in rs if r['recip_fam'] is not None] or [0]):.0f}"
              f" a_all {st.median([r['a_all'] for r in rs if r['a_all'] is not None] or [0]):.0f}")
    print("per T2 R0 condition (network worlds):")
    by = collections.defaultdict(list)
    for r in G["T2 R0 network"]:
        by[r["cond"]].append(r)
    for c in sorted(by):
        rs = by[c]
        print(f"  {c}: n={len(rs)} cycle families {st.median([r['scc_fam'] for r in rs if r['scc_fam'] is not None] or [0]):.0f} recip {st.median([r['recip_fam'] for r in rs if r['recip_fam'] is not None] or [0]):.0f}"
              f" a_all {st.median([r['a_all'] for r in rs if r['a_all'] is not None] or [0]):.0f}")

    print(f"\nL2 regime source: {RG}/ ({len(G['L2 network'])} network worlds)")
    if not track or not os.path.exists(track.split(",")[0] + ".worlds.tsv"):
        return
    T = {}
    for pre in track.split(","):
        for r in rd(pre + ".worlds.tsv"):
            c, reg, w = r["label"].split(":", 2)
            T[(c, w)] = r
    print("\n== Formation (net_track.py, 50k bins; rules in its docstring)\n")
    for g in G:
        rs = []
        for r in G[g]:
            key = (r["cond"], r["world"].split("/")[-1]) if g == "L2 network" else (r["cond"], r["world"])
            if key in T:
                rs.append(T[key])
        if not rs:
            continue
        order = collections.Counter(r["order"] for r in rs)
        on = [num(r["onset"]) for r in rs]
        gap = [num(r["cross_up"]) - num(r["self_gone"]) for r in rs if num(r["cross_up"]) is not None and num(r["self_gone"]) is not None]
        print(f"{g}: n={len(rs)}  onset found {sum(x is not None for x in on)}  onset {q(on)}")
        print(f"    order: " + ", ".join(f"{k} {v}" for k, v in order.most_common()))
        print(f"    cross_up - self_gone (steps): {q(gap)}")
        print(f"    self share in the 4 bins before cross_up: {q([num(r['self_before']) for r in rs])}")
        print(f"    population dip (min around cross_up / earlier median): {q([num(r['pop_dip']) for r in rs])}"
              f"; dips below 0.5: {sum(1 for r in rs if num(r['pop_dip']) is not None and num(r['pop_dip']) < 0.5)}")
        print(f"    two-family share of bins after onset: {q([num(r['persists']) for r in rs])}")
    a = [r for r in G["T2 R0 network"] if (r["cond"], r["world"]) in T]
    b = [r for r in G["L2 network"] if (r["cond"], r["world"].split("/")[-1]) in T]
    sf = lambda rs, key: [T[key(r)]["order"] for r in rs]
    ka = sf(a, lambda r: (r["cond"], r["world"])); kb = sf(b, lambda r: (r["cond"], r["world"].split("/")[-1]))
    x = [[ka.count("self first"), len(ka) - ka.count("self first")], [kb.count("self first"), len(kb) - kb.count("self first")]]
    if all(sum(v) for v in x):
        print(f"\n'self first' T2 R0 {x[0][0]}/{len(ka)} vs L2 {x[1][0]}/{len(kb)}: Fisher p {fisher_exact(x)[1]:.2g}")


if __name__ == "__main__":
    main()
