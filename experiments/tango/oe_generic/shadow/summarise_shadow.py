#!/usr/bin/env python3
"""EXPLORATORY, OUR OWN CONSTRUCTION (17 Dec 2026): tables for qnn_shadow.py (a Bedau-style
neutral shadow for QNN; Stepney & Hickinbotham use none). Survivors only, per founder x condition
(layouts pooled), plus published runs 1-4 and 7-8 (20 Dec: runs 5-6 left out, different
founder layout: 100x125, 51 founders in random pairs).

Per world: observed QNN; shadow = the median over its replicates; obs - shadow. Per cell: medians over
worlds ([IQR] for obs - shadow), and the number of worlds whose observed value exceeds all of its
shadow replicates. Also the entry share: the part of observed QNN from species absent at the previous
record point, which the shadow inherits by construction at the grid's resolution.

    summarise_shadow.py OUT.md SH_T2C_20K.tsv SH_PUB_20K.tsv SH_T2C_1K.tsv
"""
import collections, csv, statistics as st, sys

FOUND = ["orig", "sr4", "P16", "S16"]
COND = ["I2R2W2F2", "I2R1W2F2", "I2R0W2F2", "I0R1W2F2"]


def load(path):
    W = collections.OrderedDict()
    for r in csv.DictReader(open(path), delimiter="\t"):
        k = (r["founder"], r["world"])
        w = W.setdefault(k, dict(f=r["founder"], c=r["cond"], alive=r["alive"] == "1", res=r["res"],
                                 obs=[float(r[x]) for x in ("obs_total", "obs_h1", "obs_h2")],
                                 entry=float(r["obs_entry"]), sh=[]))
        w["sh"].append([float(r[x]) for x in ("sh_total", "sh_h1", "sh_h2")])
    for w in W.values():
        w["shm"] = [st.median(s[j] for s in w["sh"]) for j in range(3)]
        w["above"] = [all(w["obs"][j] > s[j] for s in w["sh"]) for j in range(3)]
        w["nrep"] = len(w["sh"])
    return W


def med(v):
    return f"{st.median(v):.3f}"


def iqr(v):
    if len(v) < 4:
        return med(v) + " (" + ", ".join(f"{x:.3f}" for x in sorted(v)) + ")" if len(v) > 1 else med(v)
    q = st.quantiles(v, n=4)
    return f"{st.median(v):.3f} [{q[0]:.3f}–{q[2]:.3f}]"


def row(label, cond, g):
    cells = [label, cond, str(len(g))]
    for j in range(3):
        cells += [med([w["obs"][j] for w in g]), med([w["shm"][j] for w in g]),
                  iqr([w["obs"][j] - w["shm"][j] for w in g]), f"{sum(w['above'][j] for w in g)}/{len(g)}"]
    cells.append(med([w["entry"] / w["obs"][0] for w in g if w["obs"][0] > 0]))
    return "| " + " | ".join(cells) + " |"


HEAD = ("| founder | condition | n | total obs | total shadow | total obs − shadow | obs > all shadows | "
        "1st half obs | 1st half shadow | 1st half obs − shadow | obs > all | "
        "2nd half obs | 2nd half shadow | 2nd half obs − shadow | obs > all | entry share of obs total |\n"
        "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")


def table(W, pub=None):
    L = [HEAD]
    G = collections.defaultdict(list)
    for w in W.values():
        if w["alive"] and w["f"] in FOUND:
            G[(w["f"], w["c"])].append(w)
    for k in sorted(G, key=lambda k: (FOUND.index(k[0]), COND.index(k[1]))):
        L.append(row(k[0], k[1], G[k]))
    if pub:
        L.append(row("published runs 1–4, 7–8", "(2021)", list(pub.values())))
    return "\n".join(L)


out, t20, p20, t1 = sys.argv[1:5]
T20, P20, T1 = load(t20), load(p20), load(t1)
PUB_RUNS = ("run1", "run2", "run3", "run4", "run7", "run8")
P20 = collections.OrderedDict((k, w) for k, w in P20.items() if k[1] in PUB_RUNS)
assert len(P20) == 6
nrep = {w["nrep"] for W in (T20, P20, T1) for w in W.values()}
L = ["# QNN against a neutral shadow (exploratory, our own construction)\n",
     "Stepney & Hickinbotham (2024) use no shadow for QNN; this one is ours (`qnn_shadow.py`). "
     f"Survivors only, layouts pooled; {'/'.join(map(str, sorted(nrep)))} shadow replicates per world. "
     "Medians over worlds; obs − shadow per world with [IQR]. 'obs > all shadows': worlds whose observed value "
     "exceeds every one of its shadow replicates. Entry share: the part of the observed total from species "
     "absent at the previous record point (first entries and re-entries).\n",
     "## Primary: 20k grid (the resolution common to all published runs)\n", table(T20, P20),
     "\n## Sensitivity: Tango at its own 1k resolution (no published equivalent: their popdy is 10k or 20k)\n",
     table(T1)]
open(out, "w").write("\n".join(L) + "\n")
print("done")
