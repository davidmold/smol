#!/usr/bin/env python3
"""Read-only: for each world, the executors of exact copies in the window (1.99M, 2M], in order of
exact copies made, until they cover >= 50% of the world's exact copies (rules as dominant.py: exact =
product equals the molecule on R's strand, either reactant if R was mixed; executor = the molecule on
I's strand, as net_family.copy_rows; where I was mixed or no copy instruction ran, net_family gives
no executor, and here the copy is attributed to the active, on whose strand execution starts; this is
a deviation from net_family, counted per world in no_exec). At most MAXEXEC executors per world.

For each executor E: its exact copies, cumulative share, I and R codes, its most frequent partner
(the other reactant) with count, and the arena check of who.py: with a different-species partner,
how many of E's exact copies equal the passive vs the active (arena_pas/act: rows where a copy
instruction ran; *_noinstr: rows with I '-', no copy instruction, i.e. cut releases).

    survey.py WORLD_DIR ...     (prints TSV rows; one 'done WORLD' line per world on stderr)

death/survey_t.py (18 Dec 2026): the same, with the window given per world as WORLD_DIR:T0:T1
(window (T0, T1]) and a 'window' column appended; for the rmix death probe (death/README.md).
"""
import collections, gzip, os, sys
from multiprocessing import Pool

COVER = 0.5
MAXEXEC = 40


def op(d, f):
    p = os.path.join(d, f)
    return gzip.open(p + ".gz", "rt") if os.path.exists(p + ".gz") else open(p)


def world(arg):
    d, T0, T1 = arg.split(":"); T0, T1 = int(T0), int(T1)
    by = collections.Counter(); ic = collections.defaultdict(collections.Counter)
    rc = collections.defaultdict(collections.Counter); part = collections.defaultdict(collections.Counter)
    arena = collections.defaultdict(collections.Counter); tot = 0; noexec = 0
    for l in op(d, "exec.tsv"):
        f = l.rstrip("\n").split("\t")
        if len(f) < 10 or not f[0].isdigit():
            continue
        s = int(f[0])
        if s <= T0:
            continue
        if s > T1:
            break
        a, pz, x, I, R, k = int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[9])
        tp = a if R == "a" else (pz if R == "p" else None)
        if k <= 0 or not (x == tp if tp is not None else x in (a, pz)):
            continue
        tot += k
        c = pz if I == "p" else a
        if I not in ("a", "p"):
            noexec += k
        by[c] += k; ic[c][I] += k; rc[c][R] += k
        o = pz if c == a else a
        part[c][o] += k
        if a != pz:
            arena[c][("pas" if x == pz else "act") + ("-" if I == "-" else "")] += k
    rows = []; cum = 0
    for c, k in by.most_common():
        if cum >= COVER * tot or len(rows) >= MAXEXEC:
            break
        cum += k; rows.append((c, k, cum))
    need = {str(c) for c, _, _ in rows} | {str(part[c].most_common(1)[0][0]) for c, _, _ in rows}
    seq = {}
    for l in op(d, "species.tsv"):
        p = l.split("\t")
        if p[0] in need:
            seq[p[0]] = p[4].strip()
    out = []
    for i, (c, k, cm) in enumerate(rows, 1):
        pid, pk = part[c].most_common(1)[0]
        out.append("\t".join(map(str, [
            os.path.basename(d), i, c, k, tot, noexec, f"{cm / tot:.4f}",
            ",".join(f"{a}{b}" for a, b in sorted(ic[c].items())), ",".join(f"{a}{b}" for a, b in sorted(rc[c].items())),
            pid, pk, arena[c]["pas"], arena[c]["act"], seq[str(c)], seq.get(str(pid), "?"),
            arena[c]["pas-"], arena[c]["act-"], f"{T0}-{T1}"])))
    return d, out


if __name__ == "__main__":
    print("world\trank\texec\tk\ttot\tno_exec\tcum\tI\tR\tpartner\tpartner_k\tarena_pas\tarena_act\tseq\tpartner_seq\tarena_pas_noinstr\tarena_act_noinstr\twindow")
    with Pool(6) as pool:
        for d, out in pool.imap(world, sys.argv[1:]):
            print("\n".join(out), flush=True)
            print("done", os.path.basename(d), file=sys.stderr, flush=True)
    print("done all", file=sys.stderr)
