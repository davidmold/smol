#!/usr/bin/env python3
"""Tag copier-derived candidates (experiments/b2/B2_PLAN.md, "Knockout rules, revised" (3)).

    derived.py CANDIDATES_TSV RUNS_DIR > derived.tsv

CANDIDATES_TSV: rows "arm world level id first last windows knockout_step members seq" (the
census's candidates.tsv rows with arm and world in front; species rows are used). RUNS_DIR/arm/
world is the world. At the knockout step t (the middle window), a copier is a species that made
an exact copy in (t - 100000, t] (as census.py); for each vesicle holding the candidate, it is
"derived" there if a co-resident copier's sequence contains the candidate's sequence. The
candidate is copier-derived if that holds in >= half of its vesicles. Also reported: its length
and where it sits in the copiers that contain it (prefix, suffix, inside; the commonest).
"""
import os, sys
from collections import Counter

sys.argv, ARGS = sys.argv[:1], sys.argv[1:]
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "census.py")).read().replace("\nmain()\n", "\n")
exec(compile(src, "census.py", "exec"))

def main():
    cands, runs = ARGS
    print("arm\tworld\tspecies\tlength\tknockout_step\tvesicles\tderived_vesicles\tshare\tcopier_derived\twhere\tseq")
    for l in open(cands):
        p = l.rstrip("\n").split("\t")
        if len(p) < 10 or p[2] != "species":
            continue
        arm, world, sp, t, seq = p[0], p[1], int(p[3]), int(p[7]), p[9]
        w = os.path.join(runs, arm, world)
        snaps = members(w, 100000)
        big, _ = copies(w, [t], 100000)
        R = big[t][0]
        ves = [v for v in snaps[t] if sp in v]
        cop = species_seqs(w, {s for v in ves for s in v if s in R})
        nd, where = 0, Counter()
        for v in ves:
            hit = [cop[s] for s in set(v) if s in cop and seq in cop[s]]
            if hit:
                nd += 1
                for q in hit:
                    where["prefix" if q.startswith(seq) else "suffix" if q.endswith(seq) else "inside"] += 1
        share = nd / len(ves) if ves else 0.0
        wh = where.most_common(1)[0][0] if where else "-"
        print(f"{arm}\t{world}\t{sp}\t{len(seq)}\t{t}\t{len(ves)}\t{nd}\t{share:.2f}\t{'yes' if share >= 0.5 else 'no'}\t{wh}\t{seq}")

main()
