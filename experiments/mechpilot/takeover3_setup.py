#!/usr/bin/env python3
"""Build takeover test 3 (README.md here): a self-copier in the orig worlds. usage: takeover3_setup.py T2C_DIR CKPT_EDIT.py OUT SMOL_MECH [--reps 20] [--at WORLD=STEP[,WORLD=STEP...]]
Same worlds, checkpoints, boxes, cells and random states as takeover2_setup.py's `new` and `LA`; only the added molecule differs.
--at (test 4): only these worlds, from other checkpoints; boxes and random states as before."""
import os, sys
from multiprocessing import Pool
import takeover2_setup as S2
import takeover_setup as S1
P16 = "WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$Z>B$BLUBO^B>C$=?UBO>?UBO>?UBO>$BLUBO===%}OYHOB"

if "--at" in sys.argv:
    at = dict(x.split("=") for x in sys.argv[sys.argv.index("--at") + 1].split(","))
    for w in list(S1.W):                                      # one table, shared by both modules
        if w in at:
            S1.W[w] = (int(at[w]), S1.W[w][1])
        else:
            del S1.W[w]
assert S1.W is S2.W


def one(j):
    w, g, k = j
    ck, _ = S2.W[w]
    keep = S2.W[w]
    S2.W[w] = (ck, P16 if g == "copies-partner" else P16.replace("^B", "LB", 1))   # takeover2's `new` is whatever stands here
    S2.one((w, "new", "", k))
    S2.W[w] = keep
    d = f"{S2.OUT}/{w}/new_{k:02d}"
    m = S2.json.load(open(d + "/meta.json"))
    m["group"] = g
    S2.json.dump(m, open(d + "/meta.json", "w"))
    os.rename(d, f"{S2.OUT}/{w}/{g}_{k:02d}")


if __name__ == "__main__":
    for w in S2.W:
        S1.base(w)
        text = S2.gzip.open(f"{S2.OUT}/base/{w}/checkpoint_{S2.W[w][0]}.txt.gz", "rt").read().split("\n")
        i = next(k for k, x in enumerate(text) if x.startswith("CONFIG "))
        open(f"{S2.OUT}/base/{w}/run.conf", "w").write("\n".join(text[i + 1:i + 1 + int(text[i].split()[1])]) + "\n")
    for g in ("copies-itself", "copies-partner"):             # one after the other: both pass through new_KK
        with Pool(4) as p:
            p.map(one, [(w, g, k) for w in S2.W for k in range(1, S2.REPS + 1)], chunksize=4)
    print("done", 2 * len(S2.W) * S2.REPS)
