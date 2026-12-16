#!/usr/bin/env python3
"""EXECLOG hand-made cases: a bound pair written straight into a checkpoint (pointer state chosen
by hand), resumed with DECAY 0, MUTATE 0. Pointer tuples: (pos on side 0, pos on side 1, side);
side 1 = the active's own strand, 0 = the passive's. Expected: the product and its exec letters
I R W cut, traced by hand below (one instruction per step).
"""
import gzip, os, sys
CASES = {
 # 1 toggled I: own `=` copies K (I a); `^A` moves I to the passive at 4, bump -> 5; the passive's
 #   `=` copies L (I p); `%` cuts the active at 3 -> KL. I mixed.
 "c1_toggleI": dict(act="=^A", pas="KLMNQ=%}", ptr=[(4, 0, 1), (0, 0, 0), (0, 3, 1), (0, 3, 1)], pc="2222",
                    want=("KL", "m", "p", "a", "a")),
 # 2 jump to F after F toggles: `=` copies K; `^D` toggles F to the passive (pos 4); `D` no-op;
 #   `>A` moves I to F (passive 4), bump -> 5; the passive's `=` copies L; `^D` toggles F back to
 #   the active (pos 5); `D`; `%` cuts the active at 5 -> KL. I mixed.
 "c2_jumpF": dict(act="=^D>A", pas="KLMNQ=^D%}", ptr=[(0, 0, 1), (0, 0, 0), (0, 5, 1), (4, 5, 1)], pc="2222",
                  want=("KL", "m", "p", "a", "a")),
 # 3 I0 condition (POINTERS 0122): the passive's code: `=` copies K from the active (R on side 1)
 #   onto the passive's end, `=` copies L, `%` cuts the passive at 4 -> KL.
 "c3_I0": dict(act="KLMN", pas="==%}", ptr=[(0, 0, 0), (0, 0, 1), (4, 0, 0), (4, 0, 0)], pc="0122",
               want=("KL", "p", "a", "p", "p")),
 # 4 R toggled mid-copy: `=` copies K from the passive; `^B` moves R to the active (pos 6, X);
 #   `B`; `=` copies X; `%` cuts the active at 8 -> KX. R mixed.
 "c4_toggleR": dict(act="=^B=%}XY", pas="KLMN", ptr=[(0, 0, 1), (0, 6, 0), (0, 8, 1), (0, 8, 1)], pc="2222",
                    want=("KX", "a", "m", "a", "a")),
}

def write(d, c, phased):
    os.makedirs(d, exist_ok=True)
    conf = ["GRIDX 8", "GRIDY 8", "DECAY 0", "MUTATE 0", "RANDSEED 7", "NSTEPS 12", "CKPTEVERY 1000",
            "COPYEVERY 1", "POPDYEVERY 1", "EXECLOG 1", f"PHASED {phased}", f"POINTERS {c['pc']}",
            "AGENT KLMN", "GRIDPOS 3 3"]
    p = c["ptr"]
    pos = " ".join(f"{a} {b}" for a, b, _ in p)
    sides = " ".join(str(s) for _, _, s in p)
    t = ["SMOLCKPT 1", "STEP 1", "RNG 17560032387299876598 13835470428695920308 3973532815284065169 4775055511638476757",
         "NEXTSPECIES 3", f"CONFIG {len(conf)}", *conf, "SLOTS 2", "FREE 0", "MOLS 2",
         f"0 3 3 1 {c['act']} A 1 1 2 {pos} {sides} 1e0 0 x=00",
         f"1 4 3 2 {c['pas']} P 0"]
    with gzip.open(os.path.join(d, "checkpoint_1.txt.gz"), "wt") as f:
        f.write("\n".join(t) + "\n")
    with open(os.path.join(d, "species.tsv"), "w") as f:
        f.write(f"1\t1\t-1\t-1\t{c['act']}\n2\t1\t-1\t-1\t{c['pas']}\n")

def check(d, c):
    sp = {l.split("\t")[0]: l.rstrip("\n").split("\t")[4] for l in open(os.path.join(d, "species.tsv"))}
    rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(d, "exec.tsv"))]
    got = [(sp[r[3]], *r[4:8]) for r in rows]
    first = got[0] if got else None
    ok = first == c["want"]
    return ok, got

if __name__ == "__main__":
    mode, root = sys.argv[1], sys.argv[2]
    for name, c in CASES.items():
        for ph in (["1"] if len(sys.argv) > 3 and sys.argv[3] == "gpu" else ["0", "1"]):
            d = os.path.join(root, f"{name}_ph{ph}")
            if mode == "make":
                write(d, c, ph)
            else:
                ok, got = check(d, c)
                print(f"{name} PHASED {ph}: {'PASS' if ok else 'FAIL'} want {c['want']} got {got}")
