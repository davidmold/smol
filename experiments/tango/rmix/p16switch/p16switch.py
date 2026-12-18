"""P16 I2R2W2F2 confirmatory worlds: when does strand use change from the founder's other/act to
same/act? (18 Dec 2026, exploratory; read-only on ~/gpuruns/tango/t2c/P16.)

Per world, from exec.tsv via the frozen net_family.copy_rows (unchanged): exact copies (product equals
the molecule on R's strand) of abundant species (>= 1% and >= 20 molecules at the window's end, from
popdy) in 10k-step windows ending every 10k to 200k, then every 50k to 2M. Each copy is coded by I and R:
aa = same/act (I and R on the active), ap = other/act (I on the active, R on the passive), pp = same/pas,
pa = other/pas, other = I or R mixed, or no copy instruction. Also per window: the most abundant
species' id and length.

usage: p16switch.py FROZEN_SCRIPTS_DIR OUT.tsv WORLDDIR...   (prints one line per world, then "done")
"""
import collections, os, sys
from multiprocessing import Pool
sys.path.insert(0, sys.argv[1])
import net_family as N  # noqa: E402

ENDS = list(range(10000, 200001, 10000)) + list(range(250000, 2000001, 50000))
WIN = 10000
KEYS = ("aa", "ap", "pp", "pa", "other")


def one(d):
    w = os.path.basename(d.rstrip("/"))
    want = set(ENDS)
    pop = {t: {} for t in ENDS}
    for l in N.op(d, "popdy001.dat"):
        p = l.split(",")
        if len(p) >= 3:
            t = int(p[0])
            if t in want:
                pop[t][int(p[1])] = int(p[2])
    ab = {}
    for t, sp in pop.items():
        n = sum(sp.values()); lim = max(20, 0.01 * n)
        ab[t] = {s: c for s, c in sp.items() if c >= lim}
    top = {t: (max(sp, key=sp.get) if sp else None) for t, sp in pop.items()}
    need = {s for s in top.values() if s is not None}
    seq = {}
    for l in N.op(d, "species.tsv"):
        f = l.rstrip("\n").split("\t")
        if len(f) >= 5 and f[0].isdigit() and int(f[0]) in need:
            seq[int(f[0])] = f[4]
    cnt = {t: collections.Counter() for t in ENDS}
    # window index: a step s belongs to window t if t - WIN < s <= t (windows do not overlap)
    for s, a, pz, x, k, c, exact, code in N.copy_rows(d, "2", 0, max(ENDS)):
        t = -(-s // WIN) * WIN
        if t not in want or not exact or x not in ab[t]:
            continue
        I, R = code[0], code[1]
        key = (I + R) if I in "ap" and R in "ap" else "other"
        cnt[t][key] += k
    rows = []
    for t in ENDS:
        c = cnt[t]; n = sum(c.values())
        rows.append([w, t, n] + [f"{c[k] / n:.4f}" if n else "" for k in KEYS]
                    + [top[t] if top[t] is not None else "", len(seq.get(top[t], "")) if top[t] is not None else ""])
    return w, rows


if __name__ == "__main__":
    out = sys.argv[2]; dirs = sys.argv[3:]
    with open(out, "w") as fo, Pool(10) as pool:
        fo.write("world\twindow_end\texact_copies\t" + "\t".join(KEYS) + "\ttop_species\ttop_len\n")
        for w, rows in pool.imap_unordered(one, dirs):
            for r in rows:
                fo.write("\t".join(map(str, r)) + "\n")
            print(w, flush=True)
    print("done", flush=True)
