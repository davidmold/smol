#!/usr/bin/env python3
"""Build the takeover test (README.md here). usage: takeover_setup.py T2C_DIR CKPT_EDIT.py OUT [--reps 20] [--add 20] [--steps 200000]"""
import gzip, json, os, random, subprocess, sys
from multiprocessing import Pool
T2C, EDIT, OUT = sys.argv[1:4]
opt = lambda k, d: int(sys.argv[sys.argv.index(k) + 1]) if k in sys.argv else d
REPS, ADD, STEPS = opt("--reps", 20), opt("--add", 20), opt("--steps", 200000)
W = {"WORLD1_RND22": (500000, "$=?>LUA^AC$=?>LUA^BC$=K?>$DBLVBP%}OY"),
     "WORLD3_RND08": (500000, "$=?>$$ZBLUO^A$=?>$$ZBLVO^BQC$=?>$BLUO%}OYH"),
     "WORLD3_RND24": (1100000, "==?>$$B=B^A==?>$$B=B^B$==?>$XB%}TO")}


def base(w):
    """The world as it was at the checkpoint: ckpt_edit.py gives an added sequence the id it has in species.tsv, and the
    finished run's list holds species born later, whose ids the restarted run will hand out again."""
    ck, _ = W[w]
    src, d, name = f"{T2C}/orig/I2R2W2F2_{w}", f"{OUT}/base/{w}", f"checkpoint_{ck}.txt.gz"
    os.makedirs(d, exist_ok=True)
    data = gzip.open(f"{src}/{name}", "rb").read()
    gzip.open(f"{d}/{name}", "wb").write(data)
    nxt = int(next(ln for ln in data.decode().split("\n", 5) if ln.startswith("NEXTSPECIES")).split()[1])
    n = 0
    with gzip.open(f"{src}/species.tsv.gz", "rt") as f, open(f"{d}/species.tsv", "w") as g:
        for ln in f:
            if int(ln.split("\t", 1)[0]) < nxt:
                g.write(ln)
                n += 1
    assert n == nxt - 1, (w, n, nxt)


def one(j):
    w, g, k = j
    ck, new = W[w]
    seq = {"none": None, "new": new, "LA": new.replace("^A", "LA", 1)}[g]
    d = f"{OUT}/{w}/{g}_{k:02d}"
    name = f"checkpoint_{ck}.txt.gz"
    cmd = [sys.executable, EDIT, f"{OUT}/base/{w}", name, d] + (["--add", seq, str(ADD)] if seq else []) + ["--set", "NSTEPS", str(ck + STEPS), "--rng-seed", str(k)]
    subprocess.run(cmd, check=True, capture_output=True, timeout=300)
    L = gzip.open(f"{d}/{name}", "rt").read().split("\n")
    assert L[2].startswith("RNG ")
    r = random.Random(f"takeover/{w}/{k}")
    if seq:
        i = next(x for x, ln in enumerate(L) if ln.startswith("MOLS "))
        ids = {m.split()[3] for m in L[i + 1:] if len(m.split()) > 4 and m.split()[4] == seq}
        n = sum(len(m.split()) > 4 and m.split()[4] == seq for m in L[i + 1:])
        assert n == ADD and len(ids) == 1 and int(*ids) == int(L[3].split()[1]) - 1, (d, n, ids, L[3])
    L[2] = "RNG " + " ".join(str(r.getrandbits(64)) for _ in range(4))
    with gzip.open(f"{d}/{name}", "wt") as f:
        f.write("\n".join(L))
    json.dump(dict(world=w, group=g, rep=k, ckpt=ck, steps=STEPS, seq=seq), open(f"{d}/meta.json", "w"))


if __name__ == "__main__":
    J = [(w, g, k) for w in W for g in ("none", "new", "LA") for k in range(1, REPS + 1)]
    with Pool(4) as p:
        p.map(base, W)
        p.map(one, J, chunksize=4)
    print("done", len(J))
