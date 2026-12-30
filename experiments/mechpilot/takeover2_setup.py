#!/usr/bin/env python3
"""Build takeover test 2 (README.md here). usage: takeover2_setup.py T2C_DIR CKPT_EDIT.py OUT SMOL_MECH [--reps 20]"""
import collections, gzip, json, os, random, subprocess, sys
from multiprocessing import Pool
import takeover_setup as S1
import lineage
T2C, EDIT, OUT, EXE = sys.argv[1:5]
W, ADD, STEPS, REPS, BOX = S1.W, 20, 200000, S1.REPS, 6


def mols(text):
    L = text.split("\n")
    i = next(k for k, x in enumerate(L) if x.startswith("MOLS "))
    return [m.split() for m in L[i + 1:i + 1 + int(L[i].split()[1])]]


def copies_itself(d, seqs):
    """{sequence: does any of 5 replays against itself release a copy of it?}"""
    lineage.EXE = EXE
    s = [x for x in sorted(seqs) if x]
    r = lineage.replay(d, [(str(i), x, x) for i, x in enumerate(s)])
    return {x: any("A" in k.split("|")[4].split(",") for k in r[str(i)] if "|" in k) for i, x in enumerate(s)}


def clean(w):
    S1.base(w)
    ck, _ = W[w]
    name, b = f"checkpoint_{ck}.txt.gz", f"{OUT}/base/{w}"
    text = gzip.open(f"{b}/{name}", "rt").read()
    L = text.split("\n")
    i = next(k for k, x in enumerate(L) if x.startswith("CONFIG "))
    open(b + "/run.conf", "w").write("\n".join(L[i + 1:i + 1 + int(L[i].split()[1])]) + "\n")
    M = mols(text)
    # by the species' sequence: a molecule in a reaction carries a half-built copy on its strand
    here = {m[3] for m in M}
    sq = {c[0]: c[4] for c in (ln.rstrip("\n").split("\t") for ln in open(b + "/species.tsv")) if c[0] in here}
    assert set(sq) == here and all(sq[m[3]] == m[4] for m in M if m[5] == "F")
    ok = copies_itself(b, set(sq.values()))
    bad = sorted(i for i in here if not ok.get(sq[i], False))
    top = collections.Counter(sq[m[3]] for m in M if ok.get(sq[m[3]], False)).most_common(3)
    subprocess.run([sys.executable, EDIT, b, name, f"{OUT}/base/{w}-clean"] + [x for s in bad for x in ("--remove-species", s)], check=True, capture_output=True, timeout=600)
    left = mols(gzip.open(f"{OUT}/base/{w}-clean/{name}", "rt").read())
    gone = sum(m[3] in set(bad) for m in M)
    assert len(left) == len(M) - gone and not {m[3] for m in left} & set(bad)
    return f"{w}: {len(M)} molecules, {gone} that can't copy themselves ({len(bad)} species) removed in -clean; commonest left {top}"


def one(j):
    w, g, cl, k = j
    ck, new = W[w]
    seq = new if g == "new" else new.replace("^A", "LA", 1)
    d, name = f"{OUT}/{w}/{g}{cl}_{k:02d}", f"checkpoint_{ck}.txt.gz"
    r = random.Random(f"takeover2/{w}/{k}")
    gx, gy = (125, 100) if w.startswith("WORLD1") else (250, 50)
    x, y = r.randrange(gx - BOX + 1), r.randrange(gy - BOX + 1)
    subprocess.run([sys.executable, EDIT, f"{OUT}/base/{w}{cl}", name, d, "--region", f"{x},{x + BOX - 1},{y},{y + BOX - 1}", "--clear", "--add", seq, str(ADD),
                    "--set", "NSTEPS", str(ck + STEPS), "--rng-seed", str(k)], check=True, capture_output=True, timeout=300)
    text = gzip.open(f"{d}/{name}", "rt").read()
    M = mols(text)
    box = [m for m in M if x <= int(m[1]) < x + BOX and y <= int(m[2]) < y + BOX]
    assert len(box) == ADD and all(m[4] == seq for m in box) and sum(m[4] == seq for m in M) == ADD, (d, len(box))
    ids, L = {m[3] for m in box}, text.split("\n")
    assert len(ids) == 1 and int(*ids) == int(L[3].split()[1]) - 1 and L[2].startswith("RNG ")
    L[2] = "RNG " + " ".join(str(r.getrandbits(64)) for _ in range(4))
    with gzip.open(f"{d}/{name}", "wt") as f:
        f.write("\n".join(L))
    json.dump(dict(world=w, group=g + cl, rep=k, ckpt=ck, steps=STEPS, seq=seq), open(f"{d}/meta.json", "w"))


if __name__ == "__main__":
    with Pool(4) as p:
        print(*p.map(clean, W), sep="\n", flush=True)
        J = [(w, g, cl, k) for w in W for g in ("new", "LA") for cl in ("", "-clean") for k in range(1, REPS + 1)]
        p.map(one, J, chunksize=4)
    print("done", len(J))
