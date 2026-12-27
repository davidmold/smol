#!/usr/bin/env python3
"""ZPA Step 1 (Susan Stepney, 27 Dec 2026; exploratory). How mutation changes the chosen reactions in vitro.

For each pair of zpa1_explore.py, every initiation in which A executes on B:
  reference   20 seeds with mutation off: the set of execution paths (the sequence of opcodes run, with I's side
              and position) and outcomes
  mutated     NMU seeds with --mutate 0.0002 --compat (the Tango rate), each reaction classed as
                unchanged       same outcome as with mutation off
                copy only       a different outcome, but the execution path is one of the reference paths: the
                                mutation changed only the symbols copied (a mutant product)
                behaviour       the execution path differs: a mutated symbol was read by I as code (I executed a
                                symbol written in this reaction) or by a search; for these, whether I executed a
                                written symbol before the path diverged ("ran written code")
Also: whether the in vivo example product (the rare one, for the self pair) is made, and in which class.
Writes data/zpa1_mutation.json.   Usage: zpa1_mutation.py   (ends with "done")
"""
import collections, json, os, subprocess, sys, tempfile
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import kappa_replay as K  # noqa: E402
import srl2_decompile as SDc  # noqa: E402

REACT = SDc.REACT
MU, NMU, SEED0 = 0.0002, int(os.environ.get("NMU", 2000)), 100000


def blocks(A, B, seed, mutate):
    same = A == B
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "m.txt")
        open(p, "w").write(f"R A {A}\n" + ("" if same else f"R B {B}\n"))
        cmd = [REACT, p, "20000", "--steptrace", "--pointers", "2222", "--seed", str(seed)]
        cmd += (["--compat", "--mutate", str(MU)] if mutate else [])
        txt = subprocess.run(cmd + (["--self"] if same else []), capture_output=True, text=True, timeout=300).stdout
    out = {}
    for b in K.blocks(txt.splitlines()):
        if b["p"] > 0 and (b["s1"], b["s2"]) == ("A", "A" if same else "B"):
            out.setdefault(b["ini"], b)
    return out


def path(b):
    return tuple((r[1], r[2], r[3]) for r in b["rows"])


def ran_written_before(b, ref_paths):
    """Index where b's path leaves every reference path, and whether I executed a written symbol before then."""
    p = path(b)
    div = max(next((i for i, (x, y) in enumerate(zip(p, q)) if x != y), min(len(p), len(q))) for q in ref_paths)
    wrote, ran = set(), False
    for r in b["rows"][:div + 1]:
        if (r[2], r[3]) in wrote:
            ran = True
        if r[1] == "=":
            wrote.add((r[6], r[7]))
    return div, ran


def job(arg):
    A, B, seed = arg
    return {ini: (b["final"].get(1, ""), b["final"].get(0, ""), tuple(x for x in b["prods"] if x), b)
            for ini, b in blocks(A, B, seed, True).items()}


if __name__ == "__main__":
    R = json.load(open(os.path.join(HERE, "data", "zpa1_explore.json")))
    out = []
    with Pool(8) as pool:
        for i, r in enumerate(R):
            e = r["ex"]
            A, B = e["seq1"], e["seq0"]
            ref = collections.defaultdict(set)
            refo = collections.defaultdict(set)
            for s in range(1, 21):
                for ini, b in blocks(A, B, s, False).items():
                    ref[ini].add(path(b))
                    refo[ini].add((b["final"].get(1, ""), b["final"].get(0, ""), tuple(x for x in b["prods"] if x)))
            cls = collections.defaultdict(collections.Counter)
            ex_made = collections.Counter()
            for res in pool.imap_unordered(job, [(A, B, SEED0 + k) for k in range(NMU)], chunksize=20):
                for ini, (a1, b1, L, b) in res.items():
                    o = (a1, b1, L)
                    if o in refo[ini]:
                        c = "unchanged"
                    elif path(b) in ref[ini]:
                        c = "copy only"
                    else:
                        div, ran = ran_written_before(b, ref[ini])
                        c = "behaviour, ran written code" if ran else "behaviour, other"
                    cls[ini][c] += 1
                    if e["seqp"] in L and e["seqp"] not in {p for oo in refo[ini] for p in oo[2]}:
                        ex_made[(ini, c)] += 1
            row = dict(world=e["world"], rel=e["rel"], side1=e["side1"], side0=e["side0"],
                       by_initiator={ini: dict(c) for ini, c in cls.items()},
                       rare_product_made={f"{k[0]}: {k[1]}": v for k, v in ex_made.items()})
            out.append(row)
            print(f"[{i + 1}/{len(R)}] {e['world']} {e['rel']:8s} " + " | ".join(
                f"ini {ini}: " + ", ".join(f"{k} {v}" for k, v in sorted(c.items())) for ini, c in cls.items())
                + (f" | in vivo product made only with mutation: {row['rare_product_made']}" if ex_made else ""),
                flush=True)
    json.dump(out, open(os.path.join(HERE, "data", "zpa1_mutation.json"), "w"), indent=1)
    print("done")
