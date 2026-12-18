#!/usr/bin/env python3
"""rmix death probe (exploratory, 18 Dec 2026): does an executor have the R-mixed first pass?

For each executor listed by survey_t.py: trace it reacting with a copy of itself (smol-react --self
--steptrace, POINTERS 2222, mutation off, MAXSTEPS 1001, seeds 1-3), as rmix/trace.py. If no copy
instruction runs with itself, trace it with its most frequent arena partner instead (the reaction in
which the executor is the active), seeds 1-3.

From the trace (state before each step; side 1 = the active's strand, 0 = the passive's):
  counted '='  = an '=' executed with R inside its strand (copies a symbol);
  first switch = the first step after which R is on the passive, and the instruction that caused it
                 (an executed '^' followed by 'B' on I's strand = '^B');
  first pass   = counted '=' executed with R on the active before that first switch.
Class:
  firstpass  R-mixed first pass: >= 1 counted '=' with R on the active, then ^B moves R to the
             passive, then >= 1 counted '=' with R on the passive (the rmix scheme)
  noFP       ^B moves R to the passive before any counted '=' (the founder's order: no first pass)
  noB        R never reaches the passive (no ^B executed, or R stays on the active)
  otherSw    R first reaches the passive by some other instruction (e.g. >B with F on the passive)
  nocopy     no counted '=' at all
plus has_^B (the sequence contains '^B'), the counts, and whether an exact copy of the executor was
released (PROD equal to it).

    firstpass.py SMOL_REACT survey.tsv [survey.tsv ...] > firstpass.tsv
"""
import collections, os, subprocess, sys, tempfile
from multiprocessing import Pool

REACT = sys.argv[1]


def trace(seq, seed, pseq=None):
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write(f"R E {seq}\n" + (f"R P {pseq}\n" if pseq else "")); path = f.name
    try:
        out = subprocess.run([REACT, path, "1001", "--steptrace", "--seed", str(seed), "--pointers", "2222"]
                             + ([] if pseq else ["--self"]), capture_output=True, text=True, timeout=120,
                             check=True).stdout.splitlines()
    finally:
        os.unlink(path)
    blocks = []; cur = None
    for l in out:
        p = l.split()
        if not p:
            continue
        if p[0] == "PAIR":
            cur = dict(pair=p[1] + p[2], act=[x for x in p if x.startswith("act=")][0][4:], T=[], prods=[])
            blocks.append(cur)
        elif cur is not None and p[0] == "T":
            cur["T"].append((p[2], p[3], int(p[4]), p[5], int(p[6]), {"1": int(p[11]), "0": int(p[12])}))
        elif cur is not None and p[0] == "PROD":
            cur["prods"].append(p[2] if len(p) > 2 else "")
    if pseq:   # the reaction in which the executor is the active
        blocks = [b for b in blocks if b["pair"] in ("EP", "PE") and b["act"] == "E"]
    else:
        blocks = [b for b in blocks if b["pair"] == "EE"]
    return blocks[0] if blocks else None


def classify(seq, b, pseq=None):
    """class, counted '=' before/after, switch op, exact copy released"""
    strands = {"1": seq, "0": pseq or seq}
    pre = post = 0; sw = None
    for i, (op, Is, Ip, Rs, Rp, ln) in enumerate(b["T"]):
        if op == "=" and Rp < ln[Rs]:
            if sw is None and Rs == "1":
                pre += 1
            elif sw is not None and Rs == "0":
                post += 1
        if sw is None and i + 1 < len(b["T"]) and Rs == "1" and b["T"][i + 1][3] == "0":
            st = strands[Is]; nxt = st[Ip + 1] if Ip + 1 < len(st) else "?"
            sw = op + (nxt if op == "^" else "")
    n_eq = sum(1 for op, Is, Ip, Rs, Rp, ln in b["T"] if op == "=" and Rp < ln[Rs])
    exact = seq in b["prods"]
    if n_eq == 0:
        c = "nocopy"
    elif sw is None:
        c = "noB"
    elif sw != "^B":
        c = "otherSw"
    elif pre >= 1 and post >= 1:
        c = "firstpass"
    elif pre == 0:
        c = "noFP"
    else:
        c = "noB"
    return c, pre, post, sw or "-", exact


def job(arg):
    seq, pseq = arg
    res = []
    for sd in (1, 2, 3):
        b = trace(seq, sd)
        via = "self"; used = None
        if b is None or not any(op == "=" and Rp < ln[Rs] for op, Is, Ip, Rs, Rp, ln in b["T"]):
            if pseq and pseq != seq and pseq != "?":
                b2 = trace(seq, sd, pseq)
                if b2 is not None:
                    b, via, used = b2, "partner", pseq
        res.append((classify(seq, b, used) if b else ("nocopy", 0, 0, "-", False)) + (via,))
    return seq, res


if __name__ == "__main__":
    want = {}
    for path in sys.argv[2:]:
        rows = [l.rstrip("\n").split("\t") for l in open(path)]
        h = {k: i for i, k in enumerate(rows[0])}
        for r in rows[1:]:
            want.setdefault(r[h["seq"]], r[h["partner_seq"]] if r[h["exec"]] != r[h["partner"]] else None)
    print("seq\thas_^B\tclass\tseeds_agree\tpre_eq\tpost_eq\tswitch\texact_copy\tvia\tper_seed")
    with Pool(10) as pool:
        for i, (seq, res) in enumerate(pool.imap(job, sorted(want.items()))):
            cls = collections.Counter(r[0] for r in res)
            c, n = cls.most_common(1)[0]
            r0 = [r for r in res if r[0] == c][0]
            print("\t".join(map(str, [seq, int("^B" in seq), c, int(n == 3), r0[1], r0[2], r0[3], int(r0[4]), r0[5],
                                      ",".join(r[0] for r in res)])), flush=True)
            if (i + 1) % 50 == 0:
                print(f"traced {i + 1}/{len(want)}", file=sys.stderr, flush=True)
    print("done", file=sys.stderr)
