#!/usr/bin/env python3
"""Design probe for a Two to Tango self-replicator for the R-locked-on-self conditions (standard
chemistry, no rule changes). Starting point: Simon's $$$OX$BLUBO>C$=?BLUBO>$$BLUBO=====%}OYHOB,
which copies itself when bound at position 0 on both strands but, against a copy of itself,
binds BLUBO (complemented: OYHOB) to its own OYHOB tag instead.

For each candidate X, against a copy of itself:
  - alignment (Smith-Waterman of complement(X) against X, as src/align.rs): the best
    alignment's start (s1, s2) and score, from `smol-react --align` (the real code);
  - anchored: the best score of an alignment starting at (0, 0);
    rival: the best alignment that does not start on the main diagonal (s1 != s2): a different
    binding; margin = anchored - rival. (Alignments starting at (k, k), k > 0, are the anchored
    one with its first k pairs trimmed, at most 0.5 per trimmed $ lower: the same binding, and
    the code always reports the untrimmed one, a strictly higher score.)
  - stop test: Simon's copy loop tests ?BLUBO (complement OYHOB, 5 symbols) at the read pointer
    after each copied symbol; P(pass) = (score / 5) ^ 5 of OYHOB against the 5 symbols there
    (src/align.rs label_prob). With m consecutive tests (?BLUBO>?BLUBO>..., each failure jumps
    back into the copy loop) a false stop needs m passes: P^m. P(no false stop) = product of
    (1 - P^m) over the body positions before the tag; at the tag P = 1.
  - reactions: smol-react --self --final, seeds 1-N, mutation off, under POINTERS conditions;
    a pass (as experiments/tango/screen.py): P(bind) > 0, the reaction ends (not the step cap),
    an exact copy among the products, more than 2 exact copies among products and the two final
    molecules (net gain).

    selfrep.py SMOL_REACT [--seeds N] [--conds 1111,2222,...] SEQ...   (or NAME=SEQ)
"""
import math
import re
import subprocess
import sys
import tempfile

KEY = "ABC$DEF%GH^IJK?LMN}OPQ>RST=UVWXYZ"
IDX = {c: i for i, c in enumerate(KEY)}
STEP = {0: 1.0}


def pair(a, b):
    """the score table of src/score_table.rs: 1 on a letter match, 0.5 on a non-letter self
    match, else -0.121 per step of circular distance in KEY (matches the table to 3 decimals)"""
    i, j = IDX[a], IDX[b]
    if i == j:
        return 1.0 if a.isalpha() else 0.5
    d = min(abs(i - j), 33 - abs(i - j))
    return round(-0.12134 * d, 3) if d < 17 else -1.941


GAP = -1.333


def comp(s):
    return "".join(chr((ord(c) - 65 + 13) % 26 + 65) if c.isalpha() else c for c in s)


def sw(a, b, forbid_diag_start=False, anchored=False):
    """best local alignment score of a against b. forbid_diag_start: no alignment whose first
    pair is (k, k) (a fresh start on the main diagonal); anchored: only alignments whose first
    pair is (0, 0)"""
    n, m = len(a), len(b)
    NEG = float("-inf")
    H = [[NEG] * (m + 1) for _ in range(n + 1)]
    best = NEG
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            s = pair(a[i - 1], b[j - 1])
            cands = []
            for prev, add in ((H[i - 1][j - 1], s), (H[i - 1][j], GAP), (H[i][j - 1], GAP)):
                if prev > 0 or (anchored and prev > NEG):
                    cands.append(prev + add)  # continue an alignment in progress
            if anchored:
                if i == 1 and j == 1:
                    cands.append(s)
            elif not (forbid_diag_start and i == j):
                cands.append(s)  # start a new alignment with this pair
            h = max(cands) if cands else NEG
            if not anchored:
                h = max(h, 0.0)
            H[i][j] = h
            best = max(best, h)
    return best


def stop_profile(x, tag="BLUBO"):
    """P(?TAG passes) at each read position before the complementary tag (BLUBO: OYHOB) of the original"""
    lab = comp(tag)
    t = x.rfind(lab)
    ps = []
    for r in range(1, t):
        w = x[r:r + len(lab)]
        sc = max(0.0, local(lab, w))
        ps.append((r, (sc / len(lab)) ** len(lab)))
    return t, ps


def local(a, b):
    n, m = len(a), len(b)
    H = [[0.0] * (m + 1) for _ in range(n + 1)]
    best = 0.0
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            H[i][j] = max(0.0, H[i - 1][j - 1] + pair(a[i - 1], b[j - 1]), H[i - 1][j] + GAP, H[i][j - 1] + GAP)
            best = max(best, H[i][j])
    return best


def react(exe, name, x, cond, seeds, extra=()):
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write(f"R {name} {x}\n")
        path = f.name
    passes, steps, what = 0, [], {}
    al = None
    for s in seeds:
        out = subprocess.run([exe, path, "20000", "--self", "--final", "--align", "--seed", str(s), "--pointers", cond, *extra],
                             capture_output=True, text=True, check=True).stdout
        m = re.search(r"align \S+ \S+: s1=(\d+) e1=(\d+) s2=(\d+) e2=(\d+) score=([0-9.]+)", out)
        al = tuple(int(v) for v in m.groups()[:4]) + (float(m.group(5)),)
        h = re.search(r"P\(bind\)=([0-9.]+).*steps=(\d+)\s+(.*)", out)
        pb, st, end = float(h.group(1)), int(h.group(2)), h.group(3).strip()
        prods = re.findall(r"-> product \S+\s+(\S+)", out)
        fm = re.search(r"final act=(\S+) pas=(\S+)", out)
        exact = sum(1 for p in prods if p == x)
        total = exact + sum(1 for q in fm.groups() if q == x)
        ok = pb > 0 and not end.startswith("ran out") and exact > 0 and total > 2
        if ok:
            passes += 1
            steps.append(st)
        else:
            k = "no product" if not prods else ("copy, no net gain" if exact else f"other product (len {','.join(str(len(p)) for p in prods[:3])})")
            what[k] = what.get(k, 0) + 1
    return pb, passes, (sum(steps) / len(steps) if steps else float("nan")), what, al


def main():
    a = sys.argv[1:]
    exe = a.pop(0)
    nseed, conds = 20, ["1111"]
    while a and a[0].startswith("--"):
        o = a.pop(0)
        if o == "--seeds":
            nseed = int(a.pop(0))
        elif o == "--conds":
            conds = a.pop(0).split(",")
    for k, arg in enumerate(a):
        name, x = arg.split("=", 1) if "=" in arg and not arg.startswith("=") and arg.index("=") < arg.find("$") else (f"c{k}", arg)
        cx = comp(x)
        anch = sw(cx, x, anchored=True)
        rival = sw(cx, x, forbid_diag_start=True)
        tag = re.search(r"\?([A-Z]+)>", x).group(1)  # the stop test's label (BLUBO, BLU, ...)
        t, ps = stop_profile(x, tag)
        mt = max(len(g) // (len(tag) + 2) for g in re.findall(r"(?:\?" + tag + ">)+", x))  # consecutive tests
        ps = [(r, p ** mt) for r, p in ps]
        pnf = math.prod(1 - p for _, p in ps)
        worst = sorted(ps, key=lambda v: -v[1])[:3]
        print(f"{name} len {len(x)}: {x}")
        print(f"  anchored (0,0) {anch:.3f}; best off-diagonal rival {rival:.3f}; margin {anch - rival:.3f}")
        print(f"  stop test ?{tag} x{mt}: P(no false stop over {len(ps)} body positions) = {pnf:.4f}; worst positions "
              + ", ".join(f"r={r} {x[r:r+len(tag)]} p={p:.4f}" for r, p in worst))
        for c in conds:
            pb, n, spc, what, al = react(exe, name, x, c, range(1, nseed + 1))
            print(f"  POINTERS {c}: alignment s1={al[0]} s2={al[2]} score={al[4]:.3f}; P(bind) {pb:.3f}; "
                  f"pass {n}/{nseed}; steps/copy {spc:.1f}; fails {what}")


if __name__ == "__main__":
    main()
