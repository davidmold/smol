#!/usr/bin/env python3
"""oe_scan.py OUT.tsv SRC [SRC ...] : Stepney & Hickinbotham (2024) reaction classes plus partner
conversion, for observed reactions at record points.

SRC is a C++ record file (out1_STEP.conf from the 2021 archive) or a smol checkpoint
(checkpoint_STEP.txt.gz, with species.tsv beside it). Observed reactions are the bound pairs
(active and passive sequences when their reaction began). The C++ files are read line by line:
the writer sometimes files a passive under the previous reaction header, so the k-th
REACTION_ACTIVE pairs with the k-th REACTION_PASSIVE (checked to be grid neighbours).

Each unique pair is reacted in vitro with the reaction engine (REACT, an identity-alphabet build of
the observer tool: mutation off, at most 1001 steps, the classes counted only if P(bind) > 0, as
their runReactionFP). Classes as in oe_classify.py (repl, parasitic, mutual, hypercycle), plus:

  conversion: the two inputs differ, and one of them ends the reaction as an exact copy of the
              other's starting sequence (the partner is rewritten in place). Gemini's "prion".

Written per source: nobs (observed reactions) and nobs-weighted counts of repl, parasitic,
mutual, hypercycle, conversion, and conversion reactions by class (conv_par, conv_mut,
conv_other).
"""
import gzip, json, os, re, subprocess, sys, collections, tempfile

REACT = os.environ.get("REACT", os.path.expanduser("~/observe-build/react_id"))
MAXSTEPS = os.environ.get("MAXSTEPS", "1001")


def pairs_conf(path):
    lines = open(path).read().splitlines()
    gx = gy = None
    acts, pas, pending, last = [], [], "", None
    for l in lines:
        w = l.split()
        if not w:
            continue
        if w[0] == "GRIDX": gx = int(w[1])
        elif w[0] == "GRIDY": gy = int(w[1])
        elif w[0].startswith("###############"):
            seq = w[2] if len(w) > 2 else ""
            if last == "pas" and pas[-1][1] is None:
                pas[-1][1] = seq
            else:
                pending = seq
        elif w[0] == "REACTION_ACTIVE":
            acts.append([w, pending]); pending = ""
        elif w[0] == "REACTION_PASSIVE":
            pas.append([w, None])
        if w[0] in ("REACTION_ACTIVE", "REACTION_PASSIVE", "AGENT", "GRIDPOS"):
            last = {"REACTION_ACTIVE": "act", "REACTION_PASSIVE": "pas"}.get(w[0], "other")
    assert len(acts) == len(pas)
    g = lambda t: (int(t[t.index("grid:") + 1]), int(t[t.index("grid:") + 2]))
    out = collections.Counter()
    for (aw, a0), (pw, p0) in zip(acts, pas):
        (ax, ay), (px, py) = g(aw), g(pw)
        assert max(min((ax - px) % gx, (px - ax) % gx), min((ay - py) % gy, (py - ay) % gy)) == 1
        if a0 and p0:
            out[(a0, p0)] += 1
    return out


SPECIES = {}


def pairs_ckpt(path):
    d = os.path.dirname(path)
    if d not in SPECIES:
        sp = {}
        for name in ("species.tsv", "species.tsv.gz"):
            p = os.path.join(d, name)
            if os.path.exists(p):
                for l in (gzip.open(p, "rt") if name.endswith(".gz") else open(p)):
                    t = l.rstrip("\n").split("\t")
                    if t and t[0].isdigit():
                        sp[int(t[0])] = t[4]
        SPECIES[d] = sp
    sp = SPECIES[d]
    out = collections.Counter()
    with gzip.open(path, "rt") as f:
        inmols = False
        for l in f:
            w = l.split()
            if not inmols:
                inmols = bool(w) and w[0] == "MOLS"
                continue
            if not w or not w[0].isdigit():
                break
            if w[5] == "A":
                out[(sp[int(w[7])], sp[int(w[8])])] += 1
    return out


def react_all(pairs):
    pairs = list(pairs)
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        for a, b in pairs:
            f.write(f"{a} {b}\n")
        fn = f.name
    out = subprocess.run([REACT, "--pairs", fn, "--maxsteps", MAXSTEPS], capture_output=True, text=True).stdout.splitlines()
    os.unlink(fn)
    res = {}
    for (a, b), line in zip(pairs, out):
        d = json.loads(line)
        if d.get("error") or d["bind_probability"] <= 0:
            res[(a, b)] = (a, b, "", False)
            continue
        fa, fp = d["final_active"], d["final_passive"]
        oa, ob = (fa, fp) if d["active"] == "A" else (fp, fa)  # outputs in (a, b) order
        prod = d["released"][0] if d["released"] else ""
        res[(a, b)] = (oa or "", ob or "", prod, True)
    return res


def classify(P):
    need = set()
    for a, b in P:
        need |= {(a, b), (b, a), (a, a), (b, b)}
    R = react_all(need)

    def pw(a, b):
        oa, ob, prod, ok = R[(a, b)]
        inp = 2 if a == b else 1
        outs = [oa, ob, prod]
        return sum(x == a for x in outs) > inp, sum(x == b for x in outs) > inp, (a != b and ok and (ob == a or oa == b))

    tot = collections.Counter()
    for (a, b), n in P.items():
        r1, r2, conv = pw(a, b)
        rep = r1 or r2
        if a == b:
            par, mut, hyp = False, rep, False
        else:
            f1, f2, _ = pw(b, a)
            par = (r2 and not (r1 or f2)) or (r1 and not (r2 or f1))
            mut = (r2 or f1) and (r1 or f2)
            hyp = mut and not any(pw(a, a)[:2]) and not any(pw(b, b)[:2])
        tot["nobs"] += n
        for k, v in (("repl", rep), ("parasitic", par), ("mutual", mut), ("hypercycle", hyp), ("conversion", conv)):
            tot[k] += n * v
        if conv:
            tot["conv_par" if par else "conv_mut" if mut else "conv_other"] += n
    return tot


if __name__ == "__main__":
    out, srcs = sys.argv[1], sys.argv[2:]
    cols = ["nobs", "repl", "parasitic", "mutual", "hypercycle", "conversion", "conv_par", "conv_mut", "conv_other"]
    with open(out, "w") as f:
        f.write("source\tstep\t" + "\t".join(cols) + "\n")
        for s in srcs:
            step = int(re.search(r"_(\d+)\.(conf|txt\.gz)$", s).group(1))
            P = pairs_conf(s) if s.endswith(".conf") else pairs_ckpt(s)
            t = classify(P) if P else collections.Counter()
            f.write(f"{os.path.dirname(s)}\t{step}\t" + "\t".join(str(t[c]) for c in cols) + "\n")
            f.flush()
