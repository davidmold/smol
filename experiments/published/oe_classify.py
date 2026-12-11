#!/usr/bin/env python3
"""oe_classify.py CONF [CONF ...] : the reaction classification of Stepney & Hickinbotham (2024),
reimplemented with smol's engine (the applet's native CLI), for comparison with their rprops.

For each record-point .conf: the observed reactions (active, passive) from the '###' lines; each
unique pair is reacted in vitro (mutation off, run only if P(bind) > 0, as their runReactionFP).
Pairwise properties as in Rstringmol R/reaction_type.R:
  Repl1: copies of act among {act out, pas out, product} > inputs (1, or 2 if act == pas)
  Repl2: the same for pas;  biolRep = Repl1 or Repl2;  SelfReplicator = biolRep and act == pas
Network properties (act != pas): the flip reaction (pas, act) is run too, and
  Parasite1 = Repl1 and not (Repl2 or flip.Repl1);  Parasite2 = Repl2 and not (Repl1 or flip.Repl2)
  Mutual = (Repl2 or flip.Repl1) and (Repl1 or flip.Repl2);  for act == pas: Mutual = SelfReplicator
  Hypercycle = Mutual and neither act nor pas self-replicates.
Product = the first molecule released (theirs: the head of the product list).
Prints per file: reactions observed, and nobs-weighted counts of biolRep, Parasite, Mutual,
Hypercycle, and toggles (sum over unique pairs of '^' executions, as their ctogg column).
"""
import json, os, subprocess, sys, functools, collections

MAXSTEPS = int(os.environ.get("MAXSTEPS", "1001"))  # their in-vitro limit: count <= 1000
CLI = os.environ.get("CLI", os.path.expanduser("~/projects/smol-applet/web/applet/wasm/target/release/examples/cli"))


@functools.lru_cache(maxsize=None)
def react(a, b):
    out = subprocess.run([CLI], input=f"{a}\n{b}\n1\n{MAXSTEPS}\n0\n", capture_output=True, text=True).stdout
    d = json.loads(out)
    if d.get("error") or d["pbind"] <= 0:
        return a, b, "", 0
    if d["active"] == "A":
        ma, mp = d["final_active"], d["final_passive"]
    else:  # B became active: report outputs in (a, b) order
        ma, mp = d["final_passive"], d["final_active"]
    prod = d["products"][0] if d["products"] else ""
    togg = sum(1 for s in d["trace"] if s.get("op") == "^")
    return ma, mp, prod, togg


def pairwise(a, b):
    ma, mp, prod, togg = react(a, b)
    inp = 2 if a == b else 1
    outs = [ma, mp, prod]
    r1 = sum(x == a for x in outs) > inp
    r2 = sum(x == b for x in outs) > inp
    return r1, r2, togg


@functools.lru_cache(maxsize=None)
def selfrep(a):
    r1, r2, _ = pairwise(a, a)
    return r1 or r2


def classify(a, b):
    r1, r2, togg = pairwise(a, b)
    rep = r1 or r2
    if a == b:
        return dict(rep=rep, par=False, mut=rep, hyp=False, togg=togg)
    f1, f2, _ = pairwise(b, a)
    par = (r2 and not (r1 or f2)) or (r1 and not (r2 or f1))
    mut = (r2 or f1) and (r1 or f2)
    hyp = mut and not selfrep(a) and not selfrep(b)
    return dict(rep=rep, par=par, mut=mut, hyp=hyp, togg=togg)


def pairs(conf):
    seqs, out = [], collections.Counter()
    with open(conf) as f:
        for line in f:
            if line.startswith("###############"):
                seqs.append(line.split()[2] if len(line.split()) > 2 else "")
                if len(seqs) == 2:
                    out[(seqs[0], seqs[1])] += 1
                    seqs = []
            elif line.startswith("%%% REACTION"):
                seqs = []
    return out


if __name__ == "__main__":
    print("file\tnobs\tunique\trepl\tparasitic\tmutual\thypercycle\ttoggles")
    for conf in sys.argv[1:]:
        P = pairs(conf)
        tot = collections.Counter()
        for (a, b), n in P.items():
            c = classify(a, b)
            for k in ("rep", "par", "mut", "hyp"):
                tot[k] += n * c[k]
            tot["togg"] += c["togg"]
        print(f"{os.path.basename(conf)}\t{sum(P.values())}\t{len(P)}\t{tot['rep']}\t{tot['par']}\t{tot['mut']}\t{tot['hyp']}\t{tot['togg']}", flush=True)
