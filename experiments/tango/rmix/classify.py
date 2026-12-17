#!/usr/bin/env python3
"""Classify survey.py's executors by in-vitro traces (trace.py: POINTERS 2222, mutation off).

For each executor E: trace E with itself (seeds 1-3). Class from the first exact copy of E:
  pas   - every product symbol read from the passive's strand (partner-copier)
  act   - every product symbol read from the active's strand (self-copier)
  cut   - some or all of the product was not written in the reaction (a piece of a reactant cut loose,
          e.g. a dimer's half or the whole active cut at 0; not a copy)
  none  - no exact copy of E with itself
If E's most frequent arena partner is another species, trace that pair too (seed 1) and report
which reactant the product equals and which strand it was read from. Executors with no self copy
take their class from that pair (pas, act or cut, by where the copy of E or of the partner was read).

Per world: copy-weighted shares of the executors' exact copies by class (an executor's copies with
I '-', no copy instruction, count as cut releases whatever its class); world call: partner-copying if
the passive share >= 0.8 of classified copies, self-copying if the active share >= 0.8, else mixed.

    classify.py SMOL_REACT survey_out.tsv > classify_out.txt
"""
import collections, re, subprocess, sys

react, path = sys.argv[1:3]
TRACE = [sys.executable, __file__.replace("classify.py", "trace.py")]


def run(seq, seed, partner=None):
    a = TRACE + [react, "E", seq, str(seed)] + ([partner] if partner else [])
    out = subprocess.run(a, capture_output=True, text=True, timeout=120, check=True).stdout
    prods = []
    for blk in re.split(r"\n   product \d+: ", out)[1:]:
        head, *rest = blk.split("\n")
        what = "E" if "= E (exact" in head else ("partner" if "= the partner (exact" in head else "other")
        srcs = {("cut" if nw else m) for m, nw in re.findall(r"read from the (\w+)( \(not written)?", blk)}
        prods.append((what, "cut" if "cut" in srcs else (srcs.pop() if len(srcs) == 1 else "+".join(sorted(srcs)))))
    act = re.search(r"act=(\S+)\]", out)
    return prods, (act.group(1) if act else "?"), sum(1 for l in out.splitlines() if l.startswith("     step"))


rows = [l.rstrip("\n").split("\t") for l in open(path)][1:]
H = "world rank exec k tot no_exec cum I R partner partner_k arena_pas arena_act seq partner_seq".split()
worlds = collections.OrderedDict()
for r in rows:
    if len(r) >= len(H):
        worlds.setdefault(r[0], []).append(dict(zip(H, r)))

summary = collections.Counter()
for w, ex in worlds.items():
    tot, noexec = int(ex[0]["tot"]), int(ex[0]["no_exec"])
    print(f"== {w}: {len(ex)} executors cover {float(ex[-1]['cum']):.3f} of {tot} exact copies "
          f"({noexec / tot:.3f} with I mixed or none, attributed to the active)", flush=True)
    share = collections.Counter()
    for e in ex:
        cls = []
        for sd in (1, 2, 3):
            prods, _, nsw = run(e["seq"], sd)
            ok = [s for what, s in prods if what == "E"]
            cls.append((ok[0] if ok else "none", nsw))
        c = cls[0][0]
        if len(set(cls)) > 1:
            c += "?seeds" + "/".join(x for x, _ in cls)
        pair = ""
        if e["partner"] != e["exec"]:
            pprods, act, _ = run(e["seq"], 1, e["partner_seq"])
            pe = [(what, s) for what, s in pprods if what in ("E", "partner")]
            pair = (f"with partner {e['partner_seq']} ({e['partner_k']}/{e['k']}, active "
                    f"{act}): "
                    + (", ".join(f"copy of {what} read from {s}" for what, s in pe) or "no exact copy"))
            if c == "none" and pe:
                c = pe[0][1] + "(pair)"
        base = c.split("(")[0].split("?")[0]
        # copies made with no copy instruction (I '-') are cut releases whatever the trace class
        nd = sum(int(x[1:]) for x in e["I"].split(",") if x.startswith("-"))
        share["cut"] += nd
        share[base if base in ("pas", "act", "cut") else "none"] += int(e["k"]) - nd
        print(f"   {e['rank']:>2} {e['seq']} k={e['k']} cum={e['cum']} I={e['I']} R={e['R']} self: {c}"
              f" (R switches {cls[0][1]}); arena diff-partner pas/act {e['arena_pas']}/{e['arena_act']}"
              + (f"; {pair}" if pair else ""), flush=True)
    cl = share["pas"] + share["act"]
    pp = share["pas"] / cl if cl else float("nan")
    call = "partner-copying" if cl and pp >= 0.8 else ("self-copying" if cl and pp <= 0.2 else ("mixed" if cl else "no copiers"))
    summary[call] += 1
    k = sum(int(e["k"]) for e in ex)
    print(f"   world: of the executors' {k} exact copies: partner-copiers {share['pas'] / k:.3f}, self-copiers "
          f"{share['act'] / k:.3f}, cut releases {share['cut'] / k:.3f}, unclassified {share['none'] / k:.3f}; "
          f"partner share of copiers {pp:.3f} -> {call}")
    print(f"WORLD\t{w}\t{len(ex)}\t{float(ex[-1]['cum']):.3f}\t{noexec / tot:.3f}\t{share['pas'] / k:.3f}\t"
          f"{share['act'] / k:.3f}\t{share['cut'] / k:.3f}\t{share['none'] / k:.3f}\t{pp:.3f}\t{call}", flush=True)
print("SUMMARY", dict(summary))
