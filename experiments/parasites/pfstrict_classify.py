#!/usr/bin/env python3
"""Classify the reclassified (lax pass, strict fail) species by how their self-reaction fails.

    pfstrict_classify.py SMOLREACT [--compat] [--min PEAK] OUT_TSV [OUT_TSV ...]

OUT_TSV: pfstrict_impact.py's per-run lists (id, born, peak, peak_step, seq). For every species
with peak >= --min (default 20): smol-react SEQ with itself (MAXSTEPS 5000, --final; --compat for
the old-rules runs), then the copies of the sequence among final active, final passive and
products, and a class:
  pas_destroyed  passive left empty (e.g. ^%: the whole partner cut off and released)
  pas_changed    passive altered but not destroyed
  act_changed    active (the copier) altered: shorter, longer or different
  act_destroyed  active left empty
  both_changed   active and passive both altered
  passes         smol-react's reaction (its own random draws) gives > 2 copies after all
  no_copy        no exact product in smol-react's reaction
Prints per run: species and summed peak molecules per class; then the pooled totals.
"""
import os, subprocess, sys, tempfile
from collections import Counter


def react_self(binary, seq, compat):
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write(f"R x {seq}\n")
        name = f.name
    out = subprocess.run([binary, name, "5000", "--final"] + (["--compat"] if compat else []),
                         capture_output=True, text=True, check=True).stdout.splitlines()
    os.unlink(name)
    prods, act, pas = [], None, None
    for l in out:
        s = l.strip()
        if s.startswith("-> product"):
            prods.append(s.split()[-1])
        elif s.startswith("final"):
            p = s.split()
            act, pas = p[1][4:], p[2][4:]
    return prods, act, pas


def classify(seq, prods, act, pas):
    n = sum(q == seq for q in prods) + (act == seq) + (pas == seq)
    if n > 2:
        return "passes"
    if not any(q == seq for q in prods):
        return "no_copy"
    if act != seq and pas != seq:
        return "both_changed"
    if pas == "-":
        return "pas_destroyed"
    if pas != seq:
        return "pas_changed"
    if act == "-":
        return "act_destroyed"
    return "act_changed"


def main():
    a = sys.argv[1:]
    binary = a.pop(0)
    compat = "--compat" in a
    if compat:
        a.remove("--compat")
    mn = 20
    if "--min" in a:
        i = a.index("--min"); mn = int(a[i + 1]); del a[i:i + 2]
    classes = ["pas_destroyed", "pas_changed", "act_changed", "act_destroyed", "both_changed", "passes", "no_copy"]
    tot_n, tot_m = Counter(), Counter()
    print("run\t" + "\t".join(classes) + "\t(species / summed peak molecules)")
    for f in a:
        cn, cm = Counter(), Counter()
        for l in open(f).read().splitlines()[1:]:
            i, born, peak, st, seq = l.split("\t")
            if int(peak) < mn:
                continue
            c = classify(seq, *react_self(binary, seq, compat))
            cn[c] += 1; cm[c] += int(peak)
        tot_n.update(cn); tot_m.update(cm)
        print(os.path.basename(f)[:-4] + "\t" + "\t".join(f"{cn[c]}/{cm[c]}" for c in classes), flush=True)
    print("TOTAL\t" + "\t".join(f"{tot_n[c]}/{tot_m[c]}" for c in classes))


if __name__ == "__main__":
    main()
