#!/usr/bin/env python3
"""Compile a classic Stringmol replicator into a language of docs/language_search.md.

    langc.py CODE SEQ           print SEQ compiled into language CODE (four digits C A K O)
    langc.py --refs [CODES...]  every reference (designs/base.conf seed, e57 e21 e32 e36 from
                                designs/evolved.txt) in every language (or the given ones), as
                                lines "CODE NAME SEQ" (the input of smol-screen)
    langc.py --explain          the rewrites applied to each reference, for the record

Rewrites (section 2), in this order:
  L_COPY 0: each copy loop `$=?>` becomes `$=` (the coarse `=` copies the whole template; the `$`
            that followed the loop, which the `?` skip used to land on, is kept);
  L_COPY 2: each `=` becomes `=+B+C` (fine `=` writes one symbol; `+B`, `+C` advance R and W);
  L_ARGS 1: each letter argument of `^`, `>` and `+` becomes its block's interior letter: the
            target is kept (classic `^`/`+`: A = I, B = R, C = W, other letters F; `>`: B = R,
            C = W, other letters I), written B (I), J (R), P (W), V (F). Non-letter arguments
            (the `$` of `>$`) are left alone.
L_LABEL and L_ORDER need no rewrite.
"""
import os
import sys

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
INTERIOR = {"I": "B", "R": "J", "W": "P", "F": "V"}
LETTERS = set("ABCDEFGHIJKLMNOPQRSTUVWXYZ")


def classic_target(op, a):
    if op == ">":
        return {"B": "R", "C": "W"}.get(a, "I")
    return {"A": "I", "B": "R", "C": "W"}.get(a, "F")


def compile_seq(code, seq):
    c, a = int(code[0]), int(code[1])
    s = seq
    if c == 0:
        n = s.count("$=?>")
        s = s.replace("$=?>", "$=")
        if s.count("=") != n:
            raise ValueError(f"{seq}: a `=` outside a `$=?>` loop (rewrite by hand)")
    elif c == 2:
        s = s.replace("=", "=+B+C")
    if a == 1:
        out = list(s)
        for i in range(len(out) - 1):
            if out[i] in "^>+" and out[i + 1] in LETTERS:
                out[i + 1] = INTERIOR[classic_target(out[i], out[i + 1])]
        s = "".join(out)
    return s


def references():
    refs = []
    for line in open(os.path.join(ROOT, "designs/base.conf")):
        if line.startswith("AGENT"):
            refs.append(("seed", line.split()[1]))
            break
    want = ["e57", "e21", "e32", "e36"]
    ev = {}
    for line in open(os.path.join(ROOT, "designs/evolved.txt")):
        f = line.split()
        if len(f) == 3:
            ev[f[1]] = f[2]
    refs += [(n, ev[n]) for n in want]
    return refs


def all_codes():
    return [f"{c}{a}{k}{o}" for c in range(3) for a in range(2) for k in range(3) for o in range(2)]


def main(argv):
    if len(argv) >= 2 and argv[1] == "--refs":
        codes = argv[2:] or all_codes()
        for code in codes:
            for name, seq in references():
                print(code, name, compile_seq(code, seq))
    elif len(argv) == 2 and argv[1] == "--explain":
        for name, seq in references():
            print(f"{name}: {seq}")
            print(f"  loops `$=?>`: {seq.count('$=?>')}, `=` total: {seq.count('=')}")
            for code in ["0010", "2010", "1110", "0110", "2110"]:
                print(f"  {code}: {compile_seq(code, seq)}")
    elif len(argv) == 3:
        print(compile_seq(argv[1], argv[2]))
    else:
        print(__doc__)
        sys.exit(1)


if __name__ == "__main__":
    main(sys.argv)
