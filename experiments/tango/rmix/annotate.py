#!/usr/bin/env python3
"""Positions of pointer toggles (^B toggles R, ^A I, ^C W, any other ^X F) and >B (R to F) in each
molecule of seqs.txt, and a diff against the original founder (difflib opcodes on the strings).

    annotate.py seqs.txt
"""
import difflib, sys

FOUNDER = "WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$BLUBO^B>C$=?>$$BLUBO%}OYHOB"


def marks(s):
    out = []
    for i in range(len(s) - 1):
        a, b = s[i], s[i + 1]
        if a == "^":
            out.append(f"^{b}@{i}" + {"B": "(R)", "A": "(I)", "C": "(W)"}.get(b, "(F)"))
        elif a == ">" and b == "B":
            out.append(f">B@{i}")
    return " ".join(out) or "-"


def diff(s):
    m = difflib.SequenceMatcher(None, FOUNDER, s, autojunk=False)
    parts = []
    for tag, i1, i2, j1, j2 in m.get_opcodes():
        if tag == "equal":
            parts.append(f"={FOUNDER[i1:i2]}[f{i1}-{i2 - 1}]")
        elif tag == "delete":
            parts.append(f"-{FOUNDER[i1:i2]}")
        elif tag == "insert":
            parts.append(f"+{s[j1:j2]}")
        else:
            parts.append(f"{FOUNDER[i1:i2]}->{s[j1:j2]}")
    return " ".join(parts)


print("founder", FOUNDER, len(FOUNDER), marks(FOUNDER), sep="\t")
for l in open(sys.argv[1]):
    _, name, s = l.split()
    print(name, s, len(s), marks(s), sep="\t")
    print("", "diff vs founder: " + diff(s), sep="\t")
