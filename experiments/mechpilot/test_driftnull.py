#!/usr/bin/env python3
"""Checks of driftnull.py's changes. usage: test_driftnull.py"""
import random, sys
sys.argv = ["x"]
import driftnull as D
rng = random.Random(1)
f, r, o = "$=?>LUA^AC", "$=?>LUA^BC$=K?>$DBLVBP%}OY", "$=?>$$ZBLVO^BQC$=?>$BLUO%}OYH"
ap = lambda op, x, y: D.apply(op, x, y, rng)
j = D.prepare(f, r, f + r)
assert j[0] == "parts" and ap(j, f, r) == f + r and ap(j, "$=?>$$ZBLUO^A", o) == "$=?>$$ZBLUO^A" + o          # a join carries over
cut = D.prepare(r, r, r[:10])
assert ap(cut, r, r) == r[:10] and o.startswith(ap(cut, o, o)) and len(ap(cut, o, o)) == round(10 / 26 * 29)
assert D.prepare(r, f, r.replace("K", "L")) == ("sub", 1, "K", "L") and D.prepare(f, r, r[:-1]) == ("del", 0, "Y", "Y") and D.prepare(r, r, r + "Q")[0] == "ins"
assert ap(("sub", 1, "K", "L"), r, f) == r.replace("K", "L") and ap(("sub", 1, "K", "L"), f, r) is None
two = r[:3] + "Q" + r[4:20] + "Z" + r[21:]                   # two changed symbols: rebuilt, and the length kept on another strand
assert ap(D.prepare(r, r, two), r, r) == two and len(ap(D.prepare(r, r, two), o, o)) == len(o)
for _ in range(3000):                                       # any child made of parts and symbols is rebuilt from its own parents
    x, y = ("".join(rng.choice("ABC$=?>^") for _ in range(rng.randrange(1, 60))) for _ in "ab")
    c = ""
    for _ in range(rng.randrange(1, 4)):
        s = rng.choice((x, y))
        i = rng.randrange(len(s))
        c += s[i:rng.randrange(i, len(s)) + 1] + rng.choice(("", "", "X"))
    op = D.prepare(x, y, c)
    if op[0] == "parts":
        got = "".join(z if isinstance(z, str) else (x if z[0] else y)[z[1]:z[2]] for z in op[1])
        assert got == c, (x, y, c, op)
print("ok")
