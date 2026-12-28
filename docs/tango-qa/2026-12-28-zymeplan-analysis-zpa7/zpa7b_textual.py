#!/usr/bin/env python3
"""ZPA Step 7, follow-up (Susan Stepney, 28 Dec 2026; exploratory). The textual form with Susan's further rulings:
  - ⊥ for the empty string (as in S&H 2021 and ZymeSpec);
  - in-place identity copies are KEPT: a strand's symbols copied back onto themselves become copies (^{c1}) in place,
    since overwriting matters under in vivo mutation (the ZPA5 ZymeTrack diagrams already draw them);
  - no nested indices: one subscript, the full decomposition in the start line;
  - no index when a strand is not divided: A, not A_1, unless there is an A_2.
Design level: the 33 SStr cases (paths from zpa6_textual.py; ZymePlan designs have no identity copies, so these
are unchanged apart from the labels). Code level: the in vivo examples of data/zpa5_examples.json re-run in vitro
(seed 1) with identity copies kept, checked against smol's final strings and products.
Typeset forms: HTML (sub/sup) for the page, Unicode (A₁, Bᶜ¹) for Discord.
Writes data/zpa7b_textual.json.   Usage: zpa7b_textual.py   (ends with "done")
"""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zpa6_textual as T  # noqa: E402
import zpa1_explore as E  # noqa: E402
import srl  # noqa: E402
import srl2_decompile as SDc  # noqa: E402
import zpa5_signature as G  # noqa: E402

SIDE = {1: "A", 0: "B"}
SUB = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")
SUP = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")
BOT = "⊥"


def natoms(path):
    return {s: 1 + max([a[1] for row in path for t in row for a in t if a[0] == s] + [-1]) for s in (0, 1)}


def tok(a, n, fmt):
    s, j, g = a
    ix = "" if n[s] == 1 else str(j + 1)
    if fmt == "html":
        return SIDE[s] + (f"<sub>{ix}</sub>" if ix else "") + (f"<sup>c{g}</sup>" if g else "")
    if fmt == "uni":
        return SIDE[s] + ix.translate(SUB) + (("ᶜ" + str(g).translate(SUP)) if g else "")
    return SIDE[s] + (f"_{ix}" if ix else "") + (f"^{{c{g}}}" if g else "")


def strand(t, n, fmt):
    return "+".join(tok(a, n, fmt) for a in t) if t else BOT


def row(r, n, fmt):
    return " , ".join(strand(t, n, fmt) for t in r)


def render(path, fmt):
    n = natoms(path)
    rows = [row(r, n, fmt) for r in path]
    ov = f"{strand(path[0][0], n, fmt)} ⋗ {strand(path[0][1], n, fmt)} → {row(path[-1], n, fmt)}"
    return rows, ov


def code_path_keep(A, B, ini, seed=1):
    """As zpa6_textual.code_path, but an in-place identity copy is kept: its symbols become copies in place."""
    b, al = E.run(A, B, seed)[ini]
    bind, _ = SDc.site(*al)
    acts, _ = srl.trace_actions(A, B, b["rows"], bind[1], bind[0])
    S = {1: [(1, i, 0) for i in range(len(A))], 0: [(0, i, 0) for i in range(len(B))]}
    Ls, rows, ident = [], [[list(S[1]), list(S[0])]], 0
    for a in acts:
        if a["kind"] == "wr":
            rs, rp, ws, wp, n = a["rs"], a["rp"], a["ws"], a["wp"], len(a["w"])
            ident += rs == ws and rp == wp
            for j in range(n):
                s, i, g = S[rs][rp + j]
                if wp + j < len(S[ws]):
                    S[ws][wp + j] = (s, i, g + 1)
                else:
                    S[ws].append((s, i, g + 1))
        elif a["kind"] == "cut":
            fs, fp = a["fs"], a["fp"]
            Ls.append(S[fs][fp:])
            S[fs] = S[fs][:fp]
        rows.append([list(S[1]), list(S[0])] + [list(x) for x in Ls])
    sym = {1: A, 0: B}
    word = lambda st: "".join(sym[s][i] for s, i, g in st)  # noqa: E731
    assert [word(S[1]), word(S[0]), [word(x) for x in Ls]] == \
        [b["final"].get(1, ""), b["final"].get(0, ""), [x for x in b["prods"] if x]]
    path, _ = T.textual(rows, {1: len(A), 0: len(B)})
    return path, ident, G.signature(A, B, acts, bind)


# ZPA5 in vivo examples (data/zpa5_examples.json, numbered from 1) -> the design they were checked against
EXAMPLES = {3: "release(A, B)", 2: "releaseall(B, A)", 1: "releaseall(A, B)", 6: "copyoff(B, A)",
            7: "retail(B, A)", 4: "regrow-over-onto(A, B), Z empty", 8: "autocopyoff(A, B)",
            9: "autocopyoff-run(A, B)", 10: "autocopyoff-over(A, B)", 14: "shed-regrow(A, B)"}

if __name__ == "__main__":
    D = json.load(open(os.path.join(HERE, "data", "zpa6_textual.json")))
    out = dict(designs=[], code=[])
    for d in D["designs"]:
        p = d["sstr"]
        h, ho = render(p, "html")
        u, uo = render(p, "uni")
        x, xo = render(p, "tex")
        out["designs"].append(dict(key=d["key"], use=d["use"], source=d["source"], html=h, html_overall=ho,
                                   uni=u, uni_overall=uo, tex=x, tex_overall=xo))
    EX = json.load(open(os.path.join(HERE, "data", "zpa5_examples.json")))
    for k, use in EXAMPLES.items():
        e = EX[k - 1]
        path, ident, sig = code_path_keep(e["A"], e["B"], e["initiator"])
        h, ho = render(path, "html")
        u, uo = render(path, "uni")
        out["code"].append(dict(example=k, design=use, founder=e["founder"], run=e["run"], side1=e["side1"],
                                side0=e["side0"], initiator=e["initiator"], lenA=len(e["A"]), lenB=len(e["B"]),
                                identity_copies=ident, signature=sig, html=h, html_overall=ho, uni=u,
                                uni_overall=uo))
        print(f"#{k} {use}: {ident} identity cop{'y' if ident == 1 else 'ies'}")
        print("   " + "\n   ".join(u))
    json.dump(out, open(os.path.join(HERE, "data", "zpa7b_textual.json"), "w"), ensure_ascii=False, indent=1)
    for d in out["designs"][:3]:
        print(d["use"], "|", " // ".join(d["uni"]), "|", d["uni_overall"])
    print("done")
