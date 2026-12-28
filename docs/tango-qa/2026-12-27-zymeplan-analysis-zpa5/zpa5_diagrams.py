#!/usr/bin/env python3
"""ZPA Step 5 (Susan Stepney, 27 Dec 2026; exploratory). Diagrams of the new designs of zpa5_designs.txt:
  SStr diagrams (the abstract picture of a ZymePlan stage; zpa4_sstr.parts_figure, unchanged), sstr_<key>.png/svg;
  ZymeTrack diagrams (Susan's ZPA5 name for composite variant B: code-level CEP with SStr strips and the opcode rim;
  zpa4_composite.composite, unchanged) of the in vivo example of each design (data/zpa5_examples.json), zt_<key>.png/pdf.
Both write into the ZPA5 page folder. Usage: zpa5_diagrams.py   (ends with "done")
"""
import inspect, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zpa4_sstr as S4  # noqa: E402
import zpa4_composite as C  # noqa: E402
import zpa5_designs as D5  # noqa: E402
import zpa1_explore as E  # noqa: E402
import exec_paths_compressed as cep  # noqa: E402

OUT = os.path.join(HERE, "..", "smol-pages", "docs", "tango-qa", "2026-12-27-zymeplan-analysis-zpa5")
S4.OUT = C.OUT = OUT
S4.DEFS = D5.DEFS
for ln in D5.TEXT.replace("\n  ", " ").splitlines():
    if "≜" in ln and not ln.startswith("--"):
        head, body = ln.split("≜", 1)
        S4.BODY[head.split("(")[0].strip()] = [s.strip() for s in body.split(" ; ")]

# key -> (use, title, A layout, B layout, given, note)
SSTR = {
    "releaseall-A": ("releaseall(A, B)", "releaseall(A, B): the pair comes apart; all of A is released unchanged",
                     [("A", 5)], [("B", 4)], {}, "A is left empty (destroyed); its released copy is the same string"),
    "releaseall-B": ("releaseall(B, A)", "releaseall(B, A): the pair comes apart; all of B is released unchanged",
                     [("A", 5)], [("B", 4)], {}, ""),
    "release": ("release(A, B)", "release(A, B): A is cut after its head H; its tail T is released",
                [("H", 3), ("T", 3)], [("B", 4)], {"H": ["H"]}, ""),
    "copyoff-BA": ("copyoff(B, A)", "copyoff(B, A): A's copy is written onto B's end and released (mirror of copyoff)",
                   [("A", 5)], [("P", 2)], {}, ""),
    "retail-BA": ("retail(B, A)", "retail(B, A): A's tail T is released; all of B is copied onto A's new end "
                                  "(mirror of retail)", [("K", 3), ("T", 2)], [("B", 2)], {"K": ["K"]}, ""),
    "regrow-over-onto-Z0": ("regrow-over-onto(A, B)", "regrow-over-onto(A, B) with Z empty: B's E over A's last "
                            "symbol U; all of A copied onto B's end, released", [("S", 4), ("U", 1)],
                            [("E", 1), ("D", 3)], {"E": ["E"], "Z": [], "V": ["S"]}, "A = Z + S = V + U, Z empty"),
    "autocopyoff": ("autocopyoff(A, B)", "autocopyoff(A, B): A copies itself onto its own end and releases the copy",
                    [("A", 5)], [("B", 4)], {}, "B only binds"),
    "autocopyoff-run": ("autocopyoff-run(A, B)", "autocopyoff-run(A, B): as autocopyoff, but the copy runs on into "
                        "its own first symbol E", [("E", 1), ("D", 4)], [("B", 4)], {"E": ["E"]},
                        "the released copy ends with E'', a copy of the copy of E"),
    "autocopyoff-over": ("autocopyoff-over(A, B)", "autocopyoff-over(A, B): the copy starts over A's last symbol U "
                         "and runs on into its own first symbol E", [("E", 1), ("S", 3), ("U", 1)], [("B", 4)],
                         {"V": ["E", "S"], "E": ["E"]}, "A = V + U, V = E + S: A loses U"),
    "autocopyoffpart": ("autocopyoffpart(A, B)", "autocopyoffpart(A, B): A copies its part S onto its own end and "
                        "releases it", [("J", 1), ("S", 3), ("K", 1)], [("B", 4)],
                        {"J": ["J"], "S": ["S"], "K": ["K"]}, ""),
    "autocopyoff-shed": ("autocopyoff-shed(A, B)", "autocopyoff-shed(A, B): A copies itself onto its own end; the "
                         "cut falls after its head H, so its last symbols U go with the copy",
                         [("H", 4), ("U", 1)], [("B", 4)], {"H": ["H"]}, ""),
    "shed-regrow": ("shed-regrow(A, B)", "shed-regrow(A, B): A releases its tail T, then copies its head H onto its "
                    "own end", [("H", 3), ("T", 3)], [("B", 4)], {"H": ["H"]}, "with T = H (a dimer) A is unchanged"),
}
USE = {k: v[0] for k, v in SSTR.items()}
S4.SCHEM = {k: v[1:] for k, v in SSTR.items()}
# parts_figure builds the use as "<name>(A, B)"; take it from USE instead (mirrors and keys with suffixes)
src = inspect.getsource(S4.parts_figure)
src = src.replace('name = key.split("-alt")[0]\n    use = f"{name}(A, B)"', 'use = USE[key]\n    name = use.split("(")[0]')
src_s = inspect.getsource(S4.schematic).replace('name = key.split("-alt")[0]', 'name = USE[key].split("(")[0]')
ns = vars(S4)
ns["USE"] = USE
exec(compile(src, S4.__file__, "exec"), ns)
exec(compile(src_s, S4.__file__, "exec"), ns)
# Susan, ZPA5: the composite (variant B) is now "the ZymeTrack diagram"; retitle it
src_c = inspect.getsource(C.composite).replace(
    'f"Composite diagram (variant {variant}): ZymeTrack (CEP), code level, with schematic strings (SStr). {title}."',
    'f"ZymeTrack diagram, code level (CEP with schematic strings, SStr). {title}."')
assert "ZymeTrack diagram, code level" in src_c
exec(compile(src_c, C.__file__, "exec"), vars(C))

EX = json.load(open(os.path.join(HERE, "data", "zpa5_examples.json")))
# key -> (example number, title, side-1 layout, side-0 layout)
ZT = {
    "autocopyoff": (8, "autocopyoff(A, B), sr4 founder runs", [("A", 0, None)], [("B", 0, None)]),
    "autocopyoff-run": (9, "autocopyoff-run(A, B), sr4", [("E", 0, 1), ("D", 1, None)], [("B", 0, None)]),
    "autocopyoff-over": (10, "autocopyoff-over(A, B), sr4", [("E", 0, 1), ("S", 1, 44), ("U", 44, None)],
                         [("B", 0, None)]),
    "shed-regrow": (14, "shed-regrow(A, B), sr4 (A is a dimer H + H)", [("H", 0, 42), ("T", 42, None)],
                    [("B", 0, None)]),
    "release": (3, "release(A, B), orig", [("H", 0, 10), ("T", 10, None)], [("B", 0, None)]),
    "releaseall-B": (2, "releaseall(B, A), orig", [("A", 0, None)], [("B", 0, None)]),
    "copyoff-BA": (6, "copyoff(B, A), orig", [("A", 0, None)], [("P", 0, None)]),
    "retail-BA": (7, "retail(B, A), orig, B initiating", [("K", 0, 27), ("T", 27, None)], [("B", 0, None)]),
    "regrow-over-onto-Z0": (4, "regrow-over-onto(A, B) with Z empty, orig", [("S", 0, 35), ("U", 35, None)],
                            [("E", 0, 1), ("D", 1, None)]),
}


def example_case(key):
    k = ZT[key][0]
    e = EX[k - 1]
    A, B = e["A"], e["B"]
    b, al = E.run(A, B, 1)[e["initiator"]]
    rows = b["rows"]
    got = [b["final"].get(1, ""), b["final"].get(0, ""), [x for x in b["prods"] if x]]
    assert got == [e["outcome"][0], e["outcome"][1], list(e["outcome"][2])], key
    prods, pi = [], iter(got[2])
    for i in range(1, len(rows)):
        for sd, c in ((1, 10), (0, 11)):
            if rows[i][c] < rows[i - 1][c]:
                prods.append(dict(seq=next(pi), row=i, side=sd, x0=rows[i][c]))
    for sq in pi:
        prods.append(dict(seq=sq, row=len(rows) - 1, side=rows[-1][8], x0=rows[-1][9]))
    same = " (self-reaction)" if A == B else ""
    return dict(key=key, cond="I2R2W2F2", head=f"Code level: {e['founder']} {e['run']}, species {e['side1']} ⋗ "
                f"{e['side0']}{same}",
                head2=f"side 1 ({len(A)}), side 0 ({len(B)}); {e['initiator']} initiating; P(bind) {b['p']:.3f}; "
                      f"{len(rows)} steps; seed 1; {e['n']:,} products of this class from this pair in vivo",
                rows=rows, segs=cep.segments(rows), initial={"side1": A, "side0": B},
                final={"side1": got[0], "side0": got[1]}, prods=prods)


class Shim:
    code_case = staticmethod(example_case)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    res = dict(sstr=[], zymetrack=[])
    for key in SSTR:
        p = S4.parts_figure(key)
        res["sstr"].append(p)
        print("SStr", key, "| result:", " ; ".join(p["result"]), flush=True)
    C.Z3 = Shim
    C.CASES = {k: (v[1], k, v[2], v[3]) for k, v in ZT.items()}
    for key in ZT:
        r = C.composite(key, "B")
        for ext in ("png", "pdf"):
            os.replace(os.path.join(OUT, f"compB_{key}.{ext}"), os.path.join(OUT, f"zt_{key}.{ext}"))
        res["zymetrack"].append(r)
        print("ZymeTrack", key, "| steps", r["steps"], "| products", [len(x) for x in r["products"]], flush=True)
    json.dump(res, open(os.path.join(HERE, "data", "zpa5_diagrams.json"), "w"), ensure_ascii=False, indent=1)
    print("done")
