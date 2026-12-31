#!/usr/bin/env python3
"""Admin Steps 4-5 (Susan Stepney, 30 Dec 2026): figures for the language book zyme/zyme.tex (exploratory).

1. Schema diagrams (the ZymePlan assertion bars), drawn from the ZymePlan interpreter zymeplan_zp15.py:
   one row per schema line of a final stage, subunits as bars (blue from A, orange from B; hatched: a copy,
   cross-hatched: a copy of a copy), with the pointers R, W, F marked where the symbolic execution has them when
   the line is asserted; the actions that led to the row are its label.
   Cases: copyoff, virulent and recopy (final stages), from zymeplan_examples_zp15.txt.
2. ZymeTrack diagrams (the composite of zpa4_composite.composite, variant B, redrawn here without its text header,
   with the panels titled by strand) of the ZymeCode that zymecode_zp21.py compiles for the same three reactions, run in the real smol-react (classic, mutation off,
   seed 1): copyoff X ⋗ Y, the parasite table's Y ⋗ X (virulent), and recopy X ⋗ Y.
IDE Step 6: parameters renamed X ⋗ Y (X executing), and the parasite table's strands are X and Y.
Writes zyme/fig/*.pdf and *.png. Usage: zyme_figs.py   (ends with "done")
"""
import json, os, sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zymeplan_zp15 as Z  # noqa: E402
import zymecode_zp21 as ZC  # noqa: E402

OUT = os.path.join(HERE, "zyme", "fig")
ACOL = ["#9ecae1", "#4f9fd1", "#c6dbef"]
BCOL = ["#fdae6b", "#f47a2a", "#fdd0a2"]
HATCH = [None, "////", "xxxx"]
PCOL = {"R": "#1f77b4", "W": "#d62728", "F": "#2ca02c"}
EX = open(os.path.join(HERE, "zymeplan_examples_zp15.txt"), encoding="utf-8").read()


def mt(html):
    """HTML sub/superscripts as matplotlib mathtext."""
    return (html.replace("<sub>", "$_{").replace("</sub>", "}$").replace("<sup>", "$^{").replace("</sup>", "}$")
            .replace("}$$^{", "}^{").replace("}$$_{", "}_{"))


def hat(text):
    """IDE Step 7: the pointer letters R, W, F as pointers (typewriter with a hat), as in the book."""
    import re
    return re.sub(r"(?<![A-Za-z0-9$\\{])([RWF])(?![A-Za-z0-9_.^}])", r"$\\widehat{\\mathtt{\1}}$", text)


def final_stage(name):
    for d in Z.parse(EX):
        if d["kind"] == "def" and d["name"] == name:
            return d, d["chain"][-1]
    raise KeyError(name)


def schema_figure(name, widths, fname):
    d, sg = final_stage(name)
    strands = d["params"] or ["A", "B"]
    steps = sg["steps"]
    rows, label = [], []
    first = next(k for k, s in enumerate(steps) if s["kind"] == "sstr")
    for k, s in enumerate(steps):
        if s["kind"] != "sstr":
            if k > first and s["kind"] not in ("sem", "req"):
                label.append(hat(mt(Z.step_text(s, "html"))))
            continue
        _, iss, st = Z.run_stage(dict(sg, steps=steps[:k + 1]), strands, name)
        assert not iss, iss
        ptr = {}
        for X in "RWF":
            sd = st.side[X]
            v = st.pos[X][sd]
            if v == "bind":
                v = st.bind[sd] if st.bind[sd] is not None else 0
            ptr[X] = (sd, v)
        rows.append(dict(line=st.line(), ptr=ptr, label="start" if k == first else " ; ".join(label)))
        label = []
    init = rows[0]["line"]
    home = {a[0]: sd for sd in (0, 1) for a in init[sd]}
    order = {a[:2]: j for sd in (0, 1) for j, a in enumerate(init[sd])}

    def w(a):
        return widths.get(a[0] + (f"_{a[1]}" if a[1] else ""), 3)

    ncol = max(len(r["line"]) for r in rows)
    colw = [max(sum(w(a) for a in r["line"][c]) if c < len(r["line"]) else 0 for r in rows) + 1.2 for c in range(ncol)]
    x0 = [sum(colw[:c]) for c in range(ncol)]
    fig_w = 2.4 + 0.42 * sum(colw)
    fig, ax = plt.subplots(figsize=(fig_w, 0.55 + 0.62 * len(rows)))
    ax.set_xlim(-0.5, sum(colw))
    ax.set_ylim(len(rows) - 0.4, -0.9)
    ax.axis("off")
    for c, t in enumerate([f"strand 1 = {strands[0]}", f"strand 2 = {strands[1]}"]
                          + ["released"] * (ncol - 2)):
        if c < 2 or c == 2:
            ax.text(x0[c], -0.75, t, fontsize=9, va="center")
    for i, r in enumerate(rows):
        ax.text(-0.8, i, r["label"].replace("->", "→"), ha="right", va="center", fontsize=7.5, color="#222")
        edges = {}
        for c, strand in enumerate(r["line"]):
            x = x0[c]
            for j, a in enumerate(strand):
                g = len(a[2]) if a[2] else 0
                col = ACOL if strands.index(a[0]) == 0 else BCOL
                ax.add_patch(Rectangle((x, i - 0.22), w(a), 0.44, fc=col[order[a[:2]] % 3], ec="#333", lw=0.6,
                                       hatch=HATCH[min(g, 2)]))
                ax.text(x + w(a) / 2, i, mt(Z.aname(a, "html")),
                        ha="center", va="center", fontsize=8,
                        bbox=dict(fc="white", ec="none", pad=0.15, alpha=0.85) if g else None)
                if c < 2:
                    edges[(c, j)] = x
                x += w(a)
            if c < 2:
                edges[(c, len(strand))] = x
        seen = {}
        for X in "RWF":
            sd, v = r["ptr"][X]
            if v is None:
                continue
            c = sd
            xp = edges.get((c, v))
            if xp is None:
                continue
            n = seen.get((c, v), 0)
            seen[(c, v)] = n + 1
            ax.annotate("", xy=(xp, i - 0.24), xytext=(xp, i - 0.52),
                        arrowprops=dict(arrowstyle="-|>", color=PCOL[X], lw=1.1, mutation_scale=7))
            ax.text(xp + 0.12 + 0.55 * n, i - 0.47, hat(X), color=PCOL[X], fontsize=7.5, va="center")
    fig.tight_layout(pad=0.3)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, f"{fname}.{ext}"), dpi=200)
    plt.close(fig)
    return [Z.sstr_text(r["line"], "html") for r in rows]


def zymetrack(key, title, A, B, lay1, lay0):
    """The composite (variant B) of zpa4_composite.composite, for the book: the same drawing, without the text
    header (the book's caption carries it), with 'schema' in the legend and panels titled by strand."""
    import zpa4_composite as C
    import zpa1_explore as E
    import exec_paths_compressed as cep
    from matplotlib.patches import Patch
    b, al = E.run(A, B, 1)["A"]
    rows = b["rows"]
    prods, pi = [], iter([x for x in b["prods"] if x])
    for i in range(1, len(rows)):
        for sd, c in ((1, 10), (0, 11)):
            if rows[i][c] < rows[i - 1][c]:
                prods.append(dict(seq=next(pi), row=i, side=sd, x0=rows[i][c]))
    for sq in pi:
        prods.append(dict(seq=sq, row=len(rows) - 1, side=rows[-1][8], x0=rows[-1][9]))
    d = dict(key=key, cond="I2R2W2F2", head=" ", rows=rows, segs=cep.segments(rows),
             initial={"side1": A, "side0": B},
             final={"side1": b["final"].get(1, ""), "side0": b["final"].get(0, "")}, prods=prods)
    snaps, pr = C.provenance(d, lay1, lay0)
    W = max(cep.fig_width([d]), 6.4)
    PH = 4.3
    top = 0.45
    H = PH + top + 1.15
    fig = plt.figure(figsize=(W, H))
    real_bar = cep.bar
    cep.bar = lambda *a, **k: None
    try:
        cep.draw_case(fig, d, H - top, PH)
    finally:
        cep.bar = real_bar
    axa, axp = fig.axes[-2], fig.axes[-1]
    axa.set_title("strand 1", fontsize=9)
    axp.set_title("strand 2", fontsize=9)
    axes = {1: axa, 0: axp}
    y, gaps, ymax = cep.ylayout(d)
    hbar = max(ymax * 0.03, 1.0)
    ytop = -3.0 * hbar
    nm = {1: "side1", 0: "side0"}
    for sd in (1, 0):
        rim = d["initial"][nm[sd]]
        C.strip(axes[sd], C.provenance_initial(snaps, d, lay1, lay0, sd), ytop + 0.45 * hbar, 1.15 * hbar, rim=rim)
        fin = snaps[-1][sd][1]
        C.strip(axes[sd], fin, ymax + 1.45 * hbar, 1.15 * hbar, rim=d["final"][nm[sd]])
        if not fin:
            axes[sd].text(0, ymax + 1.8 * hbar, "⊥ destroyed", fontsize=7, va="center", ha="left", color="#333")
    for k, (seq, prov, fs, fp) in enumerate(pr):
        C.strip(axes[fs], prov, ymax + (4.05 + 2.2 * k) * hbar, 1.15 * hbar, x0=fp, rim=seq)
    last = {sd: [q[:3] for q in C.provenance_initial(snaps, d, lay1, lay0, sd)] for sd in (1, 0)}
    for y0, y1, i0, i1 in gaps:
        snap = snaps[i1 - 1]
        now = {sd: [q[:3] for q in snap[sd][1]] for sd in (1, 0)}
        if now == last:
            continue
        last = now
        hs = min(1.6 * hbar, 0.32 * (y1 - y0))
        for sd in (1, 0):
            C.strip(axes[sd], snap[sd][1], y1 - hs - 0.15, hs, text=hs >= 1.2)
    hs = [Patch(fc=ACOL[0], ec="#333", lw=0.5), Patch(fc=BCOL[0], ec="#333", lw=0.5),
          Patch(fc="white", ec="#333", lw=0.5, hatch="////"), Patch(fc="white", ec="#333", lw=0.5, hatch="xxxx")]
    fig.legend(hs, ["schema: from strand 1", "schema: from strand 2", "a copy", "a copy of a copy"],
               loc="lower center", ncol=4, frameon=False, fontsize=7.5, bbox_to_anchor=(0.5, 0.42 / H))
    cep.legend(fig, 0.0)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, f"zt_{key}.{ext}"), dpi=140)
    plt.close(fig)
    return dict(steps=len(rows), products=[q[0] for q in pr], final=[snaps[-1][1][0], snaps[-1][0][0]])


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    res = {}
    res["schema_copyoff"] = schema_figure("copyoff", {"X": 3, "Y": 2.5}, "schema_copyoff")
    print("schema copyoff:", res["schema_copyoff"], flush=True)
    res["schema_virulent"] = schema_figure("virulent", {"X": 3, "Y_1": 3, "Y_2": 1.5}, "schema_virulent")
    print("schema virulent:", res["schema_virulent"], flush=True)
    res["schema_recopy"] = schema_figure("recopy", {"X": 3, "Y": 2.5}, "schema_recopy")
    print("schema recopy:", res["schema_recopy"], flush=True)
    rc = ZC.compile_def(EX, "recopy")
    r = zymetrack("recopy", "compiled recopy, X ⋗ Y", rc["molecules"]["X"], rc["molecules"]["Y"],
                  [("X", 0, None)], [("Y", 0, None)])
    res["zt_recopy"] = dict(steps=r["steps"], products=r["products"], X=rc["molecules"]["X"], Y=rc["molecules"]["Y"])
    print("ZymeTrack recopy: steps", r["steps"], flush=True)
    co = ZC.compile_def(EX, "copyoff")
    pa = ZC.compile_def(EX, "parasite")
    X, Y = co["molecules"]["X"], co["molecules"]["Y"]
    r = zymetrack("copyoff", "compiled copyoff, X ⋗ Y", X, Y, [("X", 0, None)], [("Y", 0, None)])
    res["zt_copyoff"] = dict(steps=r["steps"], products=r["products"], X=X, Y=Y)
    print("ZymeTrack copyoff: steps", r["steps"], "products", r["products"], flush=True)
    TX, TY = pa["molecules"]["X"], pa["molecules"]["Y"]
    n1 = len(pa["parts"]["X"][0]["parts"][0][1]) + sum(len(p[1]) for p in pa["parts"]["X"][0]["parts"][1:])
    r = zymetrack("virulent", "compiled parasite table, Y ⋗ X (virulent)", TY, TX, [("Y", 0, None)],
                  [("X1", 0, n1), ("X2", n1, None)])
    res["zt_virulent"] = dict(steps=r["steps"], products=r["products"], Y=TY, X=TX, n1=n1)
    print("ZymeTrack virulent: steps", r["steps"], "products", r["products"], flush=True)
    json.dump(res, open(os.path.join(OUT, "figs.json"), "w"), ensure_ascii=False, indent=1)
    print("done")
