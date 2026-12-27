#!/usr/bin/env python3
"""ZPA Step 4 (Susan Stepney, 27 Dec 2026; exploratory). Composite diagram: a code-level ZymeTrack (CEP) diagram with
schematic strings (SStr) embedded in it.

The CEP part is exec_paths_compressed.draw_case, unchanged except that the strings are drawn by this script. The
SStr strips show the actual strings with each symbol coloured by the design part it comes from (blue shades from A,
orange shades from B; hatched = a copy, cross-hatched = a copy of a copy). Provenance is followed through the trace
itself: every '=' row writes the symbol R reads at W, carrying its part and one more copy generation; every '%' row
cuts S_F at F. The simulated final strings and products must equal smol's.
Strips are drawn at the start (in place of the initial strings), at the end of every grey compressed stretch (the
strings after the stretch, so the pointers there line up with the strip; left out when the strings are as in the
last strip drawn, so a stretch of I walking adds nothing), and at the end (final strings and released
products, in place of the CEP's). Two variants:
  A  SStr strips only;
  B  as A, with a thin rim of the opcode colours on the start, final and product strips (the CEP's own strings).
Cases: the classic founder replicase (designs/base.conf) self-reaction (copyoff), ZPA2 pick #14 (donateshed) and
ZPA2 pick #23 (regrow-over-onto, B initiating).
Writes comp<A|B>_<case>.png/pdf into the ZPA4 page folder and data/zpa4_composite.json.
Usage: zpa4_composite.py   (ends with "done")
"""
import json, os, sys, textwrap
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zpa1_explore as E  # noqa: E402
import zpa3_diagrams as Z3  # noqa: E402
import zpa4_sstr as S4  # noqa: E402
import exec_paths_compressed as cep  # noqa: E402

OUT = S4.OUT
FOUNDER = "WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$BLUBO^B>C$=?>$$BLUBO%}OYHOB"

# case -> (title, how to get the CEP case, side-1 layout, side-0 layout); layouts [(label, start, end)] on the
# actual strings, end None = to the end
CASES = {
    "founder": ("Simple: the classic founder replicase, self-reaction (copyoff)", "founder",
                [("A", 0, None)], [("B", 0, None)]),
    "donateshed": ("Medium: donateshed, ZPA2 pick #14 (W3_17 supB)", "donateshed",
                   [("H", 0, 4), ("T", 4, None)], [("B", 0, None)]),
    "regrow-over-onto": ("Most complex: regrow-over-onto, ZPA2 pick #23 (W1_04 subA_suf, B initiating)",
                         "regrow-over-onto", [("Z", 0, 14), ("S", 14, 55), ("U", 55, None)],
                         [("E", 0, 1), ("D", 1, None)]),
}
COL = {1: S4.ACOL, 0: S4.BCOL}


def founder_case():
    b, al = E.run(FOUNDER, FOUNDER, 1)["A"]
    rows = b["rows"]
    prods, pi = [], iter([x for x in b["prods"] if x])
    for i in range(1, len(rows)):
        for sd, c in ((1, 10), (0, 11)):
            if rows[i][c] < rows[i - 1][c]:
                prods.append(dict(seq=next(pi), row=i, side=sd, x0=rows[i][c]))
    for sq in pi:
        prods.append(dict(seq=sq, row=len(rows) - 1, side=rows[-1][8], x0=rows[-1][9]))
    return dict(key="founder", cond="I2R2W2F2", head="Code level: classic founder replicase ⋗ itself",
                head2=f"side 1 = side 0 = the founder ({len(FOUNDER)}); A initiating; P(bind) {b['p']:.3f}; "
                      f"{len(rows)} steps; seed 1",
                rows=rows, segs=cep.segments(rows), initial={"side1": FOUNDER, "side0": FOUNDER},
                final={"side1": b["final"].get(1, ""), "side0": b["final"].get(0, "")}, prods=prods)


def provenance(d, lay1, lay0):
    """Per-symbol (label, colour, generation, source side, source index) along the trace; snapshots after each row."""
    S = {1: list(d["initial"]["side1"]), 0: list(d["initial"]["side0"])}
    P = {}
    for sd, lay in ((1, lay1), (0, lay0)):
        P[sd] = [None] * len(S[sd])
        for j, (lab, a, b) in enumerate(lay):
            for x in range(a, len(S[sd]) if b is None else b):
                P[sd][x] = (lab, COL[sd][j % 3], 0, sd, x)
    snaps, prods = [], []
    for r in d["rows"]:
        if r[1] == "=":
            rs, rp, ws, wp = r[4], r[5], r[6], r[7]
            if rp < len(S[rs]) and wp <= len(S[ws]):
                lab, c, g, s0, x0 = P[rs][rp]
                sym = S[rs][rp]
                if wp < len(S[ws]):
                    S[ws][wp], P[ws][wp] = sym, (lab, c, g + 1, s0, x0)
                else:
                    S[ws].append(sym); P[ws].append((lab, c, g + 1, s0, x0))
        elif r[1] == "%":
            fs, fp = r[8], r[9]
            if fp < len(S[fs]):
                prods.append(("".join(S[fs][fp:]), P[fs][fp:], fs, fp))
                S[fs], P[fs] = S[fs][:fp], P[fs][:fp]
        snaps.append({sd: ("".join(S[sd]), list(P[sd])) for sd in (0, 1)})
    assert ["".join(S[1]), "".join(S[0])] == [d["final"]["side1"], d["final"]["side0"]], d["key"]
    assert [p[0] for p in prods] == [p["seq"] for p in d["prods"]], d["key"]
    return snaps, prods


def strip(ax, prov, y, h, x0=0, text=True, rim=None):
    """SStr strip: runs of symbols from one part, consecutive in their source, one generation."""
    j = 0
    while j < len(prov):
        k = j + 1
        while k < len(prov) and prov[k][:4] == prov[j][:4] and prov[k][4] == prov[k - 1][4] + 1:
            k += 1
        lab, c, g = prov[j][:3]
        ax.add_patch(Rectangle((x0 + j, y), k - j, h, fc=c, ec="#333", lw=0.5, zorder=1,
                               hatch=S4.HATCH[min(g, 2)]))
        if text and k - j >= 3:
            ax.text(x0 + (j + k) / 2, y + h / 2, lab, ha="center", va="center", fontsize=6, zorder=1.5,
                    bbox=dict(fc="white", ec="none", pad=0.2, alpha=0.8) if g else None)
        elif text:                                 # too narrow to hold its label: label it just above
            ax.text(x0 + (j + k) / 2, y - 0.08 * h - (0.42 * h if rim else 0), lab + "'" * g, ha="center",
                    va="bottom", fontsize=5.5, color="#222", zorder=1.5)
        j = k
    if rim:
        for i, ch in enumerate(rim):
            ax.add_patch(Rectangle((x0 + i, y - 0.42 * h), 1, 0.42 * h, color=cep.OPC.get(ch, "#d0d0d0"), lw=0,
                                   zorder=1))


def composite(key, variant):
    title, how, lay1, lay0 = CASES[key]
    d = founder_case() if how == "founder" else Z3.code_case(how)
    snaps, prods = provenance(d, lay1, lay0)
    W = max(cep.fig_width([d]), 7.4)
    PH = 4.3
    lines = [f"Composite diagram (variant {variant}): ZymeTrack (CEP), code level, with schematic strings (SStr). {title}.",
             "In vitro (binding forced, mutation off). SStr strips: the actual strings, each symbol coloured by its "
             "design part (blue from A, orange from B; hatched: copy; cross-hatched: copy of a copy), at the start, "
             "at the end of each grey compressed stretch in which the strings changed, and at the end (final strings, then released products)."
             + (" Thin rim on the start and end strips: the opcode colours of the CEP." if variant == "B" else "")
             + " Exploratory.",
             "Parts: side 1 " + ", ".join(f"{l} = [{a}..{'' if b is None else b})" for l, a, b in lay1)
             + "; side 0 " + ", ".join(f"{l} = [{a}..{'' if b is None else b})" for l, a, b in lay0) + "."]
    lines = [x for ln in lines for x in textwrap.wrap(ln, int(W * 15.5))]
    top = 0.2 + 0.16 * len(lines) + 0.55
    H = PH + top + 1.15
    fig = plt.figure(figsize=(W, H))
    real_bar = cep.bar
    cep.bar = lambda *a, **k: None                 # strings are drawn below, as SStr strips
    try:
        cep.draw_case(fig, d, H - top, PH)
    finally:
        cep.bar = real_bar
    axa, axp = fig.axes[-2], fig.axes[-1]
    axes = {1: axa, 0: axp}
    y, gaps, ymax = cep.ylayout(d)
    hbar = max(ymax * 0.03, 1.0)
    ytop = -3.0 * hbar
    nm = {1: "side1", 0: "side0"}
    for sd in (1, 0):
        prov0 = [p for p in provenance_initial(snaps, d, lay1, lay0, sd)]
        rim = d["initial"][nm[sd]] if variant == "B" else None
        strip(axes[sd], prov0, ytop + (0.45 * hbar if rim else 0), 1.6 * hbar - (0.45 * hbar if rim else 0),
              rim=rim)
        fin = snaps[-1][sd][1]
        rim = d["final"][nm[sd]] if variant == "B" else None
        strip(axes[sd], fin, ymax + 1.0 * hbar + (0.45 * hbar if rim else 0), 1.6 * hbar - (0.45 * hbar if rim else 0),
              rim=rim)
        if not fin:
            axes[sd].text(0, ymax + 1.8 * hbar, "⊥ destroyed", fontsize=7, va="center", ha="left", color="#333")
    for k, (seq, prov, fs, fp) in enumerate(prods):
        rim = seq if variant == "B" else None
        strip(axes[fs], prov, ymax + (3.6 + 2.2 * k) * hbar + (0.45 * hbar if rim else 0),
              1.6 * hbar - (0.45 * hbar if rim else 0), x0=fp, rim=rim)
    skipped = 0
    last = {sd: [p[:3] for p in provenance_initial(snaps, d, lay1, lay0, sd)] for sd in (1, 0)}
    for y0, y1, i0, i1 in gaps:                    # the strings when the stretch ends, if they have changed
        snap = snaps[i1 - 1]
        now = {sd: [p[:3] for p in snap[sd][1]] for sd in (1, 0)}
        if now == last:
            skipped += 1
            continue
        last = now
        hs = min(1.6 * hbar, 0.32 * (y1 - y0))
        for sd in (1, 0):
            strip(axes[sd], snap[sd][1], y1 - hs - 0.15, hs, text=hs >= 1.2)
    fig.text(0.01, 1 - 0.08 / H, "\n".join(lines), fontsize=7.5, color="#333", va="top", linespacing=1.35)
    hs = [Patch(fc=S4.ACOL[0], ec="#333", lw=0.5), Patch(fc=S4.BCOL[0], ec="#333", lw=0.5),
          Patch(fc="white", ec="#333", lw=0.5, hatch="////"), Patch(fc="white", ec="#333", lw=0.5, hatch="xxxx")]
    fig.legend(hs, ["SStr: part of A", "SStr: part of B", "a copy", "a copy of a copy"], loc="lower center", ncol=4,
               frameon=False, fontsize=7.5, bbox_to_anchor=(0.5, 0.42 / H))
    cep.legend(fig, 0.0)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, f"comp{variant}_{key}.{ext}"), dpi=140)
    plt.close(fig)
    return dict(case=key, variant=variant, steps=len(d["rows"]), stretches=len(gaps), unchanged_skipped=skipped,
                final=[snaps[-1][1][0], snaps[-1][0][0]], products=[p[0] for p in prods])


def provenance_initial(snaps, d, lay1, lay0, sd):
    s = d["initial"]["side1" if sd == 1 else "side0"]
    lay = lay1 if sd == 1 else lay0
    out = [None] * len(s)
    for j, (lab, a, b) in enumerate(lay):
        for x in range(a, len(s) if b is None else b):
            out[x] = (lab, COL[sd][j % 3], 0, sd, x)
    return out


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    res = []
    for key in CASES:
        for v in "AB":
            r = composite(key, v)
            res.append(r)
        print(key, "| steps", r["steps"], "| stretches", r["stretches"], "| unchanged, no strip", r["unchanged_skipped"], "| products", len(r["products"]), flush=True)
    json.dump(res, open(os.path.join(HERE, "data", "zpa4_composite.json"), "w"), ensure_ascii=False, indent=1)
    print("done")
