#!/usr/bin/env python3
"""ZPA Step 3 (Susan Stepney, 27 Dec 2026; exploratory). Diagrams of the ZPA Step 2 designs that were new
(zpa2_designs.txt): copyoffpart, graft, spit2, shedover, pinch, donateshed, regrow-over-onto, regrow-all.

For each design, three figures:
  parts_<d>.png  where each part of A and B ends up (the style of the step 3 basic-cycle figure, kappa_figure2.py,
                 with both strings). The design is run by the frozen ZymePlan interpreter (zymeplan_zp10) on schematic
                 strings in which every symbol is distinct, so every symbol of the result can be traced to the part it
                 came from. A row is drawn after each copy and each cleave; copied symbols are hatched.
  zt_code_<d>.png ZymeTrack (CEP) diagram of one observed reaction under that design (smol-react, in vitro, binding
                 forced, mutation off), drawn by exec_paths_compressed.draw_case (the CEP conventions, unchanged).
  zt_plan_<d>.png ZymeTrack diagram of the plan level: the same reaction's strings, the design run step by step by
                 the ZymePlan interpreter, one row per ZymePlan step (no I: a plan has no instruction pointer). Same
                 panels, scale, pointer colours and leave / arrive markers as the code level; a copy is one row, R
                 and W moving diagonally across it. Labels on the left are the steps.
Writes into the page folder (smol-pages/docs/tango-qa/2026-12-27-zymeplan-analysis-zpa3) and data/zpa3.json.
Usage: zpa3_diagrams.py   (ends with "done")
"""
import json, os, sys, textwrap
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.transforms import ScaledTranslation
from matplotlib.legend_handler import HandlerTuple

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zymeplan_zp10 as Z  # noqa: E402
import zpa1_explore as E  # noqa: E402
import zpa2_designs as D2  # noqa: E402
import exec_paths_compressed as cep  # noqa: E402

OUT = os.path.join(HERE, "..", "smol-pages", "docs", "tango-qa", "2026-12-27-zymeplan-analysis-zpa3")
DEFS = D2.DEFS
BODY = {}                                        # design name -> (params, step texts)
for ln in D2.TEXT.replace("\n  ", " ").splitlines():
    if "≜" in ln and not ln.startswith("--"):
        head, body = ln.split("≜", 1)
        BODY[head.split("(")[0].strip()] = [s.strip() for s in body.split(" ; ")]

# ---------------------------------------------------------------- schematic part layouts
# design -> (title, A layout [(label, length)], B layout, bind (1, 0), given {part: [labels whose symbols it is]} or a
# callable on (A, B, labels) for parts named after a copy, note)
SCHEM = {
    "copyoffpart": ("copyoffpart(A, B): copy B's part S onto A's end and release it",
                    [("P", 4)], [("J", 2), ("S", 3), ("K", 2)], {"J": ["J"], "S": ["S"]}, ""),
    "graft": ("graft(A, B): copy B onto A's end; cut inside the copy",
              [("P", 4)], [("J", 3), ("K", 3)], {"J": ["J"]}, ""),
    "spit2": ("spit2(A, B): copy B's E, then A's own G, onto A's end; release both",
              [("P", 3), ("G", 1), ("Z", 3)], [("E", 1), ("D", 4)], {"P": ["P"], "G": ["G"], "E": ["E"]}, ""),
    "shedover": ("shedover(A, B), H = M: copy B over the start of A's tail T; cut after H",
                 [("M", 2), ("T", 6)], [("B", 3)], {"M": ["M"], "H": ["M"]}, ""),
    "shedover-alt": ("shedover(A, B), H = M + copy of B: the same design, the other choice of H",
                     [("M", 2), ("T", 6)], [("B", 3)], {"M": ["M"], "H": ["M", "B"]}, ""),
    "pinch": ("pinch(A, B): release A's tail T with a copy of B's E; regrow a tail from B's M",
              [("H", 4), ("T", 2)], [("E", 1), ("M", 2), ("D", 3)], {"H": ["H"], "E": ["E"], "M": ["M"]}, ""),
    "donateshed": ("donateshed(A, B): copy A onto B's end; A sheds its tail T",
                   [("H", 2), ("T", 4)], [("B", 3)], {"H": ["H"]}, ""),
    "regrow-over-onto": ("regrow-over-onto(A, B): B's E over A's last symbol U; A after Z copied onto B's end, released",
                         [("Z", 2), ("S", 3), ("U", 1)], [("E", 1), ("D", 3)], {"E": ["E"], "Z": ["Z"], "V": ["Z", "S"]},
                         "A = Z + S = V + U: here S is drawn as S and U (U is S's last symbol)"),
    "regrow-all": ("regrow-all(A, B): B's E over A's last symbol U; all of A copied onto B's end; all of B released",
                   [("V", 4), ("U", 1)], [("E", 1), ("D", 3)], {"E": ["E"], "V": ["V"]}, ""),
}
ACOL = ["#9ecae1", "#4f9fd1", "#c6dbef"]
BCOL = ["#fdae6b", "#f47a2a", "#fdd0a2"]


def schematic(key):
    title, la, lb, given_l, note = SCHEM[key]
    name = key.split("-alt")[0]
    lab, col = {}, {}
    A, B, i = "", "", 0
    for strand, lay, cols in ((1, la, ACOL), (0, lb, BCOL)):
        for j, (nm, n) in enumerate(lay):
            for _ in range(n):
                ch = chr(0x4E00 + i)
                i += 1
                lab[ch], col[ch] = nm, cols[j % 3]
                if strand == 1:
                    A += ch
                else:
                    B += ch
    seg = {nm: "".join(c for c in A + B if lab[c] == nm) for nm in set(lab.values())}
    given = {f"{p}~{name}": "".join(seg[x] for x in v) for p, v in given_l.items()}
    return title, A, B, lab, col, given, note


# ---------------------------------------------------------------- stepping a design
def steps_of(use, A, B, bind, bindend, given):
    """States before step 1 and after each step: list of dicts (S, L, pointers, copy masks), and the step tuples."""
    prog = Z.parse(use, DEFS)[0]
    states = []
    mask = {1: [False] * len(A), 0: [False] * len(B)}
    pmasks = []
    for k in range(len(prog) + 1):
        st = Z.run(prog[:k], A, B, bind, bindend, "2222", given)
        if k > 0:
            op = prog[k - 1][0]
            prev = states[-1]
            if op in ("copy", "copy_to"):
                ws = prev["ptr"]["W"][0]
                w0, w1 = prev["ptr"]["W"][1], st.pos["W"][ws]
                m = mask[ws] + [False] * max(0, len(st.S[ws]) - len(mask[ws]))
                for j in range(w0, w1):
                    m[j] = True
                mask[ws] = m
            elif op == "cleave" and len(st.L) > len(prev["L"]):
                fs, f = prev["ptr"]["F"]
                pmasks.append(mask[fs][f:])
                mask[fs] = mask[fs][:f]
        ptr = {}
        for X in "RWF":
            p = st.at(X)
            ptr[X] = (st.side[X], p) if p is not None else None
        states.append(dict(S={1: st.S[1], 0: st.S[0]}, L=list(st.L), ptr=ptr,
                           mask={s: list(mask[s]) for s in (0, 1)}, pmask=[list(x) for x in pmasks]))
    return prog, states


def runs(s, mask, lab):
    """Maximal runs of symbols from one part, consecutive in the original, same copy flag."""
    out, j = [], 0
    while j < len(s):
        k = j + 1
        while k < len(s) and lab[s[k]] == lab[s[j]] and mask[k] == mask[j] and ord(s[k]) == ord(s[k - 1]) + 1:
            k += 1
        out.append((j, k - j, s[j], mask[j]))
        j = k
    return out


def parts_figure(key):
    title, A, B, lab, col, given, note = schematic(key)
    name = key.split("-alt")[0]
    use = f"{name}(A, B)"
    prog, states = steps_of(use, A, B, {1: 0, 0: 0}, {1: 1, 0: 1}, given)
    texts = BODY[name]
    rows = [("start", 0)]
    acc = []
    for k, s in enumerate(prog):
        acc.append(texts[k])
        if s[0] in ("copy", "copy_to", "cleave"):
            rows.append((" ; ".join(acc), k + 1))
            acc = []
    U = 0.30                                       # inches per symbol
    LA = max(len(st["S"][1]) for st in states) + 1
    LB = max(len(st["S"][0]) for st in states) + 1
    LP = max([sum(len(x) for x in st["L"]) + 2 * len(st["L"]) for st in states] + [3])
    xL, xA = 2.9, 3.1
    xB = xA + U * LA + 0.5
    xP = xB + U * LB + 0.6
    Wd = xP + U * LP + 0.3
    RH = 0.78
    top = 0.95 + (0.2 if note else 0)
    Ht = top + RH * len(rows) + 0.35
    fig = plt.figure(figsize=(Wd, Ht))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, Wd); ax.set_ylim(Ht, 0); ax.axis("off")
    ax.text(0.15, 0.3, title, fontsize=10.5, weight="bold", va="center")
    ax.text(0.15, 0.58, "ZymePlan design run on schematic strings (every symbol distinct). Blue: from A; orange: from B; "
            "hatched: written by a copy. ▼ R, W, F where the row's last action starts.",
            fontsize=7.5, color="#444", va="center")
    if note:
        ax.text(0.15, 0.80, note, fontsize=7.5, color="#444", va="center")
    for x, t in ((xA, "side 1 (A)"), (xB, "side 0 (B)"), (xP, "released")):
        ax.text(x, top - 0.12, t, fontsize=8.5, color="#222", va="bottom")
    h = 0.30

    def draw(x0, y, s, mask):
        for j, n, ch, cp in runs(s, mask, lab):
            ax.add_patch(Rectangle((x0 + U * j, y), U * n, h, fc=col[ch], ec="#333", lw=0.7,
                                   hatch="////" if cp else None))
            ax.text(x0 + U * (j + n / 2), y + h / 2, lab[ch], ha="center", va="center", fontsize=8,
                    bbox=dict(fc="white", ec="none", pad=0.4, alpha=0.85) if cp else None)
        if not s:
            ax.text(x0, y + h / 2, "(empty)", fontsize=7.5, color="#666", va="center")

    for r, (txt, k) in enumerate(rows):
        y = top + RH * r + 0.22
        st = states[k]
        ax.text(xL, y + h / 2, "\n".join(textwrap.wrap(txt, 48)), ha="right", va="center", fontsize=7.2,
                color="#222")
        draw(xA, y, st["S"][1], st["mask"][1])
        draw(xB, y, st["S"][0], st["mask"][0])
        x = xP
        for p, pm in zip(st["L"], st["pmask"]):
            draw(x, y, p, pm)
            x += U * (len(p) + 2)
        if k > 0:                                   # pointers where the row's last action started
            pre = states[k - 1]["ptr"]
            act = prog[k - 1][0]
            show = "RW" if act in ("copy", "copy_to") else "F"
            for j, X in enumerate(show):
                if pre[X]:
                    sd, p = pre[X]
                    x0 = (xA if sd == 1 else xB) + U * p + (j - (len(show) - 1) / 2) * 0.09
                    ax.annotate("", (x0, y - 0.01), (x0, y - 0.2),
                                arrowprops=dict(arrowstyle="-|>", color=cep.PCOL[X], lw=1.2, mutation_scale=8))
                    ax.text(x0 + 0.05, y - 0.13, X, fontsize=7, color=cep.PCOL[X], va="center")
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(OUT, f"parts_{key}.{ext}"), dpi=130)
    plt.close(fig)
    last = states[-1]
    return dict(key=key, rows=[t for t, _ in rows],
                result=["".join(lab[c] + ("'" if m else "") for c, m in zip(last["S"][s], last["mask"][s]))
                        for s in (1, 0)] + ["".join(lab[c] + ("'" if m else "") for c, m in zip(p, pm))
                                            for p, pm in zip(last["L"], last["pmask"])])


# ---------------------------------------------------------------- the observed reactions
# design -> (zpa2 pick, initiator, outcome index, seed giving that outcome)
REACT = {"copyoffpart": (21, "A", 0, 1), "graft": (2, "A", 0, 1), "spit2": (9, "A", 0, 1),
         "shedover": (15, "A", 0, 1), "shedover-alt": (15, "A", 1, 9), "pinch": (17, "A", 0, 1),
         "donateshed": (14, "A", 0, 1), "regrow-over-onto": (23, "B", 0, 1), "regrow-all": (1, "A", 0, 1)}
R2 = json.load(open(os.path.join(HERE, "data", "zpa2_explore.json")))


def case_of(key):
    k, ini, oi, seed = REACT[key]
    for c in D2.CASES:
        if (c[0], c[1], c[2]) == (k, ini, oi):
            return c
    raise SystemExit(key)


def code_case(key):
    k, ini, oi, seed = REACT[key]
    e = R2[k - 1]["ex"]
    q = R2[k - 1]["by_initiator"][ini]
    A, B = e["seq1"], e["seq0"]
    b, al = E.run(A, B, seed)[ini]
    want = q["outcomes"][oi][0]
    got = [b["final"].get(1, ""), b["final"].get(0, ""), [x for x in b["prods"] if x]]
    assert got == [want[0], want[1], list(want[2])], (key, got, want)
    rows = b["rows"]
    prods, pi = [], iter([x for x in b["prods"] if x])
    for i in range(1, len(rows)):
        for sd, c in ((1, 10), (0, 11)):
            if rows[i][c] < rows[i - 1][c]:
                prods.append(dict(seq=next(pi), row=i, side=sd, x0=rows[i][c]))
    for sq in pi:                                  # a cut by the last row (the trace ends with it): F's place
        prods.append(dict(seq=sq, row=len(rows) - 1, side=rows[-1][8], x0=rows[-1][9]))
    pick = R2[k - 1]["pick"]
    head = f"Code level: ZPA2 pick #{k}, {pick['run']} {pick['rel']}"
    head2 = (f"side 1 = {e['side1']} ({len(A)}), side 0 = {e['side0']} ({len(B)}); {ini} initiating; outcome in "
             f"{q['outcomes'][oi][1]}/20 seeds; {len(rows)} steps; seed {seed}")
    return dict(key=key, cond="I2R2W2F2", head=head, head2=head2, rows=rows, segs=cep.segments(rows),
                initial={"side1": A, "side0": B}, final={"side1": got[0], "side0": got[1]}, prods=prods,
                bind=q["bind"], bindend=q["bindend"], A=A, B=B)


def code_figure(d):
    W = max(cep.fig_width([d]), 7.0)
    PH = 3.1
    fig = plt.figure(figsize=(W, PH + 2.3))
    cep.draw_case(fig, d, PH + 1.35, PH)
    fig.text(0.01, 1 - 0.06 / (PH + 2.3), "ZymeTrack (CEP) diagram, code level. In vitro (binding forced, mutation off). "
             "Exploratory.", fontsize=7.5, color="#444", va="top")
    cep.legend(fig, 0.0)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, f"zt_code_{d['key']}.{ext}"), dpi=130)
    plt.close(fig)


def plan_figure(key, d):
    k, ini, oi, use, parts = case_of(key)
    name = use.split("(")[0]
    A, B = d["A"], d["B"]
    s = {"A": A, "B": B}
    given = {f"{p}~{name}": (v if isinstance(v, str) else s[v[0]][v[1]:v[2]]) for p, v in parts.items()}
    bind, bindend = {1: d["bind"][0], 0: d["bind"][1]}, {1: d["bindend"][0], 0: d["bindend"][1]}
    prog, states = steps_of(use, A, B, bind, bindend, given)
    last = states[-1]
    assert [last["S"][1], last["S"][0], last["L"]] == [d["final"]["side1"], d["final"]["side0"],
                                                       [p["seq"] for p in d["prods"]]], key
    texts = ["start"] + BODY[name]
    n = len(states)
    L1 = max(max(len(st["S"][1]) for st in states), 1) + 2
    L0 = max(max(len(st["S"][0]) for st in states), 1) + 2
    LMp = 2.5                                      # room for the step labels
    W = LMp + cep.MID + cep.RM + cep.SCALE * (L1 + L0) + 0.4
    W = max(W, 7.6)
    PH = 0.26 * n + 1.3
    H = PH + 2.0
    fig = plt.figure(figsize=(W, H))
    hbar = 0.55
    ytop, ymax = -2.2 * hbar - 0.2, n - 1
    nprod = len(last["L"])
    ybot = ymax + (3.6 + 2.2 * nprod) * hbar + 0.3
    axa = fig.add_axes([LMp / W, 0.85 / H, cep.SCALE * L1 / W, PH / H])
    axp = fig.add_axes([(LMp + cep.SCALE * L1 + cep.MID) / W, 0.85 / H, cep.SCALE * L0 / W, PH / H], sharey=axa)
    axes = {1: axa, 0: axp}
    for sd, ax, L in ((1, axa, L1), (0, axp, L0)):
        ax.set_xlim(-1, L + 2); ax.set_ylim(ybot, ytop - 0.2)
        ax.grid(alpha=0.2, lw=0.4)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(labelsize=7)
        ax.set_xlabel("position", fontsize=8)
        cep.bar(ax, A if sd == 1 else B, ytop, 1.6 * hbar)
        fs = last["S"][sd]
        cep.bar(ax, fs, ymax + 1.0 * hbar, 1.6 * hbar)
        if fs == "":
            ax.text(0, ymax + 1.8 * hbar, "⊥ destroyed", fontsize=7, va="center", ha="left", color="#333")
    axa.set_title("side 1", fontsize=9); axp.set_title("side 0", fontsize=9)
    j = 0
    for t in range(1, n):                          # products, at the positions they were cut from
        if len(states[t]["L"]) > len(states[t - 1]["L"]):
            fs, f = states[t - 1]["ptr"]["F"]
            cep.bar(axes[fs], states[t]["L"][-1], ymax + (3.6 + 2.2 * j) * hbar, 1.6 * hbar, x0=f)
            j += 1
    off = {P: ScaledTranslation(cep.POFF[P] / 72, 0, fig.dpi_scale_trans) for P in "RWF"}
    for P in "RWF":
        for t in range(1, n):
            a, b = states[t - 1]["ptr"][P], states[t]["ptr"][P]
            if b is None:
                continue
            if a is None:
                axes[b[0]].plot([b[1] + 0.5], [t], marker="o", ms=3.6, color=cep.PCOL[P], ls="none",
                                transform=axes[b[0]].transData + off[P], zorder=6)
            elif a[0] == b[0]:                     # a copy moves R and W across its row; any other step is
                ax = axes[a[0]]                     # instantaneous: down at the old place, across at the step
                xs, ys = (([a[1] + 0.5, b[1] + 0.5], [t - 1, t]) if prog[t - 1][0] in ("copy", "copy_to")
                          else ([a[1] + 0.5, a[1] + 0.5, b[1] + 0.5], [t - 1, t, t]))
                ax.plot(xs, ys, color=cep.PCOL[P], lw=cep.LW, transform=ax.transData + off[P], zorder=3,
                        solid_capstyle="butt")
            else:
                axf, axt = axes[a[0]], axes[b[0]]
                for mk, ms in (("o", 3.6), ("x", 2.3)):
                    axf.plot([a[1] + 0.5], [t - 1], marker=mk, ms=ms, mfc="white", mec=cep.PCOL[P], mew=0.7,
                             ls="none", transform=axf.transData + off[P], zorder=6 if mk == "o" else 7)
                axt.plot([b[1] + 0.5], [t], marker="o", ms=3.6, color=cep.PCOL[P], ls="none",
                         transform=axt.transData + off[P], zorder=6)
        if states[0]["ptr"][P]:                    # the start: every pointer at the binding site, on side 1
            sd, p = states[0]["ptr"][P]
            axes[sd].plot([p + 0.5], [0], marker="o", ms=2.6, color=cep.PCOL[P], ls="none",
                          transform=axes[sd].transData + off[P], zorder=6)
    axa.set_yticks(range(n), [x if len(x) <= 46 else x[:44] + "…" for x in texts], fontsize=6.6)
    for tl, t in zip(axa.get_yticklabels(), range(n)):
        if t > 0 and prog[t - 1][0] == "assert":
            tl.set_color("#777")
    plt.setp(axp.get_yticklabels(), visible=False)
    cap = (f"ZymeTrack diagram, plan level: {use} run by the ZymePlan interpreter on the strings of ZPA2 pick #{k} "
           f"(the reaction in zt_code_{key}); one row per step (grey: assertions); a copy moves R and W diagonally across its row, any other step is drawn as instantaneous. Parts given as in zpa2_designs.py. "
           "Initial strings above, final strings below, released products below those. Exploratory.")
    fig.text(0.01, 1 - 0.06 / H, "\n".join(textwrap.wrap(cap, int(W * 15.5))), fontsize=7.5, color="#444", va="top")
    hs = [plt.Line2D([], [], color=cep.PCOL[P], lw=1.6) for P in "RWF"] + \
         [(plt.Line2D([], [], color="#555", marker="o", ms=3.6, mfc="white", mew=0.7, ls="none"),
           plt.Line2D([], [], color="#555", marker="x", ms=2.3, mew=0.7, ls="none")),
          plt.Line2D([], [], color="#555", marker="o", ms=4, ls="none")]
    fig.legend(hs, ["R (read)", "W (write)", "F (flow / cut)", "pointer leaves side", "pointer arrives / is placed"],
               loc="lower center", ncol=3, frameon=False, fontsize=7.5, bbox_to_anchor=(0.5, 0.0),
               handler_map={tuple: HandlerTuple(ndivide=1, pad=0)})
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(OUT, f"zt_plan_{key}.{ext}"), dpi=130)
    plt.close(fig)
    return dict(use=use, parts=given, steps=texts)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    res = []
    for key in SCHEM:
        p = parts_figure(key)
        d = code_case(key)
        code_figure(d)
        pl = plan_figure(key, d)
        res.append(dict(parts=p, code=dict(head=d["head"], head2=d["head2"], steps=len(d["rows"])), plan=pl))
        print(key, "| result:", " ; ".join(p["result"]), "|", d["head"], "|", d["head2"], flush=True)
    json.dump(res, open(os.path.join(HERE, "data", "zpa3.json"), "w"), ensure_ascii=False, indent=1)
    print("done")
