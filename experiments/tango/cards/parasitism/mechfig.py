#!/usr/bin/env python3
"""Two-strand pointer diagram from a smol-react --steptrace trace.

usage: mechfig.py TRACE OWN_LABEL PARTNER_LABEL TITLE NOTES.txt OUTBASE [png]

TRACE is the output of `smol-react PAIRS 1001 --compat --steptrace --pointers PTR`
cut down to one reaction (PAIR line, T lines, PROD, END).  T lines are
  T step op Iside Ipos Rside Rpos Wside Wpos Fside Fpos ownlen partnerlen
with side 1 = own (the active molecule, string1) and 0 = partner, giving the
pointer state *before* the op on that line executes.

Writes OUTBASE.tex (TikZ, standalone; not compiled here), OUTBASE.svg, and with
the extra argument `png`, OUTBASE.png via matplotlib.  All three are drawn from
one list of primitives, so they share coordinates.

Drawing (folded layout):
  - rows: string1 (own) at the top, the partner below;
  - the nascent copy is its own row, aligned under the template it was read from
    (aqua ticks pair template cell k with copy cell k; orange line = cells R read),
    so the width is the longer reactant, not reactant + copy; the row is labelled
    with the strand whose tail it grows on, and the cells W wrote there;
  - cells whose symbol was executed by I are tinted blue;
  - blue arrows: runs of I (step range on the label), above own / just above the
    partner; curved arrows: loops back via `>` (count on the arc); diagonal
    arrows: side toggles;
  - violet bracket: the product released by `%` (step and F on the label).
TITLE or NOTES.txt may be `-` (none): for a paper, put the title and the step notes
in the caption or a table rather than in the figure.
"""
import sys

INK, INK2, GRID, AXIS = '#191919', '#666666', '#e7e7e7', '#c2c2c2'
BLUE, ORANGE, AQUA, VIOLET = '#257de0', '#f47230', '#00b894', '#6a4ce2'
TINT_EXEC, TINT_COPY, CELL = '#cce3fd', '#d9f4ec', '#f9f9f9'

CW, CH = 11, 14          # cell size (px)
LM = 150                 # left margin for row labels
LANE = 13                # vertical spacing of I-run lanes


def parse(path):
    rows, prod, pair = [], None, None
    for ln in open(path):
        f = ln.split()
        if not f:
            continue
        if f[0] == 'PAIR':
            pair = f
        elif f[0] == 'T':
            rows.append(dict(step=int(f[1]), op=f[2],
                             Is=int(f[3]), Ip=int(f[4]), Rs=int(f[5]), Rp=int(f[6]),
                             Ws=int(f[7]), Wp=int(f[8]), Fs=int(f[9]), Fp=int(f[10]),
                             ol=int(f[11]), pl=int(f[12])))
        elif f[0] == 'PROD':
            prod = (len(rows), f[2])
        elif f[0] == 'END':
            act = [x for x in f if x.startswith('act=')][0][4:]
            pas = [x for x in f if x.startswith('pas=')][0][4:]
    return pair, rows, prod, act, pas


def runs(rows):
    """Maximal forward runs of I on one side (step to next pos within +5)."""
    out, cur = [], None
    for r in rows:
        if cur and r['Is'] == cur['side'] and 0 < r['Ip'] - cur['pos'][-1] <= 5:
            cur['pos'].append(r['Ip']); cur['steps'].append(r['step'])
        else:
            if cur:
                out.append(cur)
            cur = dict(side=r['Is'], pos=[r['Ip']], steps=[r['step']])
    out.append(cur)
    return out


class Fig:
    def __init__(self):
        self.p = []

    def rect(self, x, y, w, h, fill, stroke=None, sw=0.6):
        self.p.append(('rect', x, y, w, h, fill, stroke, sw))

    def text(self, x, y, s, size=9, anchor='start', color=INK, mono=False, bold=False):
        self.p.append(('text', x, y, s, size, anchor, color, mono, bold))

    def path(self, pts, color, sw=1.5, arrow=False, dash=False, curve=False):
        # pts: polyline, or [p0, c1, c2, p1] when curve=True
        self.p.append(('path', pts, color, sw, arrow, dash, curve))


def build(trace, own_label, par_label, title, notes):
    """Folded layout: the nascent copy is drawn as its own row, aligned under the template
    strand it was read from (cell k of the copy under template cell k), instead of being
    drawn out along the copier's tail.  The width is then the longer reactant, not
    reactant + copy."""
    pair, rows, prod, act, pas = parse(trace)
    own0, par = act, pas                      # final strands = originals (copy was cut off)
    eq = [r for r in rows if r['op'] == '=']
    cut = [r for r in rows if r['op'] == '%' and prod and r['step'] == prod[0] - 1]
    cut = cut[0] if cut else None
    tside = eq[0]['Rs'] if eq else None       # template strand (where R read)
    wlo = min(r['Wp'] for r in eq) if eq else 0
    whi = max(r['Wp'] for r in eq) if eq else 0

    rs = runs(rows)
    drawn = []
    for r in rs:
        lo, hi = min(r['pos']), max(r['pos'])
        if not any(d['side'] == r['side'] and min(d['pos']) <= lo and hi <= max(d['pos']) for d in drawn):
            drawn.append(r)
    lanes = {0: [], 1: []}
    for d in drawn:
        lo, hi = min(d['pos']), max(d['pos'])
        L = lanes[d['side']]
        k = 0
        while k < len(L) and any(not (hi + 3 < a or b + 3 < lo) for a, b in L[k]):
            k += 1
        if k == len(L):
            L.append([])
        L[k].append((lo, hi))
        d['lane'] = k
    nl_own, nl_par = len(lanes[1]), len(lanes[0])
    jumps = {}
    for a, b in zip(rs, rs[1:]):
        key = (a['side'], a['pos'][-1], b['side'], b['pos'][0])
        j = jumps.setdefault(key, dict(n=0, steps=[]))
        j['n'] += 1; j['steps'].append(b['steps'][0])
    n_back = sum(1 for (s1, p1, s2, p2) in jumps if s1 == s2 and p2 < p1 and s1 == 1)

    # ---- vertical layout (top to bottom)
    F = Fig()
    LMF = 96
    y = 8
    y_title = None
    if title:
        y_title = y + 8; y += 26
    y_arc_top = y + 4
    y_lane_top = y_arc_top + (18 + 12 * n_back if n_back else 0)
    y_lane0 = y_lane_top + LANE * max(0, nl_own - 1) + 6
    y_own = y_lane0 + 9
    y = y_own + CH + 10                                   # own ticks
    copy_y = {}
    if tside == 1:
        copy_y[1] = y + 18; y = copy_y[1] + CH + 6
    if cut and tside == 1:
        y += 16                                           # product bracket + label
    y_gap0 = y
    # partner I runs sit just above the partner row, where the toggles land
    toggles = any(s1 != s2 for (s1, p1, s2, p2) in jumps)
    y_par = y + (52 + LANE * max(0, nl_par - 1) if (toggles or nl_par) else 34)
    y_parlane0 = y_par - 16
    y = y_par + CH
    if tside == 0:
        copy_y[0] = y + 14; y = copy_y[0] + CH + 6
        if cut:
            y += 16
    y_notes = y + 14
    ncols = max(len(own0), len(par))
    width = LMF + CW * ncols + 150
    if notes:
        width = max(width, 20 + int(max(len(n) for n in notes) * 5.0))
    height = (y_notes + 15 * len(notes) + 8) if notes else y_notes

    X = lambda pos: LMF + CW * pos
    XC = lambda pos: LMF + CW * pos + CW / 2
    rowy = {1: y_own, 0: y_par}
    seqs = {1: own0, 0: par}
    labels = {1: own_label, 0: par_label}

    if title:
        F.text(10, y_title, title, size=11, bold=True)

    exec_ = {s: {r['Ip'] for r in rows if r['Is'] == s} for s in (0, 1)}
    for s in (1, 0):
        sq, yy = seqs[s], rowy[s]
        for i, ch in enumerate(sq):
            F.rect(X(i), yy, CW, CH, TINT_EXEC if i in exec_[s] else CELL, AXIS)
            F.text(XC(i), yy + CH / 2 + 0.5, ch, size=8, anchor='middle', mono=True)
        ty = yy + CH + 6 if s == 1 else yy - 5
        for i in range(0, len(sq), 10):
            F.text(XC(i), ty, str(i), size=6, anchor='middle', color=INK2)
        F.text(10, yy + CH / 2 - 1, labels[s][0], size=9, bold=True)
        F.text(10, yy + CH / 2 + 10, labels[s][1], size=6.5, color=INK2)

    # ---- copy row, folded under its template
    if eq:
        cy = copy_y[tside]; ty = rowy[tside] + CH
        base = cut['Fp'] if cut else wlo
        for r in eq:
            k = r['Rp']
            ch = prod[1][r['Wp'] - base] if (prod and 0 <= r['Wp'] - base < len(prod[1])) else seqs[tside][k]
            F.path([(XC(k), ty + (13 if tside == 1 else 3)), (XC(k), cy)], AQUA, sw=0.8)
            F.rect(X(k), cy, CW, CH, TINT_COPY, AQUA)
            F.text(XC(k), cy + CH / 2 + 0.5, ch, size=8, anchor='middle', mono=True)
        rlo, rhi = min(r['Rp'] for r in eq), max(r['Rp'] for r in eq)
        oy = ty + (13 if tside == 1 else 3)
        F.path([(X(rlo) + 1, oy), (X(rhi) + CW - 1, oy)], ORANGE, sw=2.2)
        host = labels[eq[0]['Ws']][0]; tname = labels[tside][0]
        F.text(10, cy + CH / 2 - 1, 'copy', size=9, bold=True, color=INK)
        F.text(10, cy + CH / 2 + 10, f"grows on {host}'s tail", size=6.5, color=INK2)
        F.text(X(rhi) + CW + 6, cy + CH / 2 - 5,
               f'W writes {host}[{wlo}–{whi}]', size=7, color=INK)
        F.text(X(rhi) + CW + 6, cy + CH / 2 + 6,
               f'R reads {tname}[{rlo}–{rhi}], {len(eq)} ‘=’',
               size=7, color=INK)
        if cut:
            cx0, cx1 = X(rlo), X(rhi) + CW
            yb = cy + CH + 5
            F.path([(cx0 + 1, yb - 3), (cx0 + 1, yb), (cx1 - 1, yb), (cx1 - 1, yb - 3)], VIOLET, sw=1)
            plen = len(prod[1])
            F.text((cx0 + cx1) / 2, yb + 8,
                   f'released as a product ({plen} symbols) by % at s{cut["step"]}, cut at F={cut["Fp"]}',
                   size=7, anchor='middle', color=INK)

    # ---- I runs and jumps
    for d in drawn:
        yy = (y_lane0 - LANE * d['lane']) if d['side'] == 1 else (y_parlane0 - LANE * d['lane'])
        lo, hi = min(d['pos']), max(d['pos'])
        F.path([(X(lo) + 1, yy), (X(hi) + CW - 1, yy)], BLUE, sw=1.4, arrow=True)
        s0, s1 = d['steps'][0], d['steps'][-1]
        F.text(X(lo) - 2, yy, f's{s0}' if s0 == s1 else f's{s0}–{s1}', size=7, anchor='end')
    k_back = 0
    for (s1, p1, s2, p2), j in jumps.items():
        n = j['n']; lab = f'×{n}' if n > 1 else f's{j["steps"][0]}'
        if s1 != s2:
            top = y_gap0 + 4
            bot = (y_parlane0 - LANE * max(0, nl_par - 1) - 5) if nl_par else y_par - 12
            a, b = ((XC(p1), top), (XC(p2), bot)) if s1 == 1 else ((XC(p1), bot), (XC(p2), top))
            F.path([a, b], BLUE, sw=1.1, arrow=True)
            F.text((a[0] + b[0]) / 2 + (-5 if s1 == 1 else 5), (top + bot) / 2,
                   f'^A: I to {"partner" if s1 == 1 else "own"} ({lab})', size=7,
                   anchor='end' if s1 == 1 else 'start')
        elif p2 < p1 and s1 == 1:
            y0 = y_lane0 - LANE * max(dd['lane'] for dd in drawn if dd['side'] == 1) - 3
            top = y_arc_top + 12 * k_back
            a, b = (XC(p1), y0), (XC(p2), y0)
            F.path([a, (a[0], top), (b[0], top), b], BLUE, sw=1.1, arrow=True, curve=True)
            F.text(max(a[0], b[0]) + 6, top + 6, f'loop {lab}', size=7)
            k_back += 1
        elif p2 < p1:
            yb = y_parlane0 - LANE * max(0, nl_par - 1) - 3
            a, b = (XC(p1), yb), (XC(p2), yb)
            F.path([a, (a[0], yb - 14), (b[0], yb - 14), b], BLUE, sw=1.1, arrow=True, curve=True)

    if not exec_[0] and not any(r['Rs'] == 0 or r['Ws'] == 0 or r['Fs'] == 0 for r in rows):
        F.text(XC(len(par) / 2), (y_gap0 + y_par) / 2, f'no pointer on the partner strand in any of the {len(rows)} steps',
               size=7.5, anchor='middle', color=INK2)
    for k, n in enumerate(notes):
        F.text(10, y_notes + 15 * k, n, size=8, mono=n.startswith('  '), color=INK if not n.startswith('#') else INK2)
    return F, width, height


# ---------------------------------------------------------------- backends
def esc_xml(s):
    return s.replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')


def to_svg(F, W, H):
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
         '<defs><marker id="ah" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6" markerHeight="6" '
         'orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="context-stroke"/></marker>'
         + ''.join(f'<marker id="ah{c[1:]}" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6" markerHeight="6" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="{c}"/></marker>'
                   for c in (BLUE, ORANGE, AQUA, VIOLET, INK))
         + '</defs>',
         f'<rect x="0" y="0" width="{W}" height="{H}" fill="#ffffff"/>']
    for p in F.p:
        if p[0] == 'rect':
            _, x, y, w, h, fill, stroke, sw = p
            st = f' stroke="{stroke}" stroke-width="{sw}"' if stroke else ''
            o.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w}" height="{h}" fill="{fill}"{st}/>')
        elif p[0] == 'text':
            _, x, y, s, size, anchor, color, mono, bold = p
            if not s:
                continue
            fam = 'DejaVu Sans Mono,monospace' if mono else 'DejaVu Sans,Helvetica,Arial,sans-serif'
            o.append(f'<text x="{x:.1f}" y="{y:.1f}" font-family="{fam}" font-size="{size}" '
                     f'text-anchor="{anchor}" dominant-baseline="central" fill="{color}"'
                     + (' font-weight="bold"' if bold else '') + f' xml:space="preserve">{esc_xml(s)}</text>')
        else:
            _, pts, color, sw, arrow, dash, curve = p
            if curve:
                (a, c1, c2, b) = pts
                d = f'M{a[0]:.1f},{a[1]:.1f} C{c1[0]:.1f},{c1[1]:.1f} {c2[0]:.1f},{c2[1]:.1f} {b[0]:.1f},{b[1]:.1f}'
            else:
                d = 'M' + ' L'.join(f'{x:.1f},{y:.1f}' for x, y in pts)
            o.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{sw}"'
                     + (' stroke-dasharray="3,2"' if dash else '')
                     + (f' marker-end="url(#ah{color[1:]})"' if arrow else '') + '/>')
    o.append('</svg>')
    return '\n'.join(o) + '\n'


TEXSPECIAL = {'\\': r'\textbackslash{}', '$': r'\$', '%': r'\%', '^': r'\^{}', '}': r'\}',
              '{': r'\{', '#': r'\#', '&': r'\&', '_': r'\_', '~': r'\~{}', '>': r'\textgreater{}',
              '<': r'\textless{}', '–': '--', '×': r'$\times$', '‘': '`', '’': "'",
              '⋗': r'$\gtrdot$', '▶': r'$\blacktriangleright$', '→': r'$\rightarrow$'}


def esc_tex(s):
    return ''.join(TEXSPECIAL.get(c, c) for c in s)


def to_tikz(F, W, H):
    cols = {}
    def cname(c):
        if c not in cols:
            cols[c] = f'c{len(cols)}'
        return cols[c]
    body = []
    for p in F.p:
        if p[0] == 'rect':
            _, x, y, w, h, fill, stroke, sw = p
            body.append(f'\\filldraw[fill={cname(fill)},draw={cname(stroke or fill)},line width={sw*0.75:.2f}pt] '
                        f'({x:.1f},{y:.1f}) rectangle ({x+w:.1f},{y+h:.1f});')
        elif p[0] == 'text':
            _, x, y, s, size, anchor, color, mono, bold = p
            if not s:
                continue
            a = {'start': 'west', 'middle': 'center', 'end': 'east'}[anchor]
            fnt = ('\\ttfamily' if mono else '\\sffamily') + ('\\bfseries' if bold else '')
            body.append(f'\\node[anchor={a},inner sep=0pt,text={cname(color)},'
                        f'font={{\\fontsize{{{size*0.75:.1f}}}{{{size*0.9:.1f}}}\\selectfont{fnt}}}] '
                        f'at ({x:.1f},{y:.1f}) {{{esc_tex(s)}}};')
        else:
            _, pts, color, sw, arrow, dash, curve = p
            opt = [f'draw={cname(color)}', f'line width={sw*0.75:.2f}pt']
            if arrow:
                opt.append('-{Stealth[length=4pt]}')
            if dash:
                opt.append('dash pattern=on 2.25pt off 1.5pt')
            if curve:
                a, c1, c2, b = pts
                d = f'({a[0]:.1f},{a[1]:.1f}) .. controls ({c1[0]:.1f},{c1[1]:.1f}) and ({c2[0]:.1f},{c2[1]:.1f}) .. ({b[0]:.1f},{b[1]:.1f})'
            else:
                d = ' -- '.join(f'({x:.1f},{y:.1f})' for x, y in pts)
            body.append(f'\\draw[{",".join(opt)}] {d};')
    head = ['% Generated by mechfig.py from a smol-react --steptrace trace. Not compiled here',
            '% (no LaTeX on the build machines); the SVG/PNG are drawn from the same coordinates.',
            '\\documentclass[tikz,border=4pt]{standalone}',
            "\\usepackage[T1]{fontenc}",
            '\\usetikzlibrary{arrows.meta}',
            '\\usepackage{amssymb}']
    head += [f'\\definecolor{{{n}}}{{HTML}}{{{c[1:].upper()}}}' for c, n in cols.items()]
    head += ['\\begin{document}',
             '% 1 unit = 0.75pt (one SVG px); y axis points down as in the SVG',
             '\\begin{tikzpicture}[x=0.75pt,y=-0.75pt]']
    return '\n'.join(head + body + ['\\end{tikzpicture}', '\\end{document}']) + '\n'


def to_png(F, W, H, out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle, FancyArrowPatch, PathPatch
    from matplotlib.path import Path
    fig = plt.figure(figsize=(W / 100, H / 100), dpi=100)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis('off')
    pt = 0.72  # 1 px at 100 dpi
    for p in F.p:
        if p[0] == 'rect':
            _, x, y, w, h, fill, stroke, sw = p
            ax.add_patch(Rectangle((x, y), w, h, facecolor=fill, edgecolor=stroke or fill, linewidth=sw * pt))
        elif p[0] == 'text':
            _, x, y, s, size, anchor, color, mono, bold = p
            if not s:
                continue
            ax.text(x, y, s, fontsize=size * pt, ha={'start': 'left', 'middle': 'center', 'end': 'right'}[anchor],
                    va='center', color=color, family='DejaVu Sans Mono' if mono else 'DejaVu Sans',
                    weight='bold' if bold else 'normal', parse_math=False)
        else:
            _, pts, color, sw, arrow, dash, curve = p
            if curve:
                path = Path(pts, [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4])
            else:
                path = Path(pts, [Path.MOVETO] + [Path.LINETO] * (len(pts) - 1))
            if arrow:
                ax.add_patch(FancyArrowPatch(path=path, arrowstyle='-|>', mutation_scale=7,
                                             color=color, linewidth=sw * pt,
                                             linestyle='--' if dash else '-', shrinkA=0, shrinkB=0))
            else:
                ax.add_patch(PathPatch(path, facecolor='none', edgecolor=color, linewidth=sw * pt,
                                       linestyle=(0, (3, 2)) if dash else '-'))
    fig.savefig(out, dpi=200, facecolor='white')


if __name__ == '__main__':
    trace, ownl, parl, title, notesf, outbase = sys.argv[1:7]
    title = '' if title == '-' else title
    notes = [] if notesf == '-' else [l.rstrip('\n') for l in open(notesf)]
    F, W, H = build(trace, ownl.split('|'), parl.split('|'), title, notes)
    open(outbase + '.svg', 'w').write(to_svg(F, W, H))
    open(outbase + '.tex', 'w').write(to_tikz(F, W, H))
    if len(sys.argv) > 7 and sys.argv[7] == 'png':
        to_png(F, W, H, outbase + '.png')
    print(f'{outbase}: {W}x{H}, {len(F.p)} primitives')
