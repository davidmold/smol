#!/usr/bin/env python3
"""Two-strand pointer diagram from a smol-react --steptrace trace.

usage: mechfig.py TRACE OWN_LABEL PARTNER_LABEL TITLE NOTES.txt OUTBASE [png]

TRACE is the output of `smol-react PAIRS 1001 --compat --steptrace --pointers PTR`
cut down to one reaction (PAIR line, T lines, PROD, END).  T lines are
  T step op Iside Ipos Rside Rpos Wside Wpos Fside Fpos ownlen partnerlen
with side 1 = own (the molecule execution starts on, string1) and 0 = partner, giving the
pointer state *before* the op on that line executes.

Rebuild the card figures from this directory:
  python3 mechfig.py trace_machinery.txt 'R|string1 (side 1)' 'P|partner' - - fig_machinery png
  python3 mechfig.py trace_catalytic.txt 'P|string1 (side 1)' 'R|partner' - - fig_catalytic png

Writes OUTBASE.tex (standalone TikZ), OUTBASE.svg, and with the extra argument
`png`, OUTBASE.png via matplotlib. All three share one list of primitives.

The copy folds under its template. Aqua lines pair cells and orange marks reads.
Blue arrows show I runs, returns and strand changes. Dark blue highlights the
executed = cells and violet links the cut to its product. The key reports the
executor, read and write ranges, and release step and position.
TITLE or NOTES.txt may be `-` (none): for a paper, put the title and the step notes
in the caption or a table rather than in the figure.
"""
import sys

INK, INK2, AXIS, WHITE = '#172942', '#50617a', '#bccada', '#ffffff'
BLUE, NAVY, ORANGE, VIOLET = '#205ac0', '#143f89', '#c45a14', '#7247b8'
TEAL, AQUA = '#087667', '#72c2b2'
TINT_EXEC, TINT_COPY, CELL = '#d7e8ff', '#d1f3e9', '#edf1f6'
PAD, CH, LANE, COPY_GAP = 24, 34, 26, 29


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
    _, rows, prod, own0, par = parse(trace)  # after the product was cut off
    eq = [r for r in rows if r['op'] == '=']
    cut = [r for r in rows if r['op'] == '%' and prod and r['step'] == prod[0] - 1]
    cut = cut[0] if cut else None
    tside = eq[0]['Rs'] if eq else None       # template strand (where R read)
    wlo = min(r['Wp'] for r in eq) if eq else 0
    whi = max(r['Wp'] for r in eq) if eq else 0

    # Fit long molecules by tightening the pitch, keeping the annotations legible.
    ncols = max(len(own0), len(par), 1)
    pitch = max(13, min(20, 900 // ncols))
    left = max(124, 32 + 6 * max(len(own_label[1]), len(par_label[1])))
    width = left + pitch * ncols + PAD
    idle = not any(0 in (r['Is'], r['Rs'], r['Ws'], r['Fs']) for r in rows)
    if idle:
        width = max(width, left + 330)
    if eq:
        width = max(width, 660)  # space for the four entries in the key
    if title:
        width = max(width, 2 * PAD + 13 * len(title))
    if notes:
        width = max(width, 2 * PAD + 8 * max(map(len, notes)))

    def x(i):
        return left + pitch * i

    def center(i):
        return x(i) + pitch / 2

    rs = runs(rows)
    drawn = []
    lanes = {0: [], 1: []}
    for r in rs:
        side = r['side']
        lo, hi = r['pos'][0], r['pos'][-1]
        if any(d['side'] == side and d['pos'][0] <= lo and hi <= d['pos'][-1] for d in drawn):
            continue  # the return arrow counts these repeats
        s0, s1 = r['steps'][0], r['steps'][-1]
        r['label'] = f's{s0}' if s0 == s1 else f's{s0}–{s1}'
        # Reserve room for the step label as well as the arrow.
        start, end = x(lo) - 12 - 10 * len(r['label']), x(hi + 1)
        for k, spans in enumerate(lanes[side]):
            if all(end < a or start > b for a, b in spans):
                break
        else:
            k = len(lanes[side])
            lanes[side].append([])
        lanes[side][k].append((start, end))
        r['lane'] = k
        drawn.append(r)

    jumps = {}
    for a, b in zip(rs, rs[1:]):
        key = (a['side'], a['pos'][-1], b['side'], b['pos'][0])
        jumps.setdefault(key, []).append(b['steps'][0])
    toggles = any(s != t for s, _, t, _ in jumps)

    # Each strand has a stack of return arcs, forward runs and position labels.
    # Leave the space between stacks free for toggles.
    F = Fig()
    y = PAD
    if title:
        F.text(PAD, y + 10, title, size=19, bold=True)
        y += 40
    seqs = {1: own0, 0: par}
    labels = {1: own_label, 0: par_label}
    row_y, lane_y, arc_y = {}, {}, {}
    for side in (1, 0):
        if side == 0:
            gap_top = y
            y += 84 if toggles else 58 if idle else 26
            gap_bottom = y
        n_back = sum(s == t == side and j < i for s, i, t, j in jumps)
        if n_back:
            y += 38 + LANE * (n_back - 1)
        arc_y[side] = y
        y += LANE * len(lanes[side])
        lane_y[side] = y - 12
        row_y[side] = y + 24
        y = row_y[side] + CH
        if side == tside:
            copy_y = y + COPY_GAP
            y = copy_y + CH + (14 if cut else 0)

    def row_label(yy, name, detail, color=INK):
        F.text(left - 16, yy + 7, name, size=20, anchor='end', bold=True, color=color)
        F.text(left - 16, yy + 28, detail, size=12, anchor='end', color=INK2)

    def cell(i, yy, ch, fill, color, bold=False):
        F.rect(x(i) + 0.5, yy, pitch - 1, CH, fill)
        F.text(center(i), yy + CH / 2, ch, size=min(19, pitch * 1.25),
               anchor='middle', color=color, mono=True, bold=bold)

    executed = {(r['Is'], r['Ip']) for r in rows}
    copies = {(r['Is'], r['Ip']) for r in eq}
    for side, sq in seqs.items():
        yy = row_y[side]
        row_label(yy, *labels[side])
        for i, ch in enumerate(sq):
            if cut and (side, i) == (cut['Is'], cut['Ip']):
                cell(i, yy, ch, VIOLET, WHITE, True)
            elif (side, i) in copies:
                cell(i, yy, ch, BLUE, WHITE, True)
            elif (side, i) in executed:
                cell(i, yy, ch, TINT_EXEC, NAVY, True)
            else:
                cell(i, yy, ch, CELL, INK2)
        for i in range(0, len(sq), 10):
            F.text(center(i), yy - 14, str(i), size=12, anchor='middle', color=INK2)
            F.path([(center(i), yy - 6), (center(i), yy - 1)], AXIS, sw=1)

    if eq:
        # Pair each read with its write, retaining the trace's product symbols.
        base = cut['Fp'] if cut else wlo
        rlo, rhi = min(r['Rp'] for r in eq), max(r['Rp'] for r in eq)
        x0, x1 = x(rlo) + 1, x(rhi + 1) - 1
        read_y = row_y[tside] + CH + 4
        length = len(prod[1]) if prod else len(eq)
        row_label(copy_y, 'Copy', f'{length} symbols', TEAL)
        for r in eq:
            k = r['Rp']
            offset = r['Wp'] - base
            ch = prod[1][offset] if prod and 0 <= offset < len(prod[1]) else seqs[tside][k]
            F.path([(center(k), read_y), (center(k), copy_y)], AQUA, sw=1.3)
            cell(k, copy_y, ch, TINT_COPY, TEAL, True)
        F.path([(x0, read_y), (x1, read_y)], ORANGE, sw=3)
        if cut:
            yb = copy_y + CH + 10
            F.path([(x0, yb - 6), (x0, yb), (x1, yb), (x1, yb - 6)], VIOLET, sw=2)

    for d in drawn:
        yy = lane_y[d['side']] - LANE * d['lane']
        start, end = x(d['pos'][0]) + 1, x(d['pos'][-1] + 1) - 1
        F.path([(start, yy), (end, yy)], BLUE, sw=2, arrow=True)
        F.text(start - 9, yy, d['label'], size=14, anchor='end', color=BLUE, bold=True)

    for (s, i, t, j), steps in jumps.items():
        lab = f'×{len(steps)}' if len(steps) > 1 else f's{steps[0]}'
        a, b = center(i), center(j)
        if s != t:
            # A short vertical tangent at each end points to the exact column.
            top, bot = gap_top + 6, gap_bottom - 6
            start, end = (top, bot) if s == 1 else (bot, top)
            mid = (top + bot) / 2
            F.path([(a, start), (a, mid), (b, mid), (b, end)], BLUE, sw=2, arrow=True, curve=True)
            on_left = s == 1 or max(a, b) + 120 > width
            label_x = min(a, b) - 12 if on_left else max(a, b) + 12
            F.text(label_x, mid, f'^A to {labels[t][0]} ({lab})',
                   size=14, anchor='end' if on_left else 'start', color=BLUE, bold=True)
        elif j < i:
            end = arc_y[s]
            top = end - 38
            F.path([(a, end), (a, top), (b, top), (b, end)], BLUE, sw=2, arrow=True, curve=True)
            if a + 116 <= width:
                F.text(a + 12, top + 12, f'loop {lab}', size=15, color=BLUE, bold=True)
            else:
                F.text(b - 12, top + 12, f'loop {lab}', size=15, anchor='end', color=BLUE, bold=True)
            arc_y[s] -= LANE

    if idle:
        F.text(left, (gap_top + gap_bottom) / 2, f'No pointer visited {par_label[0]} in {len(rows)} steps',
               size=15, color=INK2)

    # Keep pointer ranges out of the right margin, even for a full-length copy.
    if eq:
        host, template = labels[eq[0]['Ws']][0], labels[tside][0]
        executors = ' + '.join(labels[s][0] for s in (1, 0) if any(r['Is'] == s for r in eq))
        key = [('=', BLUE, 'Copy ops', f'{len(eq)} on {executors}'),
               ('R', ORANGE, 'Read', f'{template}[{rlo}–{rhi}]'),
               ('W', TEAL, 'Write', f'{host}[{wlo}–{whi}]')]
        if cut:
            key.append(('%', VIOLET, 'Release', f's{cut["step"]} · F = {cut["Fp"]}'))
        # Beside a short partner and its product, use the free space for a
        # two-column key. A long template gets one line below the strands.
        right = x(len(par))
        if tside == 0 and right + 360 <= width and cut:
            cols = 2
            key_x, key_y = right + 56, row_y[0] + CH / 2
            F.path([(right + 28, key_y - 21), (right + 28, key_y + CH + COPY_GAP + 21)], AXIS, sw=1)
        else:
            cols = len(key)
            key_x, key_y = PAD, y + 64
            F.path([(PAD, y + 26), (width - PAD, y + 26)], AXIS, sw=1)
            y += 86
        for idx, (glyph, color, label, value) in enumerate(key):
            xx = key_x + (idx % cols) * (width - PAD - key_x) / cols
            yy = key_y + (idx // cols) * (CH + COPY_GAP)
            F.rect(xx, yy - 15, 30, 30, color)
            F.text(xx + 15, yy, glyph, size=19, anchor='middle', color=WHITE, mono=True, bold=True)
            F.text(xx + 40, yy - 10, label, size=14, color=color, bold=True)
            F.text(xx + 40, yy + 10, value, size=15)

    if notes:
        y += 20
        for note in notes:
            F.text(PAD, y, note, size=12, mono=note.startswith('  '), color=INK2 if note.startswith('#') else INK)
            y += 19
    return F, width, y + PAD


# ---------------------------------------------------------------- backends
def esc_xml(s):
    return s.replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')


def to_svg(F, W, H):
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
         '<defs><marker id="ah" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6" markerHeight="6" '
         'orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="context-stroke"/></marker>'
         + ''.join(f'<marker id="ah{c[1:]}" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6" markerHeight="6" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="{c}"/></marker>'
                   for c in (BLUE, ORANGE, TEAL, VIOLET, INK))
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


TEXSPECIAL = {'\\': r'\textbackslash{}', '$': r'\$', '%': r'\%', '^': r'\textasciicircum{}', '}': r'\}',
              '{': r'\{', '#': r'\#', '&': r'\&', '_': r'\_', '~': r'\~{}', '>': r'\textgreater{}',
              '<': r'\textless{}', '–': '--', '·': r'$\cdot$', '×': r'$\times$', '‘': '`', '’': "'",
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
            body.append(f'\\filldraw[fill={cname(fill)},draw={cname(stroke) if stroke else "none"},line width={sw*0.75:.2f}pt] '
                        f'({x:.1f},{y:.1f}) rectangle ({x+w:.1f},{y+h:.1f});')
        elif p[0] == 'text':
            _, x, y, s, size, anchor, color, mono, bold = p
            if not s:
                continue
            a = {'start': 'west', 'middle': 'center', 'end': 'east'}[anchor]
            fnt = ('\\ttfamily' if mono else '\\sffamily') + ('\\bfseries' if bold else '')
            body.append(f'\\node[anchor={a},inner sep=0pt,text={cname(color)},'
                        f'font={{\\fontsize{{{size*0.75:.1f}}}{{{size*0.9:.1f}}}\\selectfont{fnt}}}] '
                        f'at ({x:.1f},{y:.1f}) {{\\strut {esc_tex(s)}}};')
        else:
            _, pts, color, sw, arrow, dash, curve = p
            opt = [f'draw={cname(color)}', f'line width={sw*0.75:.2f}pt']
            if arrow:
                opt.append('-{Stealth[length=8pt]}')
            if dash:
                opt.append('dash pattern=on 2.25pt off 1.5pt')
            if curve:
                a, c1, c2, b = pts
                d = f'({a[0]:.1f},{a[1]:.1f}) .. controls ({c1[0]:.1f},{c1[1]:.1f}) and ({c2[0]:.1f},{c2[1]:.1f}) .. ({b[0]:.1f},{b[1]:.1f})'
            else:
                d = ' -- '.join(f'({x:.1f},{y:.1f})' for x, y in pts)
            body.append(f'\\draw[{",".join(opt)}] {d};')
    head = ['% Generated by mechfig.py from a smol-react --steptrace trace.',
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
            ax.add_patch(Rectangle((x, y), w, h, facecolor=fill, edgecolor=stroke or 'none', linewidth=sw * pt))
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
                ax.add_patch(FancyArrowPatch(path=path, arrowstyle='-|>', mutation_scale=12,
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
