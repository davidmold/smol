#!/usr/bin/env python3
"""ZP Step 18 check (David, 28 Dec 2026): compile the LaTeX that the editor's "Download LaTeX" gives (latex_plan in
zymeplan_zp15.py) for every plan in the editor's drop-down, with pdflatex, and make a PNG of copyoff.

Each plan's fragment is pasted, unchanged, into a minimal article that loads only amssymb, longtable and array, as the fragment's header says.
Reported per plan: whether it builds (latexmk -pdf, -halt-on-error), the LaTeX errors, any overfull boxes (text running
off the page), and the page count (the longtable breaks across pages).

Usage: python zp18_latex_check.py [smol-pages clone]   (writes data/zp18_latex/, zp18_copyoff_latex.png and .tex)
"""
import json, os, re, shutil, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zymeplan_zp15 as Z

PAGES = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "smol-pages")
OUT = os.path.join(HERE, "data", "zp18_latex")
DOC = r"""\documentclass[11pt]{article}
\usepackage[a4paper,margin=2cm]{geometry}
\usepackage{amssymb,longtable,array}
\pagestyle{empty}
\begin{document}
%s
\end{document}
"""


def build(name, frag, d):
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "plan.tex"), "w").write(DOC % frag)
    # latexmk runs pdflatex as often as needed: a longtable settles its column widths on the second run
    p = subprocess.run(["latexmk", "-pdf", "-interaction=nonstopmode", "-halt-on-error", "plan.tex"], cwd=d,
                       capture_output=True, text=True, timeout=300)
    log = open(os.path.join(d, "plan.log"), encoding="latin-1").read() if os.path.exists(os.path.join(d, "plan.log")) else ""
    errs = re.findall(r"^! (.*)$", log, re.M)
    over = re.findall(r"^(Overfull \\[hv]box \([\d.]+pt too \w+\))", log, re.M)
    pages = re.search(r"Output written on plan\.pdf \((\d+) page", log)
    return dict(name=name, ok=p.returncode == 0 and not errs, errors=errs, overfull=over,
                pages=int(pages.group(1)) if pages else 0)


def main():
    plans = json.load(open(os.path.join(PAGES, "docs/tango-qa/zymeplan-editor/plans.json")))["plans"]
    if os.path.isdir(OUT):
        shutil.rmtree(OUT)
    res = []
    for i, p in enumerate(plans):
        r = build(p["name"], Z.latex_plan(p["text"]), os.path.join(OUT, f"p{i:02d}"))
        res.append(r)
        tall = any("vbox" in o for o in r["overfull"])
        wide = [o for o in r["overfull"] if "hbox" in o]
        print(f"plan {i + 1}/{len(plans)} {'builds' if r['ok'] else 'FAILS '} "
              f"{'TALLER THAN A PAGE ' if tall else ''}{len(wide)} too wide  {p['name'][:60]}"
              + (f"\n    {r['errors'][:2]}" if r["errors"] else ""))
    json.dump(res, open(os.path.join(OUT, "results.json"), "w"), indent=1)
    ok = sum(r["ok"] for r in res)
    print(f"{ok}/{len(res)} plans build; pages: {[r['pages'] for r in res]}; overfull vbox: "
          f"{sum(any('vbox' in o for o in r['overfull']) for r in res)}; with over-wide lines: "
          f"{sum(any('hbox' in o for o in r['overfull']) for r in res)}")
    # two fragments pasted into one document (the macros and lengths must not clash)
    two = build("two fragments in one document", Z.latex_plan(plans[2]["text"]) + "\n\\bigskip\n" +
                Z.latex_plan(plans[3]["text"]), os.path.join(OUT, "two"))
    print(f"two fragments in one document: {'builds' if two['ok'] else 'FAILS ' + str(two['errors'][:2])}")
    # the PNG of copyoff (Susan's four stages), cropped to the text
    k = next(i for i, p in enumerate(plans) if p["name"].startswith("copyoff"))
    d = os.path.join(OUT, f"p{k:02d}")
    subprocess.run(["pdftoppm", "-png", "-r", "200", "-singlefile", "-cropbox", "plan.pdf", "copyoff"], cwd=d,
                   check=True, timeout=120)
    dest = HERE                                         # the thread archive copies them to the ZP18 page
    from PIL import Image, ImageChops                    # trim the white page margin, keeping a small border
    im = Image.open(os.path.join(d, "copyoff.png")).convert("RGB")
    box = ImageChops.difference(im, Image.new("RGB", im.size, "white")).getbbox()
    im.crop((max(box[0] - 40, 0), max(box[1] - 40, 0), min(box[2] + 40, im.width), min(box[3] + 40, im.height))) \
        .save(os.path.join(dest, "zp18_copyoff_latex.png"))
    shutil.copy(os.path.join(d, "plan.tex"), os.path.join(dest, "zp18_copyoff_latex.tex"))
    print("png written; done")


if __name__ == "__main__":
    main()
