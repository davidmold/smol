#!/usr/bin/env python3
"""ZP Step 16 (Susan Stepney, 28 Dec 2026; exploratory). Builds the web ZymePlan editor into the pages clone:
smol-pages/docs/tango-qa/zymeplan-editor/. It copies the editor (analyses/web/zymeplan-editor/), the interpreter
itself (analyses/zymeplan_zp15.py, which the page runs with Pyodide, so the stand-alone and web interpreters are the
same file) and the language definition, and writes plans.json: the plans in the editor's drop-down menu, cut from
zymeplan_examples_zp15.txt, zp15_designs.txt and the error cases of zp15_errors.py.
Check (item 4, keep in sync): the copied interpreter must be byte-identical to analyses/zymeplan_zp15.py, and every
plan in the menu must give the same result as the stand-alone check.
Usage: zp16_build_editor.py PAGES_CLONE   (ends with "done")
"""
import datetime, hashlib, json, os, shutil, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zymeplan_zp15 as Z  # noqa: E402
import zp15_errors as ERR  # noqa: E402
import zymecode_zp21 as ZC  # noqa: E402

EX = open(os.path.join(HERE, "zymeplan_examples_zp15.txt"), encoding="utf-8").read()
DES = open(os.path.join(HERE, "zp15_designs.txt"), encoding="utf-8").read()


def chunks(text):
    """definition name -> its text (with the comment lines just above it), and its uses."""
    lines = text.split("\n")
    defs = Z.parse(text)
    starts = [d["line"] for d in defs]
    out = {}
    for k, d in enumerate(defs):
        a = d["line"]
        while a > 1 and lines[a - 2].lstrip().startswith(("--", "%--")):
            a -= 1
        b = starts[k + 1] - 1 if k + 1 < len(defs) else len(lines)
        while b > a and (not lines[b - 1].strip() or lines[b - 1].lstrip().startswith(("--", "%--"))):
            b -= 1
        uses = set()
        chains = [d["chain"]] if d["kind"] == "def" else [e["chain"] for e in d["entries"] if e["op"] == "⋗"]
        for ch in chains:
            uses |= {sg["name"] for sg in ch if sg["kind"] == "use"}
        out[d["name"]] = ("\n".join(lines[a - 1:b]), uses)
    return out


def bundle(text, names):
    """The definitions named, with everything they use, in file order."""
    C = chunks(text)
    want, todo = [], list(names)
    while todo:
        n = todo.pop()
        if n not in want and n in C:
            want.append(n)
            todo += list(C[n][1])
    order = [n for n in C if n in want]
    return "\n\n".join(C[n][0] for n in order) + "\n"


HEAD = ""        # ZP Step 19 (Susan, item 7): the plans no longer start with two lines about the editor

if __name__ == "__main__":
    out = os.path.join(sys.argv[1], "docs", "tango-qa", "zymeplan-editor")
    os.makedirs(out, exist_ok=True)
    for f in ("index.html", "app.js", "app.css"):
        shutil.copy(os.path.join(HERE, "web", "zymeplan-editor", f), os.path.join(out, f))
    for f in ("zymeplan_zp15.py", "zymeplan_definition_zp15.md", "zymecode_zp21.py"):    # ZP Step 21: the compiler
        shutil.copy(os.path.join(HERE, f), os.path.join(out, f))
    plans = []
    ex = [("copyoff, Susan's four stages", ["copyoff"]),
          ("the parasite pair, with its table", ["parasite"]),
          ("copyback (copyoff with the strands swapped)", ["copyback"]),
          ("twocopy (two copies, and a copy of a copy)", ["twocopy"]),
          ("copyall (a bare copy, pointer facts)", ["copyall"]),
          ("recopy (a copy of a copy)", ["recopy"]),
          ("copycut", ["copycut"]),
          ("park (pointers and toggles)", ["park"])]
    for name, ns in ex:
        plans.append(dict(group="Worked examples", name=name, text=HEAD + bundle(EX, ns)))
    plans.append(dict(group="Worked examples", name="all the worked examples (11 chains)", text=EX))
    plans.append(dict(group="Worked examples", name="founder: copies another molecule of its kind (ZP Step 24)",
                      text=HEAD + open(os.path.join(HERE, "zp24_founder.txt"), encoding="utf-8").read()))
    for n in ("regrow", "shedover", "autocopyoff-run", "retail", "regrow-over-onto", "release", "graft", "pinch",
              "spit2", "shed-regrow"):
        plans.append(dict(group="ZPA designs (specification ⊑ design ⊑ lowered)", name=n, text=HEAD + bundle(DES, [n])))
    plans.append(dict(group="ZPA designs (specification ⊑ design ⊑ lowered)", name="all 30 ZPA designs", text=DES))
    for kind, what, base, old, new in ERR.CASES:
        if old is None:                                   # the worked examples before lowering
            plans.append(dict(group="With an error (from zp15_errors.py)", name=f"{kind}: {what}",
                              text=f"%-- {kind}: {what}\n%-- Put the cursor in a definition and press 'Add lowered "
                                   "stage'.\n\n" + bundle(base, ["virulent", "recopy", "park"])))
            continue
        text = ERR.apply(base, old, new)
        # the definition the change is in (by the first changed line)
        k = text.index(new) if new else 0
        line = text[:k].count("\n") + 1
        try:
            defs = Z.parse(text)
            d = max((d for d in defs if d["line"] <= line), key=lambda d: d["line"])
            body = bundle(text, [d["name"]])
        except Z.Issue:                                  # a syntax error: cut by hand around the change
            src = base.split("\n")
            dd = Z.parse(base)
            lb = base[:base.index(old)].count("\n") + 1
            d = max((d for d in dd if d["line"] <= lb), key=lambda d: d["line"])
            body = bundle(base, [d["name"]]).replace(old, new, 1)
        plans.append(dict(group="With an error (from zp15_errors.py)", name=f"{kind}: {what}",
                          text=f"%-- {kind}: {what}\n\n" + body))
    plans.insert(0, dict(group="Start", name="new plan (an empty editor)", text=""))     # ZP Step 18, item 3
    plans.insert(1, dict(group="Start", name="new plan from a template", text=HEAD + "newplan(Y, X) ≜\n  { Y , X }\n  { Y , X , X^1 }\n"
                      "⊑ { Y , X }\n  %-- actions here\n  { Y , X , X^1 }\n"))
    sha = hashlib.sha256(open(os.path.join(HERE, "zymeplan_zp15.py"), "rb").read()).hexdigest()
    same = open(os.path.join(out, "zymeplan_zp15.py"), "rb").read() == open(os.path.join(HERE, "zymeplan_zp15.py"), "rb").read()
    # ZP Step 17: the drop-down holds the plans pretty-printed (Z.format_plan), and the layout must not change
    # what the interpreter says: the same problems, at the same (moved) lines, and the same length conditions.
    results, kept = {}, 0
    for p in plans:
        new, where = Z.format_plan(p["text"])
        a, b = json.loads(Z.web_check(p["text"])), json.loads(Z.web_check(new))
        moved = [dict(e, line=e["line"] and where[e["line"] - 1]) for e in a["issues"]]
        if moved == b["issues"] and a["chains"] == b["chains"] and Z.format_plan(new)[0] == new:
            kept += 1
        else:
            print("  LAYOUT CHANGED THE RESULT:", p["name"], a["issues"], b["issues"])
        p["text"] = new
        results[p["name"]] = b["summary"]
    json.dump(dict(interpreter="zymeplan_zp15.py (ZP Step 15)", sha256=sha, built=datetime.date.today().isoformat(),
                   plans=plans, expected=results),
              open(os.path.join(out, "plans.json"), "w"), ensure_ascii=False, indent=1)
    print(f"editor in {out}: {len(plans)} plans; interpreter copy identical: {same}; sha256 {sha[:12]}")
    tex = sum(1 for p in plans if Z.latex_plan(p["text"]).count("\\begin{longtable}") == (1 if p["text"].strip() else 0))   # ZP Step 18
    print(f"LaTeX written for {tex}/{len(plans)} plans")
    print(f"pretty-printing kept the result (and is idempotent) for {kept}/{len(plans)} plans")
    # ZP Step 21: the compiler copy is the same file, and every definition and table in the menu's error-free plans
    # compiles to strands that the Python copy of smol runs as the final SStr line says
    zsame = open(os.path.join(out, "zymecode_zp21.py"), "rb").read() == open(os.path.join(HERE, "zymecode_zp21.py"), "rb").read()
    nz, okz = 0, 0
    for p in plans:
        if p["group"].startswith(("With an error", "Start")):          # errors, and the empty and template plans
            continue
        for d in Z.parse(p["text"]):
            r = json.loads(ZC.web_compile(p["text"], d["name"]))
            nz += 1
            okz += bool(r["ok"] and all(e["ok"] for e in r["entries"]))
            if not (r["ok"] and all(e["ok"] for e in r["entries"])):
                print("  ZYMECODE:", p["name"], d["name"], r.get("error"))
    print(f"compiler copy identical: {zsame}; ZymeCode compiled and ran as planned for {okz}/{nz} definitions in the menu")
    for p in plans:
        print(f"  [{p['group'][:22]:22s}] {p['name'][:60]:60s} {results[p['name']] or 'no problems'}")
    print("done")
