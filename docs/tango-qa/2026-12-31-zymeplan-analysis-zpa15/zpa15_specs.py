#!/usr/bin/env python3
"""ZPA Step 15 (Susan Stepney, 31 Dec 2026; exploratory): a ZymeSpec definition for every class of levels L1-L6 of
ZPA 14's M3 pooling, built from the vocabulary in zpa15_vocab.txt (one property per distinction made so far), each
ending in a link to its representative's traced ZymePlan plan (zpa15/plans.zplan, from zpa15_classes.py). Then the
main lineage as one refinement chain, L1 ⊑ L2 ⊑ ... ⊑ L6 ⊑ plan.

The checker (zymespec_ide4, library zymespec_defs.txt + zpa15_vocab.txt) checks that each class formula can hold
and that the representative's specification satisfies it (the link check). A link failure means the value-level
vocabulary misreads that representative (e.g. a release whose total length grows): those are counted per level.
Writes zpa15/classes.zspec and data/zpa15_specs.json.  Usage: zpa15_specs.py  (ends with "done")"""
import json, os, re, sys, time
from multiprocessing import Pool
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zymespec_ide4 as ZS  # noqa: E402
import zymeplan_zp15 as ZPL  # noqa: E402

LIB = open(os.path.join(HERE, "zymespec_defs.txt"), encoding="utf-8").read()
VOC = open(os.path.join(HERE, "zpa15_vocab.txt"), encoding="utf-8").read()

KIND_ALL = {"copy B whole": "all-whole-b", "orig B whole": "all-whole-b", "copy A whole": "all-whole-a",
            "orig A whole": "all-whole-a", "copy B part": "part-b", "orig B part": "part-b",
            "copy A part": "part-a", "orig A part": "part-a", "copy AB chimera": "chimeric"}
KIND_HAS = {"whole B": "has-whole-b", "whole A": "has-whole-a", "part B": "has-part-b", "part A": "has-part-a",
            "chimera AB": "has-chimera"}
FATE = {"unchanged": "kept", "scanned": "kept", "cut": "cut", "grown": "grown", "rearranged": "rearranged",
        "destroyed": "destroyed"}
NPROD = {1: "one-product", 2: "two-products", 3: "three-products"}


def conj(lab):
    """One M3 label (one initiation) -> list of property uses."""
    parts = [p.strip() for p in lab.split(";")]
    uses = []
    if parts[0] == "binds":
        return ["binds(A ⋗ B)"]
    uses.append("copy-out(A ⋗ B)" if parts[0] == "copy" else "release-out(A ⋗ B)")
    if len(parts) > 1:
        kinds = [k.strip() for k in parts[1].strip("{}").split(",")]
        if len(kinds) == 1:
            uses.append(f"{KIND_ALL[kinds[0]]}(A ⋗ B)")
        else:
            for k in kinds:
                c, s, e = k.split()
                uses.append(f"{KIND_HAS[e + ' ' + s]}(A ⋗ B)")
    if len(parts) > 2:
        f = parts[2].split()[1].rstrip(":")
        uses.append(f"a-{FATE[f]}(A ⋗ B)")
    if len(parts) > 3:
        uses.append(f"b-{FATE[parts[3].split()[1]]}(A ⋗ B)")
    if len(parts) > 4:
        uses.append(f"{NPROD.get(int(parts[4].split()[0]), 'four-or-more-products')}(A ⋗ B)")
    return uses


def formula(label):
    alts = [conj(x) for x in label.split(" | ")]
    if len(alts) == 1:
        return " ∧ ".join(alts[0])
    return " ∨ ".join("(" + " ∧ ".join(a) + ")" for a in alts)


def check_one(job):
    chunk, pl = job
    iss, rr = ZS.check(chunk, [LIB, VOC], pl)
    ch = rr["chains"][0] if rr["chains"] else {}
    return ch.get("name", "?"), dict(issues=[e.text() for e in iss if e.kind != "warning"],
                                     warnings=[e.text() for e in iss if e.kind == "warning"],
                                     stages=[s.get("status") for s in ch.get("stages", [])],
                                     notes=ch.get("notes", []),
                                     detail=[{k: s.get(k) for k in ("status", "plan_gives", "note", "why")}
                                             for s in ch.get("stages", [])])


def spec_name(lv, j):
    return f"{lv.lower()}-{j + 1}"


if __name__ == "__main__":
    D = json.load(open(os.path.join(HERE, "data", "zpa15_classes.json")))
    reps = D["reps"]
    plans = []
    for r in reps.values():
        for p in r["plans"]:
            plans.append(dict(name=p["name"], text=p["lowered"] or p["plan"]))
    out = ["-- ZPA Step 15 (exploratory): a ZymeSpec definition for every class of M3 levels L1-L6 (zpa15_specs.py).",
           "-- Vocabulary: zpa15_vocab.txt; plans: plans.zplan (rep-<key>: the class's representative reaction).",
           "-- Name l<level>-<rank>: rank by share of the orig 2222 in vivo products. The comment gives the M3 label.", ""]
    index = []
    for L in D["levels"]:
        lv = L["level"]
        if lv in ("P", "F"):
            continue
        out.append(f"-- ===== {lv} {L['name']} ({len(L['classes'])} classes)")
        for j, c in enumerate(L["classes"]):
            nm = spec_name(lv, j)
            withp = [m for m in [c["rep"]] + c["members"] if reps.get(str(m), {}).get("plans")]
            rp = reps[str(withp[0])]["plans"][0]["name"] if withp else None
            out.append(f"-- {c['share'] * 100:.3f}% of products: {c['label']}")
            out.append(f"{nm}(A ⋗ B) ≜")
            out.append(f"  {formula(c['label'])}")
            if rp:
                out.append(f"⊑ plan {rp}(A, B)")
            else:
                out.append("  -- no traceable representative: no plan link")
            out.append("")
            index.append(dict(level=lv, name=nm, label=c["label"], plan=rp, share=c["share"]))
    text = "\n".join(out)
    os.makedirs(os.path.join(HERE, "zpa15"), exist_ok=True)
    open(os.path.join(HERE, "zpa15", "classes.zspec"), "w", encoding="utf-8").write(text)
    # check definition by definition, so one slow model check is visible
    items = ZS.items_of(text)
    lines = text.split("\n")
    byname = {p["name"]: p for p in plans}
    jobs = []
    for it in items:
        chunk = "\n".join(lines[it["line"] - 1:it["lines"][-1][0]])
        m = re.search(r"⊑ plan ([a-z0-9-]+)\(", chunk)
        jobs.append((chunk, [byname[m.group(1)]] if m else []))
    t0 = time.time()
    with Pool(10) as pool:
        got = []
        for n, g in enumerate(pool.imap(check_one, jobs)):
            got.append(g)
            if n % 50 == 0:
                print(f"  {n}/{len(jobs)} checked ({time.time() - t0:.0f} s)", flush=True)
    res = dict(got)
    for x in index:
        r = res[x["name"]]
        x.update(r)
    summ = Counter()
    for x in index:
        ok = not x["issues"] and all(s in ("ok",) for s in x["stages"])
        summ[(x["level"], "ok" if ok else "problem")] += 1
    print({f"{a} {b}": v for (a, b), v in sorted(summ.items())})
    json.dump(dict(index=index, summary={f"{a} {b}": v for (a, b), v in sorted(summ.items())}),
              open(os.path.join(HERE, "data", "zpa15_specs.json"), "w"), ensure_ascii=False, indent=1)
    print("done")
