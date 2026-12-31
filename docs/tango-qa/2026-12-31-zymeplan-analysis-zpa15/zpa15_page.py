#!/usr/bin/env python3
"""ZPA Step 15 (Susan Stepney, 31 Dec 2026; exploratory): builds zpa15/index.html, zpa15/classes.tsv and
zpa15/lineage.zspec (checked here) from data/zpa15_classes.json and data/zpa15_specs.json.
Usage: zpa15_page.py  (ends with "done")"""
import html, json, os, shutil, sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zpa9_text as TX  # noqa: E402
import zymespec_ide4 as ZS  # noqa: E402
import zpa15_specs as SP  # noqa: E402

OUT = os.path.join(HERE, "zpa15")
D = json.load(open(os.path.join(HERE, "data", "zpa15_classes.json")))
S = json.load(open(os.path.join(HERE, "data", "zpa15_specs.json")))
LV = {L["level"]: L for L in D["levels"]}
REPS, KEYS = D["reps"], D["keys"]
SPEC = {(x["level"], x["label"]): x for x in S["index"]}
esc = html.escape
PROMPT = """ZPA step 15 -- focus on M3 pooling
for each M3 pooling level
1. Give a ZymeSpec of what the classes at that level covers
2. Give ZymePlans of the classes
3. Give a few diverse examples of signatures at that level"""

NEW = {"L1": "nothing: every reaction in these data binds and makes a product",
       "L2": "whether any product holds copied material (copy) or only original material (release)",
       "L3": "the kinds of product: copy or original; from A, B or both (a chimera); a whole strand or a part",
       "L4": "what happens to A: unchanged, scanned in place (all of A, its front, back, a middle stretch, or several "
             "parts: which of A's subunits carry identity copies), cut, grown, rearranged or destroyed",
       "L5": "what happens to B, with the same fates (B's scan extent is not split)",
       "L6": "the number of products",
       "P": "the whole first and last schema, with its subunits and copy paths",
       "F": "every schema in between: the order of the copies and cleaves"}
TOPN = {"L1": 1, "L2": 3, "L3": 10, "L4": 12, "L5": 10, "L6": 10, "P": 8, "F": 6}
NPLAN = {"L1": 1, "L2": 3, "L3": 4, "L4": 4, "L5": 3, "L6": 2, "P": 2, "F": 2}


def plan_of(c):
    for m in [c["rep"]] + c["members"]:
        r = REPS.get(str(m))
        if r and r.get("plans"):
            return r
    return None


def plan_name(k):
    r = REPS.get(str(k))
    return ",".join(p["name"] for p in r["plans"]) if r and r.get("plans") else "none"


def sig_rows(k):
    """Full signature rows (Book, Unicode) of joint key k, one list per initiation."""
    return [TX.render(json.loads(f), "uni")[0] for f in KEYS[str(k)]["full"].split(" | ")]


def overall(k):
    return " | ".join(TX.render(json.loads(p), "uni")[1] for p in KEYS[str(k)]["prop"].split(" | "))


def pct(x):
    return f"{x * 100:.2f}%" if x >= 0.0001 else f"{x * 100:.4f}%"


def spec_ok(x):
    return x is not None and not x["issues"] and all(s == "ok" for s in x["stages"])


def examples(lv, cls):
    """[(label, key)]: a few diverse signatures at the level. Up to four children of the biggest parent with several
    children (they differ in this level's new distinction), then the biggest classes under two other parents."""
    if lv == "L1":
        # one each from the four biggest L3 classes of different kinds (B whole, chimera, B part, A whole)
        return [(f"{c['label']} ({pct(c['share'])})", c["rep"]) for c in LV["L3"]["classes"][:4]]
    groups = {}
    for c in cls:
        groups.setdefault(c["parent"], []).append(c)
    big = [g for g in groups.values() if len(g) >= 2]
    if lv == "F":       # the property signatures with more than one full signature: three of them, all their forms
        big.sort(key=lambda g: -sum(c["share"] for c in g))
        return [(f"{pct(c['share'])}; in property class {overall(c['rep'])}", c["rep"]) for g in big[:3] for c in g]
    if not big:
        return [(c["label"], c["rep"]) for c in cls[:4]]
    g0 = max(big, key=lambda g: sum(c["share"] for c in g))
    pick = g0[:4]
    others = [c for c in cls if c["parent"] != g0[0]["parent"]]
    seen = set()
    for c in others:
        if c["parent"] not in seen and len(seen) < 2:
            seen.add(c["parent"])
            pick.append(c)
    def lab(c):
        if lv in ("P", "F"):
            return f"{pct(c['share'])}; in {lv == 'P' and 'L6' or 'property'} class " + (
                c["parent"] if lv == "P" else overall(c["rep"]))
        return f"{c['label']} ({pct(c['share'])})"
    return [(lab(c), c["rep"]) for c in pick]


# ------------------------------------------------------------------ the lineage chains
def lineage(name, l6label, why):
    c6 = next(c for c in LV["L6"]["classes"] if c["label"] == l6label)
    r = plan_of(c6)
    uses = SP.conj(l6label)
    lab = {1: "L2 copy or release", 2: "L3 what is copied", 3: "L4 how A is changed (a scan is invisible here)",
           4: "L5 fate of B", 5: "L6 number of products"}
    lines = [f"-- {why}", f"{name}(A ⋗ B) ≜", "  binds(A ⋗ B)                                  -- L1"]
    for n in range(1, len(uses) + 1):
        lines.append("⊑")
        lines.append("  " + " ∧ ".join(uses[:n]) + f"   -- {lab[n]}")
    ov = r["plans"][0]["overall"]
    lines += ["⊑", f"  {value_form(r['plans'][0]['plan'])}   -- property signature {ov}, as values",
              f"⊑ plan {r['plans'][0]['name']}(A, B)        -- full signature and actions: the traced plan", ""]
    return "\n".join(lines), r


def value_form(plan):
    """The specification line of a traced plan with copy paths erased, as a ZymeSpec outcome."""
    ln = [x.strip() for x in plan.split("\n")]
    first, last = ln[1].strip("{} "), ln[2].strip("{} ")
    def erase(s):
        out = []
        for t in s.split(" , "):
            out.append("+".join(p.split("^")[0] for p in t.split("+")))
        return out
    a, b = erase(first)
    fin = erase(last)
    subs = [x for x in (a + "+" + b).split("+") if "_" in x]
    wh = f" where {', '.join(subs)} ≠ ⊥" if subs else ""
    return f"{a} ⋗ {b} → [{', '.join(fin)}]{wh}"


if __name__ == "__main__":
    lin1, r1 = lineage("replicase-lineage", LV["L6"]["classes"][0]["label"],
                       "The biggest class at every level (48.6% of products): a self-scanning copy-off of B.")
    rel = next(c for c in LV["L6"]["classes"] if c["label"].startswith("release"))
    lin2, r2 = lineage("release-lineage", rel["label"], f"The biggest release class at L6 ({pct(rel['share'])} of products).")
    head = ("-- ZPA Step 15 (exploratory): two lineages of M3 written as ZymeSpec refinement chains, one stage per level.\n"
            "-- Vocabulary: zpa15_vocab.txt; plans: plans.zplan. Checked by zpa15_page.py with zymespec_ide4.\n\n")
    lin = head + lin1 + "\n" + lin2
    open(os.path.join(OUT, "lineage.zspec"), "w", encoding="utf-8").write(lin)
    pl = [dict(name=p["name"], text=p["lowered"] or p["plan"]) for r in (r1, r2) for p in r["plans"]]
    iss, res = ZS.check(lin, [SP.LIB, SP.VOC], pl)
    lin_res = [(c["name"], [s.get("status") for s in c["stages"]], [s.get("refines") for s in c["stages"]],
                [e.text() for e in iss if e.kind != "warning"]) for c in res["chains"]]
    print("lineage check:", lin_res, flush=True)

    # ------------------------------------------------------------------ classes.tsv
    with open(os.path.join(OUT, "classes.tsv"), "w", encoding="utf-8") as f:
        f.write("level\trank\tshare\tjoint_keys\tproperty_sigs\tlabel\tzymespec\tspec_check\tplan\trep_strand1\trep_strand2"
                "\trep_initiations\trep_run\trep_products\trep_property_signature\n")
        for L in D["levels"]:
            for j, c in enumerate(L["classes"]):
                x = SPEC.get((L["level"], c["label"]))
                r = plan_of(c)
                f.write("\t".join(map(str, [L["level"], j + 1, f"{c['share']:.6g}", c["nkeys"], c["nprop"],
                                            c["label"] if L["level"] not in ("P", "F") else overall(c["rep"]),
                                            x["name"] if x else "", ("ok" if spec_ok(x) else "problem") if x else "",
                                            ",".join(p["name"] for p in r["plans"]) if r else "",
                                            r["A"] if r else "", r["B"] if r else "", r["inis"] if r else "",
                                            r["run"] if r else "", r["count"] if r else "",
                                            r["plans"][0]["overall"] if r else ""])) + "\n")
    for fn in ("zpa15_reps.py", "zpa15_classes.py", "zpa15_specs.py", "zpa15_page.py", "zpa15_vocab.txt"):
        shutil.copy(os.path.join(HERE, fn), OUT)

    # ------------------------------------------------------------------ spec check summary per level
    summ = Counter()
    for x in S["index"]:
        summ[(x["level"], spec_ok(x))] += 1
    sharebad = Counter()
    for L in D["levels"]:
        for c in L["classes"]:
            x = SPEC.get((L["level"], c["label"]))
            if x and not spec_ok(x):
                sharebad[L["level"]] += c["share"]
    l2 = D["l2_synth"]
    wsy = Counter()
    for k, r in REPS.items():
        for p in r.get("plans", []):
            wsy[(p["out"], p["synth"])] += KEYS[k]["share"] / len(r["plans"])
    cs = wsy[("copy", True)] / (wsy[("copy", True)] + wsy[("copy", False)])
    rs = wsy[("release", False)] / (wsy[("release", True)] + wsy[("release", False)])

    o = []
    w = o.append
    w("""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>ZPA Step 15: the M3 pooling levels in ZymeSpec and ZymePlan</title>
<link rel="stylesheet" href="../../tango-report/assets/report.css">
<style> section p, section li { max-width: 66rem; } blockquote { white-space: pre-wrap; }
 table.r td, table.r th { border-top: 1px solid #8884; padding: 3px 10px 3px 0; text-align: left; font-size: 0.84rem; vertical-align: top; }
 pre { font-size: 0.8rem; white-space: pre-wrap; } .bad { color: #b04040; } .ok { color: #2f7d4f; }
 details { margin: 0.4rem 0; } summary { cursor: pointer; }
</style></head><body><main>
<p><a href="../">tango-qa</a> · <a href="../2026-12-27-susan-thread-toc/">Susan's analysis thread: contents</a></p>
<h1>Topic 6, Using ZymePlan for analysis, Step ZPA 15: the M3 pooling levels in ZymeSpec and ZymePlan</h1>
<p><b>Asked by</b> Susan Stepney in Susan's analysis thread (Discord), 31 Dec 2026, 20:17 UTC. <b>Status: exploratory.</b>
This is descriptive work on the orig 2222 runs (t2b1). No confirmatory contrast (C1–C4) is involved.</p><h2>Prompt</h2>""")
    w(f"<blockquote>Susan Stepney: {esc(PROMPT)}</blockquote>")
    w("""<h2>Files</h2><ul>
<li><a href="classes.zspec">classes.zspec</a>: a ZymeSpec definition for every class of L1–L6 (512 classes), each linked to its
representative plan. It uses the vocabulary <a href="zpa15_vocab.txt">zpa15_vocab.txt</a>, which has one property per value of each
distinction.</li>
<li><a href="lineage.zspec">lineage.zspec</a>: two lineages written as refinement chains, one stage per level.</li>
<li><a href="plans.zplan">plans.zplan</a>: every representative's traced ZymePlan plan (1,118 plans, in the Book's syntax).</li>
<li><a href="classes.tsv">classes.tsv</a>: every class at every level (L1 to the full signature). It gives the share of products,
the members, the ZymeSpec name and check, the plan, and the representative pair (sequences, run, product count).</li>
<li>Scripts: <a href="zpa15_reps.py">zpa15_reps.py</a> (the representative pairs), <a href="zpa15_classes.py">zpa15_classes.py</a>
(the classes and traced plans), <a href="zpa15_specs.py">zpa15_specs.py</a> (the ZymeSpec definitions and their checks), and
<a href="zpa15_page.py">zpa15_page.py</a>. The M3 levels are <a href="../2026-12-31-zymeplan-analysis-zpa14/zpa14_m3.py">zpa14_m3.py</a>
from <a href="../2026-12-31-zymeplan-analysis-zpa14/">ZPA Step 14</a>. The scripts need <code>data/zpa9_invitro.pkl</code> and
<code>data/zpa5/orig_*.tsv</code> in <code>analyses/</code> of the tango-claude project. Those are not published (715 MB).</li></ul>""")

    w(f"""<section><h2>How this was done</h2><ul>
<li><b>Classes.</b> I used the ZPA 14 product counts of the orig 2222 runs (all 1,170,934 triples with an in vivo product).
Each class at each level gets its share of the products and its members.</li>
<li><b>Representative.</b> A class's representative is its member with the most products, and that member's (strand 1, strand 2)
pair with the most products. The pair is re-run in vitro and traced into a ZymePlan plan (zpa9_plans: specification, design =
full signature, actions, lowered final stage). A joined class (" | ") gets one plan per initiation.
<ul>
<li>Every representative reproduces its class's property signature (1,118 of 1,118 plans).</li>
<li>{D['plan_check'].get('ok', 0)} plans check clean in zymeplan_zp15. In {D['plan_check'].get('issue', 0)}, the lowering left a
magic move, or (2 plans) the copy reads where it writes.</li>
<li>6 pairs were too slow or could not be traced. Each of those classes uses its next pair instead.</li>
</ul></li>
<li><b>ZymeSpec.</b> A class at level n is the conjunction of one vocabulary property per distinction made so far, and a joined
class is a disjunction. Each definition ends in a link to its representative's plan. The checker (zymespec_ide4) checks that the
formula can hold, and that the plan's specification satisfies it.</li>
</ul></section>""")

    w(f"""<section><h2>What ZymeSpec can and cannot say about M3</h2>
<p>ZymeSpec has value semantics. A copy of B is the value B, and a scan (an identity copy) leaves a strand's value unchanged.
Two of M3's distinctions concern where material came from, so they are about the copy paths that ZymePlan has and ZymeSpec does
not:</p><ul>
<li><b>L2, copy or release</b>, also read at L3 as "copy X" or "orig X". The nearest ZymeSpec property is <i>synth</i> (the total
length grows), as in the Step 9 definitions repl2-copy and repl2-release.
 <ul>
 <li>On the representatives, weighted by products, copies are synth {cs * 100:.0f}% of the time. Releases are not synth only {rs * 100:.0f}% of the time:
 most releases also write a copy onto a reactant, so the total grows even though every product is original material. An example is
 A₁+A₂ ⋗ B₁+B₂ → A₁+A₂ , B₁+A₂¹ , B₂.</li>
 <li>Unweighted counts over the representative reactions: {esc(json.dumps(l2))}.</li>
 <li>A copy can also keep the total length when it overwrites. For example, A ⋗ B → ⊥ , B , A¹ copies A over itself and
 releases the copy. And when the plan leaves the subunit lengths open, synth is undetermined.</li>
 <li>So the vocabulary does not use synth. <code>copy-out</code> and <code>release-out</code> are both <code>product(A ⋗ B)</code>,
 and the linked plan carries the difference in its copy paths.</li>
 </ul></li>
<li><b>L4, the scan extent.</b> "A unchanged" and A scanned (all, front, back, middle) are one ZymeSpec property, <code>a-kept</code>
(A′ = A). They are told apart only in the linked plan, by which subunits carry a copy path (A¹, A₁¹+A₂, …).</li>
<li><b>The fates and product kinds</b> are written with strand structure in their commonest shapes. For example, <code>a-grown</code>
is A ⋗ B₁+B₂ → [A+B₁, B′] + L. A class whose representative has another shape fails its link check. Those cases are counted below,
and listed in classes.tsv.</li>
<li>Above L6 (property and full signature) ZymeSpec adds nothing. The value form of a property signature is its first and last
schema with the copy paths erased: A ⋗ B → A¹ , B , B¹ becomes A ⋗ B → [A, B, B]. A full signature's extra schemas are
intermediate states, which ZymeSpec does not have. These two levels are ZymePlan only.</li></ul>
<p><b>Check results</b>, as classes whose ZymeSpec definition and link both check (and the share of products in classes that do not):</p><ul>""")
    for lv in ("L1", "L2", "L3", "L4", "L5", "L6"):
        ok, bad = summ[(lv, True)], summ[(lv, False)]
        w(f"<li>{lv}: {ok} of {ok + bad} check ({pct(sharebad[lv])} of products in classes that do not)</li>")
    w("</ul>")
    w(f"""<p><b>The lineages as refinement chains</b> (<a href="lineage.zspec">lineage.zspec</a>; checked: """
      + "; ".join(f"{n}: stages {', '.join(map(str, st))}" + (f", problems: {esc(str(p))}" if p else "") for n, st, _, p in lin_res)
      + f""").</p><pre>{esc(lin)}</pre></section>""")

    shown = set()
    for L in D["levels"]:
        lv = L["level"]
        cls = L["classes"]
        w(f"<section><h2>{lv}: {esc(L['name'])} ({len(cls)} class{'es' if len(cls) != 1 else ''})</h2>")
        w(f"<p><b>Adds:</b> {esc(NEW[lv])}.</p>")
        # 1. ZymeSpec
        w("<h3>1. ZymeSpec</h3>")
        if lv in ("P", "F"):
            vf = Counter(value_form(plan_of(c)["plans"][0]["plan"]) for c in cls if plan_of(c))
            w("<p>No new ZymeSpec: see above. Each class's value form is its specification line with copy paths erased. "
              f"The {len(cls)} classes have {len(vf)} distinct value forms, so ZymeSpec merges classes that differ "
              f"only in copy paths. For example, the two biggest both read A ⋗ B → [A, B, B].</p>")
        w(f"<table class='r'><tr><th>share</th><th>class</th><th>ZymeSpec</th><th>check</th></tr>")
        for c in cls[:TOPN[lv]]:
            x = SPEC.get((lv, c["label"]))
            lab = c["label"] if lv not in ("P", "F") else overall(c["rep"]) if lv == "P" else \
                " | ".join(" ; ".join(rr) for rr in sig_rows(c["rep"]))
            if lv in ("P", "F"):
                r = plan_of(c)
                fm, ck = (value_form(r["plans"][0]["plan"]) if r else ""), ""
            else:
                fm = f"{x['name']}(A ⋗ B) ≜ {SP.formula(c['label'])}"
                ck = "<span class='ok'>ok</span>" if spec_ok(x) else "<span class='bad'>link fails</span>"
            w(f"<tr><td>{pct(c['share'])}</td><td>{esc(lab)}</td><td><code>{esc(fm)}</code></td><td>{ck}</td></tr>")
        w(f"</table><p>{max(0, len(cls) - TOPN[lv])} more classes in <a href='classes.tsv'>classes.tsv</a>"
          + (" and <a href='classes.zspec'>classes.zspec</a>" if lv not in ("P", "F") else "") + ".</p>")
        # 2. ZymePlans
        w("<h3>2. ZymePlans</h3><p>Representatives of the biggest classes whose plan is not shown earlier on this page. "
          "Every class's plan is in <a href='plans.zplan'>plans.zplan</a> (the plan name is in classes.tsv).</p>")
        k = 0
        for c in cls:
            if k >= NPLAN[lv]:
                break
            r = plan_of(c)
            if not r or r["key"] in shown:
                continue
            shown.add(r["key"])
            k += 1
            lab = c["label"] if lv not in ("P", "F") else overall(c["rep"])
            for p in r["plans"]:
                st = "checks clean" if p["ok"] else "check: " + "; ".join(p["lowered_issues"] or p["issues"])[:300]
                w(f"<details{' open' if k == 1 else ''}><summary><b>{esc(p['name'])}</b> for {esc(lab)} ({pct(c['share'])}): "
                  f"{esc(p['overall'])}, initiated by {p['ini']}; {esc(st)}</summary>"
                  f"<p>Strand 1 <code>{esc(r['A'])}</code>, strand 2 <code>{esc(r['B'])}</code> (run {esc(r['run'])}, "
                  f"{r['count']:,} products)</p><pre>{esc(p['lowered'] or p['plan'])}</pre></details>")
        # 3. examples
        w("<h3>3. Examples</h3>")
        ex = examples(lv, cls)
        w("<ul>")
        for lab, kk in ex:
            rows = sig_rows(kk)
            ov = overall(kk)
            full = " | ".join(" ; ".join(rr) for rr in rows)
            if len(ov) > 300:
                ov = ov[:300] + " … (in classes.tsv)"
            if len(full) > 400:
                full = f"{sum(len(rr) for rr in rows)} schemas (in plans.zplan, plan {plan_name(kk)})"
            w(f"<li>{esc(lab)}<br><code>{esc(ov)}</code><br><small>full: {esc(full)}</small></li>")
        w("</ul></section>")
    w("""<section><h2>Previous steps</h2><p><a href="../2026-12-31-zymeplan-analysis-zpa14/">ZPA Step 14</a> (the M3 levels and
their separation of survived from extinct runs).</p></section></main></body></html>""")
    open(os.path.join(OUT, "index.html"), "w", encoding="utf-8").write("\n".join(o))
    print("done")
