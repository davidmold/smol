#!/usr/bin/env python3
"""ZP Step 26: from data/zp26/results.json, write data/zp26/decompiled_plans.txt (every decompiled orig 2222
plan, named by example and pair, checked by the ZP15 interpreter) and data/zp26/table.md (one row per pair)."""
import json, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zymeplan_zp15 as Z  # noqa: E402

d = json.load(open(os.path.join(HERE, "data", "zp26", "results.json")))
plans, rows = [], []
for r in d["orig2222"]:
    nm = f"{r['example'].replace('_', '-')}-{r['x'][0].lower()}{r['y'][0].lower()}"
    pair = f"{r['example']}: {r['x'].split()[0]} with {r['y'].split()[0]}"
    if not r.get("decompiled"):
        rows.append(f"| {pair} | `{r['xs']}` / `{r['ys']}` | no: {r['why'].split(':')[0]} ({r.get('smol_end')} in smol-react too) | | | |")
        continue
    plans.append(re.sub(r"\bdecomp\b", nm, r["plan"]))
    c = r["compiled"]["final"]
    ident = any("onto itself" in n for n in r["notes"])
    how = ("copy onto itself, lowered" if ident else "optimised" if r["optimised"] else "as traced")
    t2 = r["test2"]["fixed_at"]
    rows.append(f"| {pair} | `{r['xs']}` / `{r['ys']}` | {nm}: {how}"
                + ("; partner executes" if not r["x_executes"] else "") + f" | `{c['molecules']['A']}` / `{c['molecules']['B']}`"
                + f" | {'yes' if c['smol_ok'] else 'NO'} | {t2} |")
txt = "-- ZP Step 26 (Susan Stepney, 28 Dec 2026; exploratory): plans decompiled by zymedecode_zp26.py from orig 2222\n" \
      "-- strands (data/orig2222_examples.json). One definition per ordered pair (x initiates with y).\n\n" + "\n".join(plans)
open(os.path.join(HERE, "data", "zp26", "decompiled_plans.txt"), "w").write(txt)
iss, _ = Z.check(txt)
print(f"{len(plans)} plans; ZP15 check: {Z.summary(iss) or 'no problems'}")
head = ("| pair (x initiates with y) | original strands | plan | compiled strands (A / B) | compiled runs as planned in smol-react | rounds to a fixed point |\n"
        "|---|---|---|---|---|---|\n")
open(os.path.join(HERE, "data", "zp26", "table.md"), "w").write(head + "\n".join(rows) + "\n")
print("done")
