#!/usr/bin/env python3
"""ZPA Step 12 (Susan Stepney, 31 Dec 2026; exploratory design work): t3 strands without the self-scan, where the
parasite has the SAME binding site as the replicators (it is a replicator with its copy code dropped: P = L } tag).
ZPA Step 11's RI tested the partner's first six letters, which lie in the binding site, so it cannot tell this P from
a replicator. The new RI tests for the partner's copy code instead (every pointer stays on strand 1 except R and W):
  ^B^C          R and W to the partner, both at its start (B.bind = B.start)
  FIM Q         marker M1 (letters F I M, used nowhere else) and a filler the jump steps over
  LOOP: =       in-place copy of one subunit symbol (W at R, so the partner is rewritten with itself)
        $ZVS    F to the end of marker M2 (goto target Y)
        ?SVZ >A  if R does not see M1 (= comp SVZ) go to Y; if it does, fall through
  ^D>B^D        R back to the partner start: F's remembered position on the partner is still B.bind
  $BLUBO>C$=?>$$BLUBO%}   ORIG's copy-off without its ^B (R is already on the partner)
  MIF Q  Y: $SVZ ?>A }    marker M2; F to M1's end; if R is not at the end go to LOOP, else end
So RI scans a partner in place until it finds the marker (a replicator) or the end (anything else).
Formerly (ZPA Step 11): the t3 strands of ZPA Step 8 WITHOUT the self-scan.
  R0  undefended: the founder ORIG itself (binding region L, ORIG's copy-off code, tag OYHOB);
  RT  toggles Î: L + ^A + copy-off + tag. Î goes to the partner, runs its letters to the partner's own ^A, and comes
      back; a partner without ^A keeps Î and runs its own code instead;
  RI  keeps Î on strand 1: L + ^B ?JJTRJY } + copy-off (R̂ already on the partner) + tag. R̂ moves to the partner and
      the template test checks the partner's first six letters (WWGEWL); a match skips the };
  P   parasite: L with two letters changed at already-mismatched places (G->K at 2, L->M at 5: binding unchanged,
      key broken) + } + tag. No toggle, no code: it copies nothing.
Every ordered pair is run in zymecode_zp21's port and in the real smol-react (--exact-p1, then NSEEDS seeds). For the
9 reactions X ⋗ X, X ⋗ P and P ⋗ X (X = R0, RT, RI; X ⋗ Y: X executes) it writes the traced ZymePlan plan
(zpa9_plans.reaction: specification ⊑ full signature ⊑ action stage ⊑ the checker's lowered final stage), the full
signature with Î markers (zpa9_text.with_i) and a ZymeTrack diagram (zpa12/zt_X_Y.png).
Writes data/zpa12_t3.json.  Usage: zpa12_t3.py [NSEEDS]   (ends with "done")"""
import json, os, sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zpa8_defence as D  # noqa: E402
import zpa9_signatures as S9  # noqa: E402
import zpa9_text as TX  # noqa: E402
import zpa9_plans as PL  # noqa: E402
import zpa1_explore as E  # noqa: E402

NSEEDS = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
L, TAG = D.L, D.TAG
MOLS = dict(
    R0=D.ORIG,
    RT=L + "^A" + D.COPY + TAG,
    RI=L + "^B^C" + "FIM" + "Q" + "=" + "$ZVS" + "?SVZ>A" + "^D>B^D" + "$BLUBO>C$=?>$$BLUBO%}" + "MIF" + "Q"
       + "$SVZ?>A}" + TAG,
    P=L + "}" + TAG,
)
OUT = os.path.join(HERE, "zpa12")


def name(s):
    return next((k for k, v in MOLS.items() if v == s), f"({len(s)} symbols)" if s else "⊥")


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    D.MOLS = MOLS                                    # zpa8_defence.react and port use this table
    res = dict(mols={k: dict(seq=v, length=len(v)) for k, v in MOLS.items()}, port={}, smol={}, seeds={}, reactions=[])
    for x in MOLS:
        for y in MOLS:
            res["port"][f"{x} ⋗ {y}"] = D.port(MOLS[x], MOLS[y])
    res["smol"] = D.react(["--exact-p1"])
    tally = {}
    for s in range(1, NSEEDS + 1):
        for k, r in D.react(["--seed", str(s)]).items():
            tally.setdefault(k, Counter())[" + ".join(name(p) for p in r["products"]) or "none"] += 1
        if s % 100 == 0:
            print(f"  seed {s}/{NSEEDS}", flush=True)
    res["seeds"] = {k: dict(v) for k, v in tally.items()}
    agree = [k for k in res["port"] if res["port"][k]["final"] == [res["smol"][k]["act"], res["smol"][k]["pas"]]
             and res["port"][k]["products"] == res["smol"][k]["products"] and res["port"][k]["steps"] == res["smol"][k]["steps"]]
    res["agree"] = len(agree)
    print(f"port and smol-react agree on {len(agree)}/{len(res['port'])} ordered pairs", flush=True)
    for x, y in [(a, b) for a in ("R0", "RT", "RI") for b in (a, "P")] + [("P", a) for a in ("R0", "RT", "RI")]:
        A, B = MOLS[x], MOLS[y]
        ini = sorted(E.run(A, B, 1))[0]               # an initiation in which x executes on y
        smol_ini = {"A": x, "B": y}[ini]
        _, o = S9.job((A, B))
        v = o[ini]
        path = json.loads(v["full"])
        it = json.loads(v["itrail"]) if v["itrail"] not in ("", "?") else []
        r = PL.reaction(A, B, ini, f"{x.lower()}-{y.lower()}")
        z = PL.zymetrack(A, B, ini, f"{x}_{y}", OUT)
        k = f"{smol_ini} ⋗ {y if smol_ini == x else x}"   # smol-react's "initiator initiates with partner"
        rec = dict(x=x, y=y, smol=f"{smol_ini} initiates with {y if smol_ini == x else x}",
                   full=TX.render(path, "uni")[0], with_i=TX.with_i(TX.render(path, "uni")[0], it, "uni"),
                   with_i_html=TX.with_i(TX.render(path, "html")[0], it, "html"), itrail=it,
                   plan=r["plan"], lowered=r["lowered"], issues=r["issues"], lowered_issues=r["lowered_issues"],
                   steps=z["steps"], products=[name(p) for p in z["products"]], final=[name(f) for f in z["final"]],
                   seeds=res["seeds"].get(k), zt=f"zt_{x}_{y}.png")
        res["reactions"].append(rec)
        print(f"{x} ⋗ {y} [{rec['smol']}]: {' ; '.join(rec['with_i'])}  | products {rec['products']} final "
              f"{rec['final']} | seeds {rec['seeds']} | plan issues {rec['lowered_issues'] if rec['lowered'] else rec['issues']}",
              flush=True)
    json.dump(res, open(os.path.join(HERE, "data", "zpa12_t3.json"), "w"), ensure_ascii=False, indent=1)
    for k, v in MOLS.items():
        print(f"{k} ({len(v)}): {v}")
    print("done")
