#!/usr/bin/env python3
"""ZPA Step 8, item 7 (Susan Stepney, 31 Dec 2026; exploratory design work, not a result about the runs).

Hickinbotham, Stepney & Hogeweg 2021 (rsos.210441), figure 4, "reactions at t3": the replicator R self-scans, then
moves execution (I) to its partner. A partner with R's toggle code sends I back, and R then copies it
(R + R -> R + R + R). A parasite P without the toggle keeps I and runs its own code, so it is not copied
(R + P -> R + P).

This script writes the ZymePlan plan for t3 (checked with zymeplan_zp15) and builds two hand-written implementations,
both derived from the founder ORIG (ide3_build.py):
  RT  toggles I to the partner and back, as in the figure (the gate is the partner's own code: ^A);
  RI  keeps I on strand 1 and tests the partner's letters at R with a ? template (the gate is a key);
and, for comparison, R0 (undefended: self-scan then copy) and the parasite P (R's binding region with one key letter
changed, a self-scan and an end, no toggle, so it copies nothing). Every ordered pair is run in zymecode_zp21's Python
port (exact chances of the stochastic tests) and in the real smol-react (--exact-p1 --final, then NSEEDS seeds
without --exact-p1 as on the grid). Writes data/zpa8_defence.json.  Usage: zpa8_defence.py [NSEEDS]  (ends "done")
"""
import json, os, re, subprocess, sys, tempfile
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zymecode_zp21 as C  # noqa: E402
import zymeplan_zp15 as Z  # noqa: E402

REACT = "/home/davidmold/projects/smol/target/release/smol-react"
NSEEDS = int(sys.argv[1]) if len(sys.argv) > 1 else 1000

ORIG = "WWGEWLHHHRLUEUWJJJRJXUUUDYGRHJLRWWRE$BLUBO^B>C$=?>$$BLUBO%}OYHOB"
L, TAG = ORIG[:36], "OYHOB"              # ORIG's binding region (it binds a copy of itself) and its end tag
SCAN = "$=?>$"                            # self-scan: R and W both start at the alignment start on strand 1
COPY = "$BLUBO^B>C$=?>$$BLUBO%}"          # ORIG's copy-off: W to own end, R to the partner, copy loop, cleave
KEY = "JJTRJY"                            # complement of WWGEWL, the partner's first six letters (where R starts)
MOLS = dict(
    R0=L + SCAN + COPY + TAG,
    RT=L + SCAN + "^A$" + COPY + TAG,     # ^A: I to the partner; it comes back at the partner's ^A. $ puts F home.
    RI=L + SCAN + "^B?" + KEY + "}" + "$BLUBO>C$=?>$$BLUBO%}" + TAG,   # ^B: R to the partner; ?KEY skips the }
    P="WWKEWM" + L[6:] + SCAN + "}" + TAG,  # G->K, L->M at mismatched places: binding unchanged, key broken
)

PLAN = """\
%-- ZPA Step 8: Hickinbotham, Stepney & Hogeweg 2021, figure 4, reactions at t3.
%-- The executing strand binds part-way along (X_2), so its self-scan is an in-place identity copy of X_2.
scan(X ⋗ Y) ≜
  { X_1+X_2 , Y }
  { X_1+X_2^1 , Y }
⊑ { req: X.bind = X_2.start }
  { X_1+X_2 , Y }
  { sem: R @ X.bind } ; { sem: W @ X.bind }
  copy to X_2.end
  { X_1+X_2^1 , Y }

scancopy(X ⋗ Y) ≜
  { X_1+X_2 , Y }
  { X_1+X_2^1 , Y , Y^1 }
⊑ { X_1+X_2 , Y }
  { X_1+X_2^1 , Y }
  { X_1+X_2^1+Y^1 , Y }
  { X_1+X_2^1 , Y , Y^1 }
⊑ { req: X.bind = X_2.start } ; { req: Y.bind = Y.start }
  { X_1+X_2 , Y }
  { sem: R @ X.bind } ; { sem: W @ X.bind }
  copy to X_2.end
  { X_1+X_2^1 , Y }
  F -> X_2^1.end ; W -> F ; toggle R
  { sem: R @ Y.bind }
  copy to Y.end
  { X_1+X_2^1+Y^1 , Y }
  F -> Y^1.start ; cleave
  { X_1+X_2^1 , Y , Y^1 }

table t3
  REP ⋗ REP ≜ scancopy(REP, REP)
  REP ⋗ PAR ≜ scan(REP, PAR)
  PAR ⋗ REP ≜ scan(PAR, REP)
  PAR ⋗ PAR ≜ scan(PAR, PAR)
end
"""


def inplace_patch():
    """Proposed amendment (not adopted; for Susan to rule on): a copy with W exactly at R, on R's strand, is an
    in-place identity copy. It writes each subunit over itself, so its result is determinate (S -> S^1) and
    symbolic execution can follow it. ZP15 rejects every copy whose W lies inside the part being copied."""
    import inspect
    orig_start, orig_opts = Z.copy_start, Z.copy_options
    src = inspect.getsource(orig_start)
    old = "    if ws == rs and r <= w < b:"
    assert old in src
    src = src.replace(old, "    inplace = ws == rs and w == r\n    if ws == rs and r <= w < b and not inplace:")
    src = src.replace("line=s[\"line\"])", "line=s[\"line\"], inplace=inplace)")
    ns = dict(vars(Z))
    exec(src, ns)
    copy_start = ns["copy_start"]

    def copy_options(st, c):
        opts = orig_opts(st, c)
        return [o for o in opts if o[0] == len(c["C"])] if c.get("inplace") else opts
    Z.copy_start, Z.copy_options = copy_start, copy_options
    return lambda: (setattr(Z, "copy_start", orig_start), setattr(Z, "copy_options", orig_opts))


def port(x, y):
    r = C.Run(x, y)
    act, pas = r.final()
    d = dict(bind=r.bind, active="x" if r.x_active else "y", steps=r.steps, end=r.end, products=r.products,
             final=[act, pas], tests=[round(p, 4) for p, _ in r.taken])
    if r.taken:                                  # the exact chance of the outcome the likelier branches give
        good, lost, runs = C.exact_prob(x, y, C.outcome(r))
        d["exact"] = good
    return d


def react(extra=()):
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write(C.smol_pairs(MOLS))
    out = subprocess.run([REACT, f.name, "20000", "--final", *extra], capture_output=True, text=True,
                         timeout=120).stdout
    os.unlink(f.name)
    res, cur = {}, None
    for ln in out.split("\n"):
        m = re.match(r"(\S+)\s+initiates with (\S+)\s+P\(bind\)=(\S+)\s+copier=(\S+)\s+copied=(\S+)\s+steps=(\d+)\s+(.*)",
                     ln)
        if m:
            cur = dict(bind=float(m[3]), copier=m[4], steps=int(m[6]), end=m[7].strip(), products=[])
            res[f"{m[1]} ⋗ {m[2]}"] = cur
            continue
        m = re.match(r"\s+-> product (\S+)\s+(\S+)", ln)
        if m and cur is not None:
            cur["products"].append(m[2])
        m = re.match(r"\s+final act=(\S*) pas=(\S*)", ln)
        if m and cur is not None:
            cur["act"], cur["pas"] = m[1], m[2]
    return res


def name(s):
    return next((k for k, v in MOLS.items() if v == s), s)


if __name__ == "__main__":
    iss, _ = Z.check(PLAN)
    plan = dict(frozen=[f"{e.kind}: {e.msg}" for e in iss])
    print("plan check (ZP15 as frozen):", Z.summary(iss) or "no issues", flush=True)
    undo = inplace_patch()
    iss2, res2 = Z.check(PLAN)
    undo()
    plan["inplace_amendment"] = [f"{e.kind}: {e.msg}" for e in iss2]
    print("plan check (with the proposed in-place copy rule):", Z.summary(iss2) or "no issues", flush=True)
    out = dict(mols=MOLS, plan=PLAN, plan_check=plan, port={}, smol={}, seeds={})
    for x in MOLS:
        for y in MOLS:
            out["port"][f"{x} ⋗ {y}"] = port(MOLS[x], MOLS[y])
    out["smol"] = react(["--exact-p1"])
    tally = {}
    for s in range(1, NSEEDS + 1):
        for k, r in react(["--seed", str(s)]).items():
            tally.setdefault(k, Counter())[" + ".join(name(p) for p in r["products"]) or "none"] += 1
        if s % 100 == 0:
            print(f"  seed {s}/{NSEEDS}", flush=True)
    out["seeds"] = {k: dict(v) for k, v in tally.items()}
    json.dump(out, open(os.path.join(HERE, "data", "zpa8_defence.json"), "w"), indent=1, default=str)
    for k, p in out["port"].items():
        s = out["smol"].get(k, {})
        print(f"{k:8s} P(bind)={p['bind']:.3f} executes {k.split(' ⋗ ')[0 if p['active'] == 'x' else 1]:3s} "
              f"port: {p['steps']:5d} steps, products {[name(q) for q in p['products']]}"
              f"{' (exact chance %.4f)' % p['exact'] if 'exact' in p else ''} {p['end']}; "
              f"smol: copier {s.get('copier')} {s.get('steps')} steps {[name(q) for q in s.get('products', [])]}; "
              f"seeds {out['seeds'].get(k)}", flush=True)
    print("done")
