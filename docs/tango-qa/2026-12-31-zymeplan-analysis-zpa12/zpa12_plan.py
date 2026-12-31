#!/usr/bin/env python3
"""ZPA Step 12 (Susan Stepney, 31 Dec 2026; exploratory design work): hand-written ZymePlan plans that follow the new
RI's code (zpa12_t3.py) step by step, checked with zymeplan_zp15 as frozen and with a proposed amendment.

The code moves R and W to the partner by toggles, scans the partner's binding site in place, and then puts R back
at the partner's start with `toggle F ; R -> F`: F has only ever been on strand A since binding, so its remembered
position on B is still B.bind. ZP15 says F's position is unknown on BOTH strands after a copy, so it rejects the
reset. Proposed amendment (not adopted; for Susan to rule on): after a copy, F is on A (the copy loop's `$` puts it
at I) at an unknown place, and its remembered position on B is kept (remapped if the copy wrote on B). smol's loop
`$=?>` only uses F on I's strand, so this matches the simulator.
Writes data/zpa12_plan.json.  Usage: zpa12_plan.py   (ends with "done")"""
import inspect, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zymeplan_zp15 as Z  # noqa: E402

PLAN = """\
%-- ZPA Step 12: t3 with a parasite that has the replicators' binding site (Y_1 in both).
%-- RI scans the partner's binding site in place, then copies the partner only if its code (Y_2) starts with RI's marker.
scan-copy(X ⋗ Y) ≜
  { X , Y_1+Y_2 }
  { X , Y_1^1+Y_2 , Y_1^{1,1}+Y_2^1 }
⊑ { req: Y.bind = Y_1.start }
  { X , Y_1+Y_2 }
  toggle R ; toggle W
  copy to Y_1.end
  { X , Y_1^1+Y_2 }
  toggle F ; R -> F ; toggle F
  F -> X.end ; W -> F
  copy
  { X+Y_1^{1,1}+Y_2^1 , Y_1^1+Y_2 }
  F -> Y_1^{1,1}.start ; cleave
  { X , Y_1^1+Y_2 , Y_1^{1,1}+Y_2^1 }

scan(X ⋗ Y) ≜
  { X , Y }
  { X , Y^1 }
⊑ { req: Y.bind = Y.start }
  { X , Y }
  toggle R ; toggle W
  copy
  { X , Y^1 }

nothing(X ⋗ Y) ≜
  { X , Y }
  { X , Y }
⊑ { X , Y }
  skip
  { X , Y }

table t3
  REP ⋗ REP ≜ scan-copy(REP, REP)
  REP ⋗ PAR ≜ scan(REP, PAR)
  PAR ⋗ REP ≜ nothing(PAR, REP)
end
"""


def amend():
    """The proposed rule: after a copy F is on strand A (slot 0) at an unknown place; its slot-1 position is kept."""
    fn = "copy_finish"
    src = inspect.getsource(getattr(Z, fn))
    old = '    st.pos["F"] = {0: None, 1: None}'
    assert old in src
    src = src.replace(old, '    keep = st.pos["F"][1]\n'
                           '    st.pos["F"] = {0: None, 1: (f(keep) if ws == 1 and isinstance(keep, int) else keep)}\n'
                           '    st.side["F"] = 0')
    ns = dict(vars(Z))
    exec(src, ns)
    orig = getattr(Z, fn)
    setattr(Z, fn, ns[fn])
    return lambda: setattr(Z, fn, orig)


if __name__ == "__main__":
    iss, _ = Z.check(PLAN)
    frozen = [f"{e.kind}: {e.msg}" for e in iss]
    print("ZP15 as frozen:", frozen or "no issues", flush=True)
    undo = amend()
    iss2, _ = Z.check(PLAN)
    undo()
    amended = [f"{e.kind}: {e.msg}" for e in iss2]
    print("with the proposed F rule:", amended or "no issues", flush=True)
    json.dump(dict(plan=PLAN, frozen=frozen, amended=amended), open(os.path.join(HERE, "data", "zpa12_plan.json"), "w"),
              ensure_ascii=False, indent=1)
    print("done")
