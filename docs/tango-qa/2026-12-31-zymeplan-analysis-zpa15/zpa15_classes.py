#!/usr/bin/env python3
"""ZPA Step 15 (Susan Stepney, 31 Dec 2026; exploratory): the classes of every level of ZPA 14's M3 pooling ("copy
and scan": binds > copy or release > + what is copied > + how A is changed > + fate of B > + number of products >
property signature > full signature), each with its share of the orig 2222 in vivo products, its members, and a
representative reaction: the member (joint key) with the most products, and that key's pair with the most products
(data/zpa15_reps.pkl). Every representative is traced in vitro (zpa9_plans.reaction, both initiations for a joined
class) into a ZymePlan plan (specification, design = full signature, actions, lowered final stage), checked with
zymeplan_zp15.

Also tests the ZymeSpec reading of level 2 (zpa15_specs.txt): "copy" = synth (the total length grows), "release" =
not synth, on every representative reaction, with the real strand lengths.

Writes data/zpa15_classes.json and zpa15/plans.zplan (every representative plan, final stages lowered).
Usage: zpa15_classes.py  (ends with "done")"""
import json, os, pickle, signal, sys
from collections import Counter, defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zpa14_m3 as M  # noqa: E402
import zpa14_pool as ZP  # noqa: E402
import zpa9_plans as P  # noqa: E402
import zpa9_text as TX  # noqa: E402

LEVELS = [("L1", "binds"), ("L2", "copy or release"), ("L3", "+ what is copied or released"),
          ("L4", "+ how A is changed (scan extent)"), ("L5", "+ fate of B"), ("L6", "+ number of products"),
          ("P", "property signature"), ("F", "full signature")]


def label(lv, k):
    if lv == "L1":
        return "binds"
    if lv == "P":
        return k[0]
    if lv == "F":
        return k[1]
    return M.joined(k[0], int(lv[1]))


def synth(tr, A, B):
    """Does the total length grow? Real lengths, replaying the trace's writes (a write past a strand's end
    extends it; a cleave keeps the total)."""
    n = {1: len(A), 0: len(B)}
    extra = 0
    for a in tr["acts"]:
        if a["kind"] == "wr":
            end = a["wp"] + len(a["w"])
            if end > n[a["ws"]]:
                extra += end - n[a["ws"]]
                n[a["ws"]] = end
        elif a["kind"] == "cut":
            n[a["fs"]] = a["fp"]
    return extra > 0


if __name__ == "__main__":
    C = pickle.load(open(os.path.join(HERE, "data", "zpa14_joint.pkl"), "rb"))
    keys = C["keys"]
    share = C["M"].sum(axis=(0, 1))
    share = share / share.sum()
    del C
    R = pickle.load(open(os.path.join(HERE, "data", "zpa15_reps.pkl"), "rb"))
    # one plan per (key, initiation) actually used
    plans, plan_of, chk = [], {}, Counter()
    l2check = Counter()

    class Slow(Exception):
        pass

    def alarm(*a):
        raise Slow()

    signal.signal(signal.SIGALRM, alarm)
    fails = []

    def trace_one(A, B, ini, nm):
        signal.alarm(20)
        try:
            r = P.reaction(A, B, ini, nm)
            tr = P.trace(A, B, ini)
            signal.alarm(0)
            return r, tr
        except Exception as e:   # noqa: BLE001  (a slow or untraceable reaction: try the key's next pair)
            signal.alarm(0)
            fails.append((nm, A, B, ini, type(e).__name__))
            return None

    def plan_for(i):
        if i in plan_of:
            return plan_of[i]
        for c, A, B, inis, run in R[i]:
            out = []
            for ini in inis:
                nm = f"rep-{i}" + (f"-{ini.lower()}" if len(inis) > 1 else "")
                got = trace_one(A, B, ini, nm)
                if got is None:
                    break
                r, tr = got
                sy = synth(tr, A, B)
                out_lbl = ZP.struct(json.dumps(tr["path"]))["out"]
                ok = not r["lowered_issues"] if r["lowered"] else not r["issues"]
                rows, overall = TX.render(tr["path"], "uni")
                out.append(dict(name=nm, ini=ini, plan=r["plan"], lowered=r["lowered"], issues=r["issues"],
                                lowered_issues=r["lowered_issues"], rows=rows, overall=overall,
                                html=r["html"], synth=sy, out=out_lbl, ok=ok,
                                prop_match=json.loads(json.dumps([tr["path"][0], tr["path"][-1]])) in [json.loads(x) for x in keys[i][0].split(" | ")]))
            else:
                for o in out:
                    l2check[(o["out"], o["synth"])] += 1
                    chk["ok" if o["ok"] else "issue"] += 1
                    plans.append((o["name"], o["lowered"] or o["plan"]))
                plan_of[i] = dict(key=i, count=int(c), A=A, B=B, inis=inis, run=run, plans=out)
                return plan_of[i]
        plan_of[i] = dict(key=i, plans=[], note="every pair too slow or untraceable")
        return plan_of[i]

    levels = []
    for lv, nm in LEVELS:
        groups = defaultdict(list)
        for i, k in enumerate(keys):
            groups[label(lv, k)].append(i)
        cls = []
        for lab, mem in groups.items():
            mem.sort(key=lambda i: -share[i])
            # members as property signatures (distinct), with their shares
            psh = Counter()
            for i in mem:
                psh[keys[i][0]] += share[i]
            cls.append(dict(label=lab, share=float(sum(share[i] for i in mem)), nkeys=len(mem),
                            nprop=len(psh), rep=mem[0],
                            members=[i for i in mem[:8]],
                            parent=None))
        cls.sort(key=lambda c: -c["share"])
        levels.append(dict(level=lv, name=nm, classes=cls))
        print(f"{lv} {nm}: {len(cls)} classes", flush=True)
    # parents: the class at the level above that holds the representative
    for a, b in zip(levels, levels[1:]):
        ix = {}
        for j, c in enumerate(a["classes"]):
            ix[c["label"]] = j
        for c in b["classes"]:
            c["parent"] = label(a["level"], keys[c["rep"]])
    used = set()
    for L in levels:
        for c in L["classes"]:
            used.add(c["rep"])
            used.update(c["members"][:4])
    for n, i in enumerate(sorted(used)):
        plan_for(i)
        if n % 100 == 0:
            print(f"  traced {n}/{len(used)}", flush=True)
    print(f"trace failures: {len(fails)}", fails[:10], flush=True)
    print(f"{len(plan_of)} keys traced, {sum(chk.values())} plans: {dict(chk)}", flush=True)
    print("level 2 against synth:", {f"{o} synth={s}": v for (o, s), v in sorted(l2check.items())}, flush=True)
    meta = {str(i): dict(prop=keys[i][0], full=keys[i][1], imark=keys[i][2], share=float(share[i]))
            for i in sorted(used)}
    json.dump(dict(levels=levels, reps={str(k): v for k, v in plan_of.items()}, keys=meta,
                   plan_check=dict(chk), trace_failures=fails, l2_synth={f"{o} synth={s}": v for (o, s), v in sorted(l2check.items())}),
              open(os.path.join(HERE, "data", "zpa15_classes.json"), "w"), ensure_ascii=False)
    os.makedirs(os.path.join(HERE, "zpa15"), exist_ok=True)
    with open(os.path.join(HERE, "zpa15", "plans.zplan"), "w") as f:
        f.write("%-- ZPA Step 15: representative ZymePlan plans of the M3 classes (zpa15_classes.py; exploratory).\n"
                "%-- rep-<key>[-a|-b]: the traced reaction of the representative pair of joint key <key>\n"
                "%-- (-a / -b: initiated by strand A / B, for a class whose two initiations differ).\n\n")
        for nm, t in plans:
            f.write(t + "\n")
    print("done")
