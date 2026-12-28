#!/usr/bin/env python3
"""ZPA Step 5 (Susan Stepney, 27 Dec 2026; exploratory). An automatic design classifier: the *action signature* of a
reaction, read off its in vitro trace (srl.trace_actions: maximal copy runs and effective cuts).

A is the executing molecule's strand (side 1 of the reaction as smol-react reports it), B its partner's. Each action
becomes a token, with places named by what they are, not by number:
  wr   SRC[FROM..TO] -> DST.PLACE        SRC, DST in {A, B}; FROM in {start, bind, mid}; TO in {end, mid, end+ (a copy
                                          onto its own strand that runs on into what it has written)}, and "1"
                                          when one symbol is copied; PLACE in {end (append), last (over the last
                                          symbol, then on), start, mid}
       a copy that writes a strand's own symbols back where they are (in-place identity copy) is left out, as the
       designs leave it out
  cut  STRAND@AT                          AT in {start, oldend (the strand's length before the reaction), bind,
                                          incopy (inside symbols written in this reaction), mid}
The signature is the tokens joined by " ; " ("inert" if none, "maxlen" if a copy reaches MAXLEN). Two reactions of the
same design with different parts can differ only where a part boundary falls (bind against mid), so a design maps to
a few signatures. calibrate() reads the 56 reactions given designs in ZPA Steps 1 and 2.
"""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
N = {1: "A", 0: "B"}


def signature(A, B, acts, bind):
    """acts: srl.trace_actions output, or the stored form (kind, rs, rp, ws, wp, n | fs, fp). bind: {1: a, 0: b}."""
    S = {1: A, 0: B}
    L0 = {1: len(A), 0: len(B)}
    written = {1: set(), 0: set()}
    out = []
    for a in acts:
        k = a["kind"]
        if k == "maxlen":
            out.append("maxlen")
            break
        if k == "wr":
            rs, rp, ws, wp = a["rs"], a["rp"], a["ws"], a["wp"]
            n = a["n"] if "n" in a else len(a["w"])
            w = S[rs][rp:rp + n]
            if rs == ws and rp == wp:
                continue                           # in-place identity copy
            frm = "start" if rp == 0 else "bind" if rp == bind[rs] else "mid"
            to = ("end" if rp + n == len(S[rs]) else "mid" if rp + n < len(S[rs])
                  else "end+")                     # end+: a copy onto its own strand runs on into what it wrote
            ln = len(S[ws])
            place = "end" if wp == ln else "last" if wp == ln - 1 else "start" if wp == 0 else "mid"
            out.append(f"wr {N[rs]}[{frm}..{to}{' 1' if n == 1 else ''}]->{N[ws]}.{place}")
            s = S[ws]
            S[ws] = s[:wp] + w + s[wp + n:]
            written[ws].update(range(wp, wp + n))
        elif k == "cut":
            fs, fp = a["fs"], a["fp"]
            at = ("start" if fp == 0 else "oldend" if fp == L0[fs] else "bind" if fp == bind[fs]
                  else "incopy" if fp in written[fs] else "mid")
            out.append(f"cut {N[fs]}@{at}")
            S[fs] = S[fs][:fp]
            written[fs] = {x for x in written[fs] if x < fp}
    return " ; ".join(out) if out else "inert"


def calibrate():
    """signature -> sorted design names, from the ZPA1 and ZPA2 design cases (modal or listed outcomes)."""
    import zpa1_designs as D1
    import zpa2_designs as D2
    table = {}
    for fn, cases in (("zpa1_explore.json", [(k, ini, 0, use) for k, ini, use, _ in D1.CASES]),
                      ("zpa2_explore.json", [(k, ini, oi, use) for k, ini, oi, use, _ in D2.CASES])):
        R = json.load(open(os.path.join(HERE, "data", fn)))
        for k, ini, oi, use in cases:
            if oi:
                continue                           # minority outcomes: actions stored for the mode only
            e, q = R[k - 1]["ex"], R[k - 1]["by_initiator"][ini]
            sg = signature(e["seq1"], e["seq0"], q["actions"], {1: q["bind"][0], 0: q["bind"][1]})
            table.setdefault(sg, set()).add(use.split("(")[0])
    return {k: sorted(v) for k, v in table.items()}


if __name__ == "__main__":
    for sg, ds in sorted(calibrate().items(), key=lambda x: x[1]):
        print(f"{', '.join(ds):28s} {sg}")


def family(sig):
    """Design family of a signature, by pattern (so signatures not seen in ZPA1-2 still get a family).
    "|"-joined signatures (both initiations made the product) get one family if they agree, else "ambiguous"."""
    if " | " in sig:
        fs = {family(s) for s in sig.split(" | ")}
        return fs.pop() if len(fs) == 1 else "ambiguous"
    if sig in ("unmatched", "no reaction", "inert", "maxlen") or sig.startswith(("error", "trace error")):
        return {"inert": "inert", "maxlen": "maxlen"}.get(sig, "unmatched" if sig in ("unmatched", "no reaction")
                                                         else "error")
    t = sig.split(" ; ")
    if len(t) == 2 and t[0].startswith("wr B[") and t[0].endswith("->A.end") and t[1] == "cut A@oldend":
        return "copyoff" if t[0].startswith("wr B[start..end]") else "copyoffpart"
    if len(t) == 2 and t[0].startswith("wr A[") and t[0].endswith("->B.end") and t[1] == "cut B@oldend":
        return "selfcopy"
    if len(t) == 2 and t[0].startswith("wr A[") and "->A." in t[0] and t[1] in ("cut A@oldend", "cut A@incopy"):
        return "autocopyoff"                       # A copies itself (or part) onto its own end, cuts the copy off
    if len(t) == 2 and t[0].startswith("wr B[") and t[0].endswith("->A.end") and t[1] == "cut A@incopy":
        return "graft"
    if (len(t) == 3 and t[0].startswith("wr B[") and t[1].startswith("cut A@") and t[2].startswith("wr B[")
            and t[2].endswith("->A.end")):
        return "pinch"
    if t[0].startswith("cut B@") and len(t) >= 2 and t[1].startswith("wr A[") and t[1].endswith("->B.end"):
        return "retail"
    if (len(t) >= 3 and t[0].startswith("wr B[start..mid 1]->A.") and t[1].startswith("wr A[")
            and "->B." in t[1] and t[2].startswith("cut B@")):
        return "regrow"
    if len(t) >= 2 and t[0].startswith("wr B[") and "->A." in t[0] and t[-1].startswith("cut A@") and \
            t[-1] != "cut A@oldend":
        return "shed"
    if len(t) == 2 and t[0].startswith("wr A[") and t[0].endswith("->B.end") and t[1].startswith("cut A@"):
        return "donateshed"
    if len(t) == 1 and t[0].startswith("cut A@"):
        return "release A"
    if len(t) == 1 and t[0].startswith("cut B@"):
        return "release B"
    if all(x.startswith("wr") for x in t):
        return "copy, no cut"
    return "other"
