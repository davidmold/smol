#!/usr/bin/env python3
"""Measured executors for T2 survivors (16 Dec 2026, David): worlds resumed from their 1.5M
checkpoint to 2M with EXECLOG 1 (t2x_launch.sh), analysed from exec.tsv and, for comparison, from
the same rows under the starting-side rule (net_family.copier_of: exec.tsv hidden). Everything is
the late window (1.5M, 2M], the steps the resumed runs logged.

    t2x_analysis.py OUT.tsv LABEL=RESUMED_DIR=ORIGINAL_DIR ...      (ends with "done")

Per world:
- codes: placed copies of the late abundant species (t2_analysis.extract_alive's set: abundant in
  any of the 5 late 100k windows) by exec.tsv's I R W letters (a active, p passive, m mixed, -
  no copy instruction), and the shares with I mixed, I none, R mixed;
- copier shares (self / same family / other family / rare copier) as extract_alive, under the
  rule and measured (copies with no measured copier left out);
- family network (net_family.family_net) at 1.75M and 2M only (the 1.5M point's 10k window lies
  before the resume); cycle and SCC per point and their medians, rule and measured;
- net_track bins 1.55M-2M (10 bins): family-cycle bins and two-family bins, rule and measured.
Writes OUT.tsv (per world) and OUT.codes.tsv (per world and code).
"""
import collections
import os
import statistics as st
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import net_family  # noqa: E402
import net_track  # noqa: E402
sys.path.insert(0, os.path.expanduser(os.environ.get("TOOLS", "~/smol-lang/tools")))
import lang_readouts as lr  # noqa: E402
from rapidfuzz.distance import Levenshtein  # noqa: E402

WLEN = 100000; NW = 20; T0, T1 = 1500000, 2000000; PTS = (1750000, 2000000)
_has_exec = net_family.has_exec


def mode(measured):
    net_family.has_exec = _has_exec if measured else (lambda d: False)


def shares(R, idig, abund, seqa):
    cnt = collections.Counter(); dist = {}; codes = collections.Counter()
    for t, act, pas, x, k, a, _, code in net_family.copy_rows(R, idig, T0, T1):
        if x not in abund:
            continue
        if code:
            codes[code] += k
        if a is None:
            continue
        if a == x:
            cnt["self"] += k
        elif a not in abund:
            cnt["rare"] += k
        else:
            if (a, x) not in dist:
                dist[(a, x)] = Levenshtein.normalized_distance(seqa[a], seqa[x])
            cnt["same" if dist[(a, x)] <= 0.25 else "cross"] += k
    tc = sum(cnt.values())
    return {k: cnt[k] / tc if tc else None for k in ("self", "same", "cross", "rare")}, codes


def fm(v):
    return "" if v is None else (f"{v:.4f}" if isinstance(v, float) else str(v))


def main():
    out = sys.argv[1]
    cols = None
    with open(out, "w") as f, open(out.replace(".tsv", "") + ".codes.tsv", "w") as g:
        g.write("label\tIRW\tplaced\tshare\n")
        for arg in sys.argv[2:]:
            lab, R, O = arg.split("=")
            idig = net_family.i_digit(O)
            b = [w * WLEN for w in range(NW + 1)]
            A, live, seqa = lr.abundant_sets(O, b)
            abund = set().union(*[set(A[w]) for w in range(NW - 5, NW)])
            r = dict(world=lab)
            for m, tag in ((False, "rule"), (True, "meas")):
                mode(m)
                sh, codes = shares(R, idig, abund, seqa)
                for k, v in sh.items():
                    r[f"{tag}_{k}"] = v
                if m:
                    xt = sum(codes.values())
                    r["placed"] = xt
                    r["I_mixed"] = sum(v for c, v in codes.items() if c[0] == "m") / xt if xt else None
                    r["I_none"] = sum(v for c, v in codes.items() if c[0] == "-") / xt if xt else None
                    r["R_mixed"] = sum(v for c, v in codes.items() if c[1] == "m") / xt if xt else None
                    for c, v in sorted(codes.items(), key=lambda kv: -kv[1]):
                        g.write(f"{lab}\t{c}\t{v}\t{v / xt:.5f}\n")
                net = net_family.family_net(R, times=PTS, idig=idig)
                for t in PTS:
                    v = net[t]
                    r[f"{tag}_cycle_{t // 1000}k"] = v["cycle"] if v else None
                    r[f"{tag}_sccfam_{t // 1000}k"] = v["scc_fam"] if v else None
                    r[f"{tag}_recip_{t // 1000}k"] = v["recip_fam"] if v else None
                s = net_family.summary(net)
                r[f"{tag}_cycle_med"] = s["cycle"]; r[f"{tag}_cross_exact_med"] = s["cross_exact"]
                rows = [x for x in net_track.track(R) if T0 < x["t"] <= T1]
                r[f"{tag}_bins"] = len(rows)
                r[f"{tag}_cycle_bins"] = sum(x["cycle"] for x in rows)
                r[f"{tag}_two_bins"] = sum(x["two"] for x in rows)
            mode(True)
            if cols is None:
                cols = list(r)
                f.write("\t".join(cols) + "\n")
            f.write("\t".join(fm(r[k]) for k in cols) + "\n")
            f.flush(); g.flush()
            print(f"{lab}: I_mixed {fm(r['I_mixed'])} cycle rule {fm(r['rule_cycle_med'])} meas {fm(r['meas_cycle_med'])} "
                  f"two-bins rule {r['rule_two_bins']} meas {r['meas_two_bins']}", flush=True)
    print("done", flush=True)


if __name__ == "__main__":
    main()
