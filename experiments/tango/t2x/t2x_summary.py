"""summary of t2x_analysis outputs: codes by condition, I-mixed shares, cycles rule vs measured"""
import csv, collections, statistics as st, sys
X = "/home/davidmold/gpuruns/tango/t2x"; T = "/home/davidmold/gpuruns/tango"
orig = {}
for p in (f"{T}/t2an3/alive_worlds.tsv", f"{T}/t2b2_sr4_an/alive_worlds.tsv"):
    for r in csv.DictReader(open(p), delimiter="\t"):
        orig.setdefault(r["world"] if "t2an3" in p else "sr4:" + r["world"], r)
def f(v): return None if v in ("", None) else float(v)
for s in ("b1", "sr4"):
    rows = list(csv.DictReader(open(f"{X}/an_{s}.tsv"), delimiter="\t"))
    O = lambda w: orig[w if s == "b1" else "sr4:" + w]
    print(f"\n===== {s}: {len(rows)} worlds")
    codes = collections.defaultdict(collections.Counter)
    for l in list(open(f"{X}/an_{s}.codes.tsv"))[1:]:
        lab, c, k, _ = l.split("\t"); codes[lab[:8]][c] += int(k)
    bycond = collections.defaultdict(list)
    for r in rows: bycond[r["world"][:8]].append(r)
    print("cond irrel n | codes (pooled placed copies of late abundant species) | I_mixed med/max | I_none med | R_mixed med")
    for c in sorted(bycond):
        rs = bycond[c]; cc = codes[c]; t = sum(cc.values())
        nn = lambda k: [f(r[k]) for r in rs if r[k] != ""] or [float("nan")]
        im = nn("I_mixed"); ino = nn("I_none"); rm = nn("R_mixed")
        print(f"{c} {O(rs[0]['world'])['irrel']} {len(rs)} | " + " ".join(f"{k}:{v/t:.3f}" for k, v in cc.most_common(4) if v / t >= 0.001)
              + f" | {st.median(im):.4f}/{max(im):.4f} | {st.median(ino):.4f} | {st.median(rm):.4f}")
    print("worlds with no placed copies of late abundant species:", [r["world"] for r in rows if r["I_mixed"] == ""] or "none")
    im = [f(r["I_mixed"]) for r in rows if r["I_mixed"] != ""]
    print(f"I_mixed over worlds: median {st.median(im):.4f}, worlds > 0.01: {sum(v > 0.01 for v in im)}, > 0.5: {sum(v > 0.5 for v in im)}: "
          + ", ".join(f"{r['world']} {f(r['I_mixed']):.3f}" for r in rows if r["I_mixed"] != "" and f(r["I_mixed"]) > 0.01))
    # cycles
    oc = [r for r in rows if O(r["world"])["family_cycle"] == "1"]
    print(f"original analysis (rule, 1.5/1.75/2M median) family_cycle=1: {len(oc)} worlds; regime network: {sum(O(r['world'])['regime']=='network' for r in rows)}")
    for tag in ("rule", "meas"):
        cyc = [r for r in rows if f(r[f"{tag}_cycle_med"]) is not None and f(r[f"{tag}_cycle_med"]) >= 1]
        anyc = [r for r in rows if r[f"{tag}_cycle_1750k"] == "1" or r[f"{tag}_cycle_2000k"] == "1"]
        cb = sum(int(r[f"{tag}_cycle_bins"]) for r in rows); tb = sum(int(r[f"{tag}_two_bins"]) for r in rows)
        print(f"{tag}: cycle at both 1.75M and 2M: {len(cyc)}; at either: {len(anyc)}; net_track bins 1.55-2M with a family cycle {cb}, two-family {tb} (of {sum(int(r[f'{tag}_bins']) for r in rows)})")
    ch = [(r["world"], k) for r in rows for k in ("cycle_1750k", "cycle_2000k") if r["rule_" + k] != r["meas_" + k]]
    chb = [(r["world"], r["rule_cycle_bins"], r["meas_cycle_bins"], r["rule_two_bins"], r["meas_two_bins"]) for r in rows
           if (r["rule_cycle_bins"], r["rule_two_bins"]) != (r["meas_cycle_bins"], r["meas_two_bins"])]
    print("points where rule and measured cycle differ:", ch or "none")
    print("worlds where net_track bins differ (rule cyc, meas cyc, rule two, meas two):", chb or "none")
    for r in oc:
        print(f"  orig-cycle world {r['world']}: rule {r['rule_cycle_1750k']}/{r['rule_cycle_2000k']} meas {r['meas_cycle_1750k']}/{r['meas_cycle_2000k']} "
              f"sccfam meas {r['meas_sccfam_1750k']}/{r['meas_sccfam_2000k']} recip {r['meas_recip_1750k']}/{r['meas_recip_2000k']} "
              f"cross rule {f(r['rule_cross']):.3f} meas {f(r['meas_cross']):.3f} I_mixed {r['I_mixed']} bins cyc {r['rule_cycle_bins']}->{r['meas_cycle_bins']} two {r['rule_two_bins']}->{r['meas_two_bins']}")
    dc = [abs(f(r["meas_cross"]) - f(r["rule_cross"])) for r in rows if r["meas_cross"] and r["rule_cross"]]
    print(f"|cross share meas - rule|: median {st.median(dc):.4f}, max {max(dc):.4f}")
