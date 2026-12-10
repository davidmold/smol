#!/usr/bin/env python3
"""Summarise the L1 screen (docs/language_search.md section 3) and propose the 8 L2 languages.

    summarise_screen.py SCREEN_DIR > summary.txt

Reads SCREEN_DIR/refs.tsv and screen.tsv (smol-screen). Per language: the measures on the compiled
seed (primary: the seed is the L2 AGENT and the one reference viable in every language), and the
mean over the language's viable references (secondary; the set of viable references differs
between languages). Decided after L1 (LANG_PLAN.md): the variety measure is executed-code variety
(exec200: distinct executed code among the walks' accepted variants by 200 steps), not code-skeleton
variety (skel200, still reported). The stop rule (3x range in single-mutant robustness or in
executed-code variety) and the section 4 selection are applied to the seed's measures: classic
(1010); the York point (2010); the lowest and highest in robustness (single_w); the lowest and
highest in executed-code variety; and two near the middle: the language nearest the median
robustness and the one nearest the median variety. A choice that coincides with one already
chosen is replaced by the next distinct language in that rank order.
"""
import csv
import statistics
import sys

NAMES = {
    "copy": {"0": "coarse", "1": "classic", "2": "fine"},
    "args": {"0": "classic", "1": "blocks"},
    "label": {"0": "strict", "1": "classic", "2": "graded"},
    "order": {"0": "classic", "1": "grouped"},
}


def describe(code):
    c, a, k, o = code
    parts = []
    if c != "1":
        parts.append(f"{NAMES['copy'][c]} copy")
    if a != "0":
        parts.append("block args")
    if k != "1":
        parts.append(f"{NAMES['label'][k]} labels")
    if o != "0":
        parts.append("grouped order")
    return ", ".join(parts) or "classic"


def read(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main(d):
    refs = read(f"{d}/refs.tsv")
    rows = read(f"{d}/screen.tsv")
    codes = sorted({r["lang"] for r in refs})
    viable = {c: [r["ref"] for r in refs if r["lang"] == c and r["viable"] == "1"] for c in codes}
    seed = {r["lang"]: r for r in rows if r["ref"] == "seed"}
    by = {}
    for r in rows:
        by.setdefault(r["lang"], []).append(r)
    keys = ["exec200", "single_w", "single_u", "single_code_w", "single_letter_w", "double", "accept", "dist200", "skel200", "skel_walk200", "phen200", "steps_per_copy"]

    print("L1 screen summary (docs/language_search.md section 3)\n")
    print("Compiled references viable in their language (section 2):")
    for ref in ["seed", "e57", "e21", "e32", "e36"]:
        n = sum(1 for c in codes if ref in viable[c])
        print(f"  {ref:5s} {n:2d} of {len(codes)}")
    print(f"  languages with no viable reference: {sum(1 for c in codes if not viable[c])}\n")
    print("Which axis makes an evolved reference non-viable: viable in how many languages at each level")
    print("(and in the six one-axis departures from classic: 0010 2010 1110 1000 1020 1011):")
    axes = [("L_COPY", 0, "012"), ("L_ARGS", 1, "01"), ("L_LABEL", 2, "012"), ("L_ORDER", 3, "01")]
    for ref in ["seed", "e57", "e21", "e32", "e36"]:
        parts = []
        for name, i, lv in axes:
            cnt = [sum(1 for c in codes if c[i] == l and ref in viable[c]) for l in lv]
            tot = [sum(1 for c in codes if c[i] == l) for l in lv]
            parts.append(name + " " + " ".join(f"{l}:{n}/{t}" for l, n, t in zip(lv, cnt, tot)))
        one = " ".join(f"{c}{'+' if ref in viable[c] else '-'}" for c in ["1010", "0010", "2010", "1110", "1000", "1020", "1011"])
        print(f"  {ref:5s} " + "; ".join(parts) + f"  | {one}")
    print()

    print("Per language, on the compiled seed (primary) | mean over viable references (secondary):")
    hdr = f"{'lang':5s} {'description':40s} {'refs':>4s} {'single_w':>8s} {'code':>6s} {'letter':>6s} {'double':>6s} {'accept':>6s} {'dist200':>7s} {'skel200':>7s} {'exec200':>7s} {'phen200':>7s} {'st/copy':>7s} | {'single_w':>8s} {'exec200':>8s}"
    print(hdr)
    for c in codes:
        s = seed.get(c)
        m = by.get(c, [])
        mean = lambda k: statistics.mean(float(r[k]) for r in m) if m else float("nan")
        if s is None:
            print(f"{c:5s} {describe(c):40s} {len(viable[c]):4d}  (seed not viable)")
            continue
        print(f"{c:5s} {describe(c):40s} {len(viable[c]):4d} {float(s['single_w']):8.3f} {float(s['single_code_w']):6.3f} {float(s['single_letter_w']):6.3f} "
              f"{float(s['double']):6.3f} {float(s['accept']):6.3f} {float(s['dist200']):7.1f} {int(s['skel200']):7d} {int(s['exec200']):7d} {int(s['phen200']):7d} {float(s['steps_per_copy']):7.0f} | "
              f"{mean('single_w'):8.3f} {mean('exec200'):8.0f}")

    # executed variety per executed instruction (decided before L2): the raw count divided by (a)
    # the number of instructions in the compiled seed's own executed code (static sites; fine copy
    # has two more, coarse copy two fewer) and (b) the steps of one self-copy (dynamic)
    ninstr = {r["lang"]: len(r["executed"].split()) for r in refs if r["ref"] == "seed"}
    print("\nExecuted-code variety per executed instruction (seed):")
    print(f"{'lang':5s} {'exec200':>7s} {'sites':>5s} {'per site':>8s} {'steps/copy':>10s} {'per step':>8s}")
    for c in codes:
        if c in seed:
            e = int(seed[c]["exec200"]); spc = float(seed[c]["steps_per_copy"])
            print(f"{c:5s} {e:7d} {ninstr[c]:5d} {e / ninstr[c]:8.1f} {spc:10.0f} {e / spc:8.2f}")
    per_site = {c: int(seed[c]["exec200"]) / ninstr[c] for c in seed}
    print(f"  range per site: {min(per_site.values()):.1f}-{max(per_site.values()):.1f} = {max(per_site.values()) / min(per_site.values()):.2f}x")

    rob = {c: float(seed[c]["single_w"]) for c in seed}
    var = {c: int(seed[c]["exec200"]) for c in seed}
    rr = max(rob.values()) / min(rob.values())
    vr = max(var.values()) / min(var.values())
    print(f"\nStop rule (seed): robustness range {min(rob.values()):.3f}-{max(rob.values()):.3f} = {rr:.2f}x; "
          f"executed-code variety {min(var.values())}-{max(var.values())} = {vr:.2f}x; "
          f"{'PROCEED to L2 (>= 3x)' if max(rr, vr) >= 3 else 'STOP: below 3x in both (widen the family)'}")
    stop = max(rr, vr) < 3
    # also on the secondary (mean over viable references)
    rob2 = {c: statistics.mean(float(r["single_w"]) for r in by[c]) for c in by}
    var2 = {c: statistics.mean(float(r["exec200"]) for r in by[c]) for c in by}
    sk = {c: int(seed[c]["skel200"]) for c in seed}
    print(f"  (old measure, code-skeleton variety on the seed: {max(sk.values()) / min(sk.values()):.2f}x)")
    print(f"  (secondary, mean over viable references: robustness {max(rob2.values()) / min(rob2.values()):.2f}x, variety {max(var2.values()) / min(var2.values()):.2f}x)")

    if stop:
        print("\nThe stop rule is not met: no L2 selection (the family needs widening first).")
        return
    chosen = []

    def take(order, why):
        for c in order:
            if NO_COARSE and c[0] == "0":
                continue
            if c not in [x for x, _ in chosen]:
                chosen.append((c, why))
                return

    take(["1010"], "classic")
    take(["2010"], "York point (fine copy, otherwise classic)")
    take(sorted(rob, key=lambda c: (rob[c], c)), f"lowest robustness")
    take(sorted(rob, key=lambda c: (-rob[c], c)), f"highest robustness")
    take(sorted(var, key=lambda c: (var[c], c)), f"lowest executed-code variety")
    take(sorted(var, key=lambda c: (-var[c], c)), f"highest executed-code variety")
    mr = statistics.median(rob.values())
    mv = statistics.median(var.values())
    take(sorted(rob, key=lambda c: (abs(rob[c] - mr), c)), f"near the middle in robustness (median {mr:.3f})")
    take(sorted(var, key=lambda c: (abs(var[c] - mv), c)), f"near the middle in executed-code variety (median {mv:.0f})")
    print("\nProposed 8 languages for L2 (section 4 rule, seed measures):")
    for c, why in chosen:
        print(f"  {c}  {describe(c):40s} robustness {rob[c]:.3f}  exec200 {var[c]:5d}  per site {per_site[c]:6.1f}  steps/copy {float(seed[c]['steps_per_copy']):5.0f}  -- {why}")


# --no-coarse (David, 10 Dec 2026): coarse copy (L_COPY 0) is dropped from L2 after the bench
# (junk runaway to MAXLEN); its languages are skipped as candidates, ranks and medians stay over all 36
NO_COARSE = "--no-coarse" in sys.argv

if __name__ == "__main__":
    main(sys.argv[1])
