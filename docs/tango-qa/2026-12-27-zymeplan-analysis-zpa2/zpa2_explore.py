#!/usr/bin/env python3
"""ZPA Step 2 (Susan Stepney, 27 Dec 2026; exploratory). The chosen rare and strange reactions in vitro.

For each triple of data/zpa2_picks.tsv (zpa2_select.py), the same analysis as ZPA Step 1 (zpa1_explore.analyse):
smol-react --pointers 2222, mutation off, binding forced, 20 seeds, both initiations of A (side 1) executing on B
(side 0); modal outcome, whether it contains the in vivo product, the trace as a concrete ZymePlan stage checked by
the frozen interpreter (zymeplan_zp10), overwrites, and whether I executed code written in the reaction.
Then, for every pick (in vivo product made or not), NMU in vitro runs with mutation on at the Tango rate, classed
as in zpa1_mutation.py, and how often the in vivo product is made (and in which class).
Writes data/zpa2_explore.json.   Usage: zpa2_explore.py   (ends with "done")
"""
import collections, csv, json, os, sys
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zpa1_explore as E  # noqa: E402
import zpa1_mutation as M  # noqa: E402

NMU = int(os.environ.get("NMU", 1000))


def mutation(r, pool):
    A, B, P = r["seq1"], r["seq0"], r["seqp"]
    ref, refo = collections.defaultdict(set), collections.defaultdict(set)
    for s in range(1, 21):
        for ini, b in M.blocks(A, B, s, False).items():
            ref[ini].add(M.path(b))
            refo[ini].add((b["final"].get(1, ""), b["final"].get(0, ""), tuple(x for x in b["prods"] if x)))
    cls, made = collections.defaultdict(collections.Counter), collections.Counter()
    for res in pool.imap_unordered(M.job, [(A, B, M.SEED0 + k) for k in range(NMU)], chunksize=20):
        for ini, (a1, b1, L, b) in res.items():
            o = (a1, b1, L)
            if o in refo[ini]:
                c = "unchanged"
            elif M.path(b) in ref[ini]:
                c = "copy only"
            else:
                c = "behaviour, ran written code" if M.ran_written_before(b, ref[ini])[1] else "behaviour, other"
            cls[ini][c] += 1
            if P in L or P in (a1, b1):
                made[f"{ini}: {c}"] += 1
    return {ini: dict(c) for ini, c in cls.items()}, dict(made)


if __name__ == "__main__":
    picks = list(csv.DictReader(open(os.path.join(HERE, "data", "zpa2_picks.tsv")), delimiter="\t"))
    exs = [dict(p, world=p["run"], self="self" if p["seq1"] == p["seq0"] else "pair", n=int(p["n_window"]))
           for p in picks]
    res = []
    with Pool(8) as pool:
        for i, r in enumerate(pool.imap(E.job, exs)):
            r["pick"] = picks[i]
            r["mutation"], r["made_mutated"] = mutation(exs[i], pool)
            e = r["ex"]
            for ini, q in r["by_initiator"].items():
                print(f"[{i + 1}/{len(exs)}] {e['world']} {e['rel']:8s} n={e['n']:6d} |A|={len(e['seq1'])} "
                      f"|B|={len(e['seq0'])} |p|={len(e['seqp'])} ini {ini}: P(bind) {q['p_bind']:.3f} mode "
                      f"{q['nmode']}/{q['nseed']}, in vivo product {q['invivo_in_mode']}/{q['invivo_in_any']}; "
                      f"acts {len(q['actions'])}; ZP ok {q['zp_ok']} {q['zp_err']}; over {q['overwrites']}, "
                      f"ran written {q['exec_written']}", flush=True)
            print(f"   mutated: {r['mutation']} | in vivo product made {r['made_mutated']}", flush=True)
            res.append(r)
    json.dump(res, open(os.path.join(HERE, "data", "zpa2_explore.json"), "w"), indent=1)
    print("done")
