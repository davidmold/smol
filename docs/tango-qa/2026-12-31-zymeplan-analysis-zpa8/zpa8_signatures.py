#!/usr/bin/env python3
"""ZPA Step 8 (Susan Stepney, 31 Dec 2026; exploratory). Reaction signatures of the orig 2222 reactions.

Definitions (Susan's; labels for given reactions, not part of any language):
  signature           a list of schemas
  full signature      the schemas of the final stage of an implementable plan: the start schema, then the schema
                      after every copy and every cleave
  property signature  the first and last schema of that stage (inputs and outputs only)
At code level a copy step is a maximal run of contiguous copying (srl.trace_actions), so a copy that a plan might
write as two copies carrying straight on is one step here. In-place identity copies are kept, as copies (ZPA Step 7
ruling). Subunits are the reaction-defined atoms of ZPA Steps 6-7.

Data: the ZPA5 orig runs (t2b1 founder, I2R2W2F2, WORLD1/3 x RND01-20; data/zpa5/orig_*.tsv). Every pair with
>= 100 in vivo products (89.6% of products) was re-run in vitro by zpa5_classify.py; here every such pair and
initiation is re-run again (seed 1) to get its full and property signatures. Each in vivo triple (pair, product)
gets the signatures of the initiations whose in vitro products include its product (as zpa5_classify.py did for
the ZPA5 signature); a product no in vitro initiation makes is "unmatched".
Families are zpa5_signature.family of the ZPA5 action signature.

Q5: does the full signature separate the families? Q6: unique property and full signatures per 50k-step bin.
Writes data/zpa8_signatures.json.   Usage: zpa8_signatures.py   (prints progress, ends with "done")
"""
import csv, json, os, pickle, sys
from collections import defaultdict, Counter
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zpa6_textual as T  # noqa: E402
import zpa7b_textual as T7  # noqa: E402
import zpa1_explore as E  # noqa: E402
import srl  # noqa: E402
import srl2_decompile as SDc  # noqa: E402
import zpa5_signature as G  # noqa: E402

D = os.path.join(HERE, "data", "zpa5")
NB, BIN = 40, 50000
NAMED = lambda f: f not in ("other", "ambiguous", "unmatched", "error", "maxlen", "inert")  # noqa: E731


def path_of(A, B, b, al):
    """Full signature (rows of subunit tuples) of one in vitro reaction, identity copies kept, checked against
    smol's final strings and products."""
    bind, _ = SDc.site(*al)
    acts, _ = srl.trace_actions(A, B, b["rows"], bind[1], bind[0])
    sig = G.signature(A, B, acts, bind)
    S = {1: [(1, i, 0) for i in range(len(A))], 0: [(0, i, 0) for i in range(len(B))]}
    Ls, rows, ident = [], [[list(S[1]), list(S[0])]], 0
    for a in acts:
        if a["kind"] == "maxlen":
            return None, sig, 0, "maxlen"
        if a["kind"] == "wr":
            rs, rp, ws, wp, n = a["rs"], a["rp"], a["ws"], a["wp"], len(a["w"])
            ident += rs == ws and rp == wp
            for j in range(n):
                s, i, g = S[rs][rp + j]
                if wp + j < len(S[ws]):
                    S[ws][wp + j] = (s, i, g + 1)
                else:
                    S[ws].append((s, i, g + 1))
        elif a["kind"] == "cut":
            fs, fp = a["fs"], a["fp"]
            Ls.append(S[fs][fp:])
            S[fs] = S[fs][:fp]
        rows.append([list(S[1]), list(S[0])] + [list(x) for x in Ls])
    sym = {1: A, 0: B}
    word = lambda st: "".join(sym[s][i] for s, i, g in st)  # noqa: E731
    if [word(S[1]), word(S[0]), [word(x) for x in Ls]] != \
            [b["final"].get(1, ""), b["final"].get(0, ""), [x for x in b["prods"] if x]]:
        return None, sig, ident, "replay differs"
    path, _ = T.textual(rows, {1: len(A), 0: len(B)})
    return path, sig, ident, ""


def job(arg):
    A, B = arg
    out = {}
    try:
        res = E.run(A, B, 1)
    except Exception as ex:
        return arg, {"err": type(ex).__name__}
    for ini, (b, al) in res.items():
        try:
            path, sig, ident, why = path_of(A, B, b, al)
        except Exception as ex:
            path, sig, ident, why = None, "error", 0, type(ex).__name__
        out[ini] = dict(full=json.dumps(path) if path else None, prop=json.dumps([path[0], path[-1]]) if path else None,
                        sig=sig, ident=ident, why=why, prods=[x for x in b["prods"] if x])
    return arg, out


if __name__ == "__main__":
    seq = {(r["run"], r["id"]): r["seq"] for r in csv.DictReader(open(os.path.join(D, "orig_species.tsv")),
                                                                     delimiter="\t")}
    pairs = {(r["run"], r["side1"], r["side0"]) for r in csv.DictReader(open(os.path.join(D, "orig_pairsig.tsv")),
                                                                          delimiter="\t")}
    uniq = sorted({(seq[(r, a)], seq[(r, b)]) for r, a, b in pairs})
    print(f"orig: {len(pairs)} run pairs, {len(uniq)} distinct sequence pairs", flush=True)
    cache = os.path.join(HERE, "data", "zpa8_invitro.pkl")
    if os.path.exists(cache):
        res = pickle.load(open(cache, "rb"))
        print(f"  {len(res)} in vitro results from {cache}", flush=True)
    else:
        res = {}
        with Pool(11) as pool:
            for i, (arg, out) in enumerate(pool.imap_unordered(job, uniq, chunksize=16)):
                res[arg] = out
                if (i + 1) % 20000 == 0:
                    print(f"  {i + 1}/{len(uniq)}", flush=True)
        pickle.dump(res, open(cache, "wb"))
    # triples -> signatures, weights per bin
    tot_bin = [0] * NB
    cov_bin = [0] * NB
    sets = {w: [set() for _ in range(NB)] for w in ("full", "prop", "zpa5")}
    run_sets = {w: defaultdict(lambda: [set() for _ in range(NB)]) for w in ("full", "prop")}
    wts = {w: defaultdict(lambda: [0] * NB) for w in ("full", "prop")}
    fam_of = {w: defaultdict(Counter) for w in ("full", "prop", "zpa5")}
    sig_of = {w: defaultdict(Counter) for w in ("full", "prop")}
    example = {}
    ident_mass = 0
    total = matched = 0
    for t in csv.DictReader(open(os.path.join(D, "orig_triples.tsv")), delimiter="\t"):
        bins = [tuple(map(int, x.split(":"))) for x in t["bins"].split(",") if x]
        n = int(t["n"])
        total += n
        for b_, c in bins:
            tot_bin[b_] += c
        k = (t["run"], t["side1"], t["side0"])
        if k not in pairs:
            continue
        A, B, P = seq[(k[0], k[1])], seq[(k[0], k[2])], seq[(k[0], t["product"])]
        out = res.get((A, B), {})
        hit = [v for ini, v in sorted(out.items()) if ini in ("A", "B") and P in v["prods"] and v["full"]]
        if not hit:
            continue
        matched += n
        key = {w: " | ".join(sorted({v[w] for v in hit})) for w in ("full", "prop")}
        z5 = " | ".join(sorted({v["sig"] for v in hit}))
        fam = G.family(z5)
        ident_mass += n * any(v["ident"] for v in hit)
        for w in ("full", "prop"):
            fam_of[w][key[w]][fam] += n
            sig_of[w][key[w]][z5] += n
            if key[w] not in example or example[key[w]][0] < n:
                example[key[w]] = (n, A, B, [v for v in hit][0]["full"], fam, z5)
        fam_of["zpa5"][z5][fam] += n
        for b_, c in bins:
            cov_bin[b_] += c
            for w in ("full", "prop"):
                sets[w][b_].add(key[w])
                run_sets[w][k[0]][b_].add(key[w])
                wts[w][key[w]][b_] += c
            sets["zpa5"][b_].add(z5)
    print(f"products: {total}; with a signature: {matched} ({matched / total:.1%}); "
          f"made with an identity copy: {ident_mass / matched:.2%}", flush=True)

    # Q5: forms whose reactions have more than one named family
    q5 = {}
    for w in ("full", "prop"):
        mixed = []
        for kk, fc in fam_of[w].items():
            nf = [f for f in fc if NAMED(f)]
            if len(nf) > 1 or (len(fc) > 1):
                mixed.append(dict(form=kk, fams=dict(fc), n=sum(fc.values()), named=len(nf)))
        mass = sum(sum(fc.values()) for fc in fam_of[w].values())
        q5[w] = dict(forms=len(fam_of[w]),
                     named_mixed_forms=sum(m["named"] > 1 for m in mixed),
                     named_mixed_mass=sum(m["n"] for m in mixed if m["named"] > 1) / mass,
                     any_mixed_forms=len(mixed),
                     any_mixed_mass=sum(m["n"] for m in mixed) / mass,
                     minority_mass=sum(m["n"] - max(m["fams"].values()) for m in mixed) / mass,
                     zpa5_sigs_per_form_max=max(len(v) for v in sig_of[w].values()),
                     multi_sig_forms=sum(len(v) > 1 for v in sig_of[w].values()),
                     mixed=sorted(mixed, key=lambda m: -m["n"])[:30])
    # how many full signatures per property signature
    per_prop = defaultdict(set)
    for kk in fam_of["full"]:
        for part in kk.split(" | "):
            p = json.loads(part)
            per_prop[json.dumps([p[0], p[-1]])].add(kk)
    # the same at the level of the classes actually used (a triple's key joins its matching initiations)
    per_prop_j = defaultdict(set)
    for kk in fam_of["full"]:
        pk = " | ".join(sorted({json.dumps([json.loads(p)[0], json.loads(p)[-1]]) for p in kk.split(" | ")}))
        per_prop_j[pk].add(kk)
    split = []
    for pk, fs in per_prop_j.items():
        if len(fs) > 1:
            split.append(dict(prop=T7.render(json.loads(pk.split(" | ")[0]), "uni")[1], joined=" | " in pk,
                              n=sum(sum(fam_of["full"][f].values()) for f in fs),
                              fulls=[dict(rows=T7.render(json.loads(f.split(" | ")[0]), "uni")[0],
                                          n=sum(fam_of["full"][f].values()),
                                          fams=dict(fam_of["full"][f]), joined=" | " in f) for f in fs]))
    split.sort(key=lambda d: -d["n"])
    multisig = []
    for kk, sc in sig_of["full"].items():
        if len(sc) > 1:
            multisig.append(dict(form=T7.render(json.loads(kk.split(" | ")[0]), "uni")[1], n=sum(sc.values()),
                                 sigs=dict(sc.most_common(6)), fams=dict(fam_of["full"][kk])))
    multisig.sort(key=lambda d: -d["n"])
    runs_alive = defaultdict(set)
    for r in csv.DictReader(open(os.path.join(D, "orig_bins.tsv")), delimiter="\t"):
        if int(r["products"]) > 0:
            runs_alive[int(r["bin"])].add(r["run"])

    def med(xs):
        xs = sorted(xs)
        return (xs[len(xs) // 2] if len(xs) % 2 else (xs[len(xs) // 2 - 1] + xs[len(xs) // 2]) / 2) if xs else None
    # top signatures (by products) for the page, typeset
    tops = {}
    for w in ("prop", "full"):
        tw = sorted(((sum(v), kk) for kk, v in wts[w].items()), reverse=True)[:12]
        rows = []
        for n, kk in tw:
            part = json.loads(kk.split(" | ")[0])
            r_, ov = T7.render(part, "html")
            fc = fam_of[w][kk]
            rows.append(dict(n=n, share=n / matched, html=r_, overall=ov, fam=fc.most_common(1)[0][0],
                             joined=" | " in kk, nfull=len(per_prop.get(kk, ())) if w == "prop" else None))
        tops[w] = rows
    out = dict(
        products=total, matched=matched, ident_share=ident_mass / matched,
        q5=q5,
        prop_forms=len(fam_of["prop"]), full_forms=len(fam_of["full"]), zpa5_sigs=len(fam_of["zpa5"]),
        full_per_prop=Counter(len(v) for v in per_prop.values()),
        full_per_prop_joined=Counter(len(v) for v in per_prop_j.values()), split=split[:40], multisig=multisig[:40],
        bins=[dict(bin=b_, start=b_ * BIN, products=tot_bin[b_], covered=cov_bin[b_],
                   runs=len(runs_alive[b_]),
                   prop=len(sets["prop"][b_]), full=len(sets["full"][b_]), zpa5=len(sets["zpa5"][b_]),
                   prop_run_median=med([len(v[b_]) for r, v in run_sets["prop"].items() if r in runs_alive[b_]]),
                   full_run_median=med([len(v[b_]) for r, v in run_sets["full"].items() if r in runs_alive[b_]]))
              for b_ in range(NB)],
        tops=tops,
        fails=Counter(v["why"] for o in res.values() for v in o.values() if isinstance(v, dict) and v.get("why")))
    json.dump(out, open(os.path.join(HERE, "data", "zpa8_signatures.json"), "w"), indent=1, default=str)
    print(json.dumps({w: {k: v for k, v in q5[w].items() if k != "mixed"} for w in q5}), flush=True)
    print("forms: prop", out["prop_forms"], "full", out["full_forms"], "zpa5 signatures", out["zpa5_sigs"])
    print("done")
