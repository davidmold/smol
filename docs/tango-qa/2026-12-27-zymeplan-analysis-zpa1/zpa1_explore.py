#!/usr/bin/env python3
"""ZPA Step 1 (Susan Stepney, 27 Dec 2026; exploratory): using ZymePlan for analysis. Part 1, observe.

Chooses diverse reaction types from the in vivo examples of the preliminary orig POINTERS 2222 runs
(data/rel_examples.tsv: one row per in vivo product class example, with the side-1, side-0 and product sequences),
runs each pair in vitro with smol-react (--pointers 2222, mutation off, binding forced, 20000-step cap, seeds
1..NSEED), and for the block where the example's side-1 molecule is string 1:
  - the modal in vitro outcome [A', B'] + L and whether it contains the in vivo product;
  - the trace's actions (srl.trace_actions: maximal copy runs and effective cuts), written as one concrete
    ZymePlan stage (frozen syntax, zymeplan_zp10.py) whose parts are given from the actual strings; the stage is
    run by the ZymePlan interpreter and must reproduce the in vitro outcome;
  - whether any copy overwrote existing symbols, and whether I later executed a symbol written in this reaction.
Writes data/zpa1_explore.json.   Usage: zpa1_explore.py     (ends with "done")
"""
import collections, csv, json, os, subprocess, sys, tempfile
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import kappa_replay as K  # noqa: E402
import srl  # noqa: E402
import srl2_decompile as SDc  # noqa: E402
import zymeplan_zp10 as Z  # noqa: E402

REACT = SDc.REACT
NSEED = 20
NAME = {1: "A", 0: "B"}

# (label, world, rel, side1, side0, product): chosen by hand from rel_examples.tsv / orig2222_relclass.tsv, one per
# product class, the most frequent in vivo example of the class (n), several worlds
PICK_CLASSES = ["eqB", "eqA", "BB", "subA_pre", "subA_suf", "subB_suf", "supB", "AB", "other", "supA", "mutA"]


def examples():
    rows = []
    for fn in ("rel_examples.tsv", "rel_examples_new.tsv"):
        rows += list(csv.DictReader(open(os.path.join(HERE, "data", fn)), delimiter="\t"))
    seen, out = set(), []
    for r in rows:
        k = (r["world"], r["side1"], r["side0"], r["product"])
        if k not in seen:
            seen.add(k)
            r["n"] = int(r["n"])
            out.append(r)
    return out


def run(seq1, seq0, seed):
    same = seq1 == seq0
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "m.txt")
        open(p, "w").write(f"R A {seq1}\n" + ("" if same else f"R B {seq0}\n"))
        cmd = [REACT, p, "20000", "--steptrace", "--pointers", "2222", "--align", "--seed", str(seed)]
        txt = subprocess.run(cmd + (["--self"] if same else []), capture_output=True, text=True, timeout=300).stdout
    lines = txt.splitlines()
    als = [tuple(int(v) for v in m.groups()[2:]) for m in (SDc.AL.match(ln) for ln in lines) if m]
    bl = list(K.blocks([ln for ln in lines if not ln.lstrip().startswith("align")]))
    out = {}                                    # initiator -> (block, alignment): A executing on B
    for b, al in zip(bl, als):
        if b["p"] > 0 and (b["s1"], b["s2"]) == ("A", "A" if same else "B"):
            out.setdefault(b["ini"], (b, al))
    return out


def outcome(b):
    return (b["final"].get(1, ""), b["final"].get(0, ""), tuple(x for x in b["prods"] if x))


def zp_stage(A, B, acts):
    """The trace's actions as one ZymePlan stage, with every part given. -> (text, given) or (None, reason)."""
    S = {1: A, 0: B}
    steps, given = [], {}
    for i, a in enumerate(acts, 1):
        if a["kind"] == "maxlen":
            return None, "reaches MAXLEN"
        if a["kind"] == "wr":
            rs, rp, ws, wp, n = a["rs"], a["rp"], a["ws"], a["wp"], len(a["w"])
            facts, rparts = [], []
            pre, mid, post = S[rs][:rp], S[rs][rp:rp + n], S[rs][rp + n:]
            for nm, v in ((f"P{i}", pre), (f"C{i}", mid), (f"Q{i}", post)):
                if v:
                    rparts.append(nm)
                    given[nm] = v
            facts.append(f"{NAME[rs]} = {' + '.join(rparts)}")
            if wp == len(S[ws]):
                wplace = f"{NAME[ws]}.end"
            elif wp == 0:
                wplace = f"{NAME[ws]}.start"
            else:
                facts.append(f"{NAME[ws]} = U{i} + V{i}")
                given[f"U{i}"], given[f"V{i}"] = S[ws][:wp], S[ws][wp:]
                wplace = f"V{i}.start"
            steps.append("{" + ", ".join(facts) + "} ; " + f"W -> {wplace} ; R -> C{i}.start ; copy to C{i}.end")
            s = S[ws]
            S[ws] = s[:wp] + a["w"] + s[wp + n:]
        else:
            fs, fp = a["fs"], a["fp"]
            if fp == 0:
                steps.append(f"F -> {NAME[fs]}.start ; cleave")
            else:
                steps.append("{" + f"{NAME[fs]} = K{i} + T{i}" + "} ; " + f"F -> K{i}.end ; cleave")
                given[f"K{i}"], given[f"T{i}"] = S[fs][:fp], S[fs][fp:]
            S[fs] = S[fs][:fp]
    return (" ;\n    ".join(steps) if steps else "skip"), given


def written_code(rows, A, B):
    """Did a copy overwrite existing symbols, and did I later execute a symbol written in this reaction?"""
    S = {1: list(A), 0: list(B)}
    wrote, over, execw = set(), 0, 0
    for r in rows:
        if (r[2], r[3]) in wrote:
            execw += 1
        if r[1] == "=":
            rs, rp, ws, wp = r[4], r[5], r[6], r[7]
            if rp < len(S[rs]) and wp <= len(S[ws]) and wp < 1000:
                x = S[rs][rp]
                if wp < len(S[ws]):
                    over += S[ws][wp] != x
                    S[ws][wp] = x
                else:
                    S[ws].append(x)
                wrote.add((ws, wp))
        elif r[1] == "%":
            fs, fp = r[8], r[9]
            if fp < len(S[fs]):
                S[fs] = S[fs][:fp]
                wrote = {(s, p) for s, p in wrote if s != fs or p < fp}
    return over, execw


def analyse(A, B, blocks_by_seed, seqp):
    outs, blocks = collections.Counter(), {}
    for b, al in blocks_by_seed:
        o = outcome(b)
        outs[o] += 1
        blocks.setdefault(o, (b, al))
    mode, nmode = outs.most_common(1)[0]
    b, al = blocks[mode]
    bind, bindend = SDc.site(*al)
    acts, _ = srl.trace_actions(A, B, b["rows"], bind[1], bind[0])
    text, given = zp_stage(A, B, acts)
    zp_ok, zp_err = None, ""
    if text is not None:
        try:
            st = Z.run(Z.parse(text.replace("\n", " "), {})[0], A, B, bind, bindend, "2222", given)
            zp_ok = (st.S[1], st.S[0], tuple(st.L)) == mode
        except Z.ZPError as e:
            zp_ok, zp_err = False, str(e)
    else:
        zp_err = given
    over, execw = written_code(b["rows"], A, B)
    allp = [p for o in outs for p in (o[0], o[1]) + o[2]]
    return dict(outcomes=[[list(o[:2]) + [list(o[2])], c] for o, c in outs.most_common()], nseed=sum(outs.values()),
                mode=[mode[0], mode[1], list(mode[2])], nmode=nmode,
                invivo_in_mode=seqp in (mode[0], mode[1]) + mode[2], invivo_in_any=seqp in allp,
                steps=len(b["rows"]), end=b["end"], p_bind=b["p"],
                actions=[dict(kind=a["kind"], **({"rs": a["rs"], "rp": a["rp"], "ws": a["ws"], "wp": a["wp"],
                                                  "n": len(a["w"])} if a["kind"] == "wr" else
                                                 {"fs": a["fs"], "fp": a["fp"], "prod": len(a["prod"])}
                                                 if a["kind"] == "cut" else {})) for a in acts],
                zp_stage=text, zp_given=given if text else {}, zp_ok=zp_ok, zp_err=zp_err,
                overwrites=over, exec_written=execw, bind=[bind[1], bind[0]], bindend=[bindend[1], bindend[0]])


def job(ex):
    """Both initiations of A executing on B (a self pair has one)."""
    A, B = ex["seq1"], ex["seq0"]
    per = collections.defaultdict(list)
    for s in range(1, NSEED + 1):
        for ini, (b, al) in run(A, B, s).items():
            per[ini].append((b, al))
    res = dict(ex={k: ex[k] for k in ("world", "self", "rel", "side1", "side0", "product", "n", "seq1", "seq0",
                                      "seqp")})
    res["by_initiator"] = {ini: analyse(A, B, bl, ex["seqp"]) for ini, bl in sorted(per.items())}
    return res


def choose(exs):
    """The most frequent in vivo example of each class (n), plus the three most frequent in vivo examples whose
    in vitro reaction did not make the in vivo product (orig2222_relclass.tsv same = False)."""
    out = []
    for c in PICK_CLASSES:
        cand = sorted([e for e in exs if e["rel"] == c], key=lambda e: -e["n"])
        if cand:
            out.append(cand[0])
    rc = list(csv.DictReader(open(os.path.join(HERE, "data", "orig2222_relclass.tsv")), delimiter="\t"))
    diff = sorted({(r["world"], r["id1"], r["id0"], r["idp"], int(r["n"])) for r in rc if r["same"] == "False"},
                  key=lambda t: -t[4])
    idx = {(e["world"], e["side1"], e["side0"], e["product"]): e for e in exs}
    k, used = 0, set()
    for w, a, b, p, n in diff:
        e = idx.get((w, a, b, p))
        if e and e not in out and (w, a, b) not in {(x["world"], x["side1"], x["side0"]) for x in out} \
                and (w, e["rel"]) not in used:
            out.append(e)
            used.add((w, e["rel"]))
            k += 1
        if k == 4:
            break
    return out


if __name__ == "__main__":
    exs = choose(examples())
    print(f"{len(exs)} examples")
    with Pool(8) as pool:
        res = []
        for i, r in enumerate(pool.imap(job, exs)):
            e = r["ex"]
            for ini, q in r["by_initiator"].items():
                print(f"[{i + 1}/{len(exs)}] {e['world']} {e['rel']:8s} n={e['n']:6d} |A|={len(e['seq1'])} "
                      f"|B|={len(e['seq0'])} |p|={len(e['seqp'])} initiator {ini}: P(bind) {q['p_bind']:.3f} "
                      f"bind {q['bind']}, mode {q['nmode']}/{q['nseed']}, in vivo product made {q['invivo_in_mode']}; "
                      f"actions {len(q['actions'])}; ZymePlan stage ok {q['zp_ok']} {q['zp_err']}; "
                      f"overwrites {q['overwrites']}, I ran written code {q['exec_written']}", flush=True)
            res.append(r)
    json.dump(res, open(os.path.join(HERE, "data", "zpa1_explore.json"), "w"), indent=1)
    print("done")
