#!/usr/bin/env python3
"""ZPA Step 6 (Susan Stepney, 28 Dec 2026; exploratory). A textual form of SStr: each state of a reaction as a list
of tuples, (A), (B), then the released products in order, each tuple listing the *atoms* of the original strings
it is made of, with _k marking a k-th generation copy (Susan's notation).

Atoms (the uniform labelling): over all states of the reaction, every strand is split into runs of symbols that come
from one original strand, consecutive there, with one copy generation. Each run's ends in its original strand are
boundaries; the atoms of an original strand are the pieces between its boundaries. So a design part only becomes an
atom boundary if something happens there.
Labels: alternative 1, A1, A2, ... and B1, B2, ...; alternative 2, A's atoms G, H, J, K, ... and B's atoms S, T, U,
V, X, ... (I and W skipped as well as F and R, being pointer names too).

Paths:
  SStr path    the rows of the SStr diagram: the start, then the state after each copy and each cleave
  action path  the same, except that a copy that carries straight on from the copy before it (R and W continuing
               where they stopped, as in autocopyoff-run's two copies) is one row: the unit of srl.trace_actions,
               so design paths and code-level paths can be compared
Design level: every SStr diagram case of ZPA Steps 4 and 5 (zpa4_sstr.SCHEM, zpa5_diagrams.SSTR), plus the ZPA1
designs (not drawn as SStr before) on schematic strings. Code level: a stratified sample of the in vivo reactions
(up to PER distinct sequence pairs per action signature per founder, data/zpa5/FD_pairsig.tsv), re-run in vitro
(seed 1); path from the trace's actions with in-place identity copies left out (as in the signature), and checked
against smol's final strings and products. Product weights from data/zpa5/FD_triplesig.tsv.
Ambiguity: how many distinct designs (design level), and distinct signatures and families (code level), share one
final line or one full action path.
Writes data/zpa6_textual.json and data/zpa6_paths.md.   Usage: zpa6_textual.py [PER]   (ends with "done")
"""
import csv, json, os, random, sys
from collections import defaultdict, Counter
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import zymeplan_zp10 as Z  # noqa: E402
import zpa4_sstr as S4  # noqa: E402

SCHEM4 = dict(S4.SCHEM)
import zpa5_diagrams as D5d  # noqa: E402  (patches S4; we only use its SSTR table)
import zpa1_explore as E  # noqa: E402
import srl  # noqa: E402
import srl2_decompile as SDc  # noqa: E402
import zpa5_signature as G  # noqa: E402

DEFS = {}
for fn in ("zpa1_designs.txt", "zpa2_designs.txt", "zpa5_designs.txt"):
    DEFS.update(Z.load(open(os.path.join(HERE, fn), encoding="utf-8").read())[0])
S4.DEFS = DEFS
LET = {1: "GHJKLMNOPQ", 0: "STUVXYZ"}

# key -> (use, source, A layout, B layout, given {part: [labels]})
CASES = {}
for k, (title, la, lb, gv, note) in SCHEM4.items():
    CASES[k] = (f"{k.split('-alt')[0]}(A, B)", "ZPA4 SStr", la, lb, gv)
for k, (use, title, la, lb, gv, note) in D5d.SSTR.items():
    CASES[k] = (use, "ZPA5 SStr", la, lb, gv)
Z1 = {  # ZPA1 designs, not drawn as SStr diagrams before
    "shed": ([("H", 2), ("T", 3)], [("B", 3)], {"H": ["H"]}),
    "shedpart": ([("H", 2), ("T", 3)], [("Q", 2), ("S", 3)], {"H": ["H"], "Q": ["Q"]}),
    "shedall": ([("A", 4)], [("B", 3)], {}),
    "retail": ([("A", 3)], [("K", 3), ("T", 2)], {"K": ["K"]}),
    "retailpart": ([("H", 2), ("S", 3)], [("K", 3), ("T", 2)], {"K": ["K"], "H": ["H"]}),
    "retail2": ([("A", 3)], [("K", 3), ("T", 2)], {"K": ["K"]}),
    "retailpart2": ([("H", 2), ("S", 3)], [("K", 2), ("J", 2), ("T", 2)], {"K": ["K"], "J": ["J"], "H": ["H"]}),
    "regrow": ([("A", 4)], [("E", 1), ("M", 2), ("G", 1)], {"E": ["E"], "Q": ["E", "M"]}),
    "regrow-onto": ([("A", 4)], [("E", 1), ("D", 3)], {"E": ["E"]}),
    "regrow-from": ([("Z", 2), ("S", 3)], [("E", 1), ("M", 2), ("G", 1)], {"E": ["E"], "Q": ["E", "M"], "Z": ["Z"]}),
    "regrow-over": ([("Z", 2), ("S", 2), ("U", 1)], [("E", 1), ("M", 2), ("G", 1)],
                    {"E": ["E"], "Q": ["E", "M"], "Z": ["Z"], "V": ["Z", "S"]}),
}
for k, (la, lb, gv) in Z1.items():
    CASES[k] = (f"{k}(A, B)", "ZPA1 (new SStr)", la, lb, gv)


# ---------------------------------------------------------------- the textual form
def runs(strand):
    """strand: list of (src side, src index, gen). -> [(src, i0, i1, gen)]"""
    out = []
    for s, i, g in strand:
        if out and out[-1][0] == s and out[-1][2] == i and out[-1][3] == g:
            out[-1][2] = i + 1
        else:
            out.append([s, i, i + 1, g])
    return out


def textual(rows, L0):
    """rows: list of states, each a list of strands [A, B, L1, L2, ...]. L0: {1: len A, 0: len B}.
    -> (rows as lists of tuples of (side, atom index, gen)), atoms {side: [(i0, i1)]}"""
    bd = {1: {0, L0[1]}, 0: {0, L0[0]}}
    for st in rows:
        for strand in st:
            for s, a, b, g in runs(strand):
                bd[s].update((a, b))
    atoms = {s: sorted(bd[s]) for s in (0, 1)}
    idx = {s: {x: j for j, x in enumerate(atoms[s])} for s in (0, 1)}
    out = []
    for st in rows:
        row = []
        for strand in st:
            t = []
            for s, a, b, g in runs(strand):
                for j in range(idx[s][a], idx[s][b]):
                    t.append((s, j, g))
            row.append(tuple(t))
        out.append(tuple(row))
    return out, {s: list(zip(atoms[s], atoms[s][1:])) for s in (0, 1)}


def lab(a, alt):
    s, j, g = a
    if alt == 1:
        x = f"{'A' if s == 1 else 'B'}{j + 1}"
    else:
        x = LET[s][j] if j < len(LET[s]) else f"{LET[s][-1]}{j - len(LET[s]) + 2}"
    return x + (f"_{g}" if g else "")


def tup(t, alt):
    return "(" + ",".join(lab(a, alt) for a in t) + ")"


def row_text(row, alt):
    return ",".join(tup(t, alt) for t in row)


def overall(path, alt):
    a, f = path[0], path[-1]
    s = f"{tup(a[0], alt)}.>{tup(a[1], alt)} -> [{tup(f[0], alt)},{tup(f[1], alt)}]"
    return s + "".join(f" + {tup(t, alt)}" for t in f[2:])


# ---------------------------------------------------------------- design level
def schematic(la, lb, gv, name):
    lab_, A, B, i = {}, "", "", 0
    for strand, lay in ((1, la), (0, lb)):
        for nm, n in lay:
            for _ in range(n):
                ch = chr(0x4E00 + i)
                i += 1
                lab_[ch] = nm
                if strand == 1:
                    A += ch
                else:
                    B += ch
    seg = {nm: "".join(c for c in A + B if lab_[c] == nm) for nm in set(lab_.values())}
    given = {f"{p}~{name}": "".join(seg[x] for x in v) for p, v in gv.items()}
    return A, B, given


def design_paths(key):
    use, src, la, lb, gv = CASES[key]
    name = use.split("(")[0]
    A, B, given = schematic(la, lb, gv, name)
    prog, states = S4.steps_of(use, A, B, {1: 0, 0: 0}, {1: 1, 0: 1}, given)
    pos = {c: (1, i) for i, c in enumerate(A)}
    pos.update({c: (0, i) for i, c in enumerate(B)})

    def st_rows(st):
        r = [[(*pos[c], m) for c, m in zip(st["S"][s], st["mask"][s])] for s in (1, 0)]
        r += [[(*pos[c], m) for c, m in zip(p, pm)] for p, pm in zip(st["L"], st["pmask"])]
        return r
    sstr, act, last_copy = [0], [0], None
    for k, s in enumerate(prog, 1):
        if s[0] in ("copy", "copy_to", "cleave"):
            sstr.append(k)
            if s[0] != "cleave" and last_copy is not None and act[-1] == last_copy:
                pre, end = states[k - 1]["ptr"], states[last_copy]["ptr"]
                cont = all(pre[X] is not None and pre[X] == end[X] for X in "RW")
                if cont:
                    act[-1] = k                     # one continuing copy: replace the row
                    last_copy = k
                    continue
            act.append(k)
            last_copy = k if s[0] != "cleave" else None
    allrows = [st_rows(states[k]) for k in range(len(states))]
    path, atoms = textual([allrows[k] for k in sstr], {1: len(A), 0: len(B)})
    apath, _ = textual([allrows[k] for k in act], {1: len(A), 0: len(B)})
    return dict(key=key, use=use, source=src, sstr=path, action=apath)


# ---------------------------------------------------------------- code level
def code_path(A, B, ini, seed=1):
    res = E.run(A, B, seed)
    if ini not in res:
        return None
    b, al = res[ini]
    bind, _ = SDc.site(*al)
    acts, _ = srl.trace_actions(A, B, b["rows"], bind[1], bind[0])
    sig = G.signature(A, B, acts, bind)
    S = {1: [(1, i, 0) for i in range(len(A))], 0: [(0, i, 0) for i in range(len(B))]}
    Ls = []
    rows = [[list(S[1]), list(S[0])]]
    for a in acts:
        if a["kind"] == "maxlen":
            return dict(sig=sig, path=None, why="maxlen")
        if a["kind"] == "wr":
            rs, rp, ws, wp, n = a["rs"], a["rp"], a["ws"], a["wp"], len(a["w"])
            if rs == ws and rp == wp:
                continue                            # in-place identity copy: no change, left out
            for j in range(n):                      # symbol by symbol, as smol copies
                s, i, g = S[rs][rp + j]
                if wp + j < len(S[ws]):
                    S[ws][wp + j] = (s, i, g + 1)
                else:
                    S[ws].append((s, i, g + 1))
        else:
            fs, fp = a["fs"], a["fp"]
            Ls.append(S[fs][fp:])
            S[fs] = S[fs][:fp]
        rows.append([list(S[1]), list(S[0])] + [list(x) for x in Ls])
    sym = {1: A, 0: B}
    word = lambda st: "".join(sym[s][i] for s, i, g in st)  # noqa: E731
    got = [word(S[1]), word(S[0]), [word(x) for x in Ls]]
    want = [b["final"].get(1, ""), b["final"].get(0, ""), [x for x in b["prods"] if x]]
    if got != want:
        return dict(sig=sig, path=None, why="replay differs")
    path, _ = textual(rows, {1: len(A), 0: len(B)})
    return dict(sig=sig, path=path, why="")


def job(arg):
    A, B, ini = arg
    try:
        return arg, code_path(A, B, ini)
    except Exception as ex:
        return arg, dict(sig="error", path=None, why=type(ex).__name__)


def key_of(path):
    return json.dumps(path)


if __name__ == "__main__":
    PER = int(sys.argv[1]) if len(sys.argv) > 1 else 25
    out = dict(designs=[], code={}, ambiguity={})
    md = ["# ZPA Step 6: textual SStr paths of all SStr diagram cases (exploratory)", ""]
    for key in CASES:
        d = design_paths(key)
        out["designs"].append(d)
        md += [f"## {d['use']}  ({d['source']}{'; key ' + key if key != d['use'].split('(')[0] else ''})", ""]
        for alt in (1, 2):
            md.append(f"Alternative {alt}:")
            md.append("```")
            md += [row_text(r, alt) for r in d["sstr"]]
            md.append("  overall: " + overall(d["sstr"], alt))
            md.append("```")
        if d["action"] != d["sstr"]:
            md.append("Action path (continuing copies as one row), alternative 2:")
            md.append("```")
            md += [row_text(r, 2) for r in d["action"]]
            md.append("```")
        md.append("")
    # design-level ambiguity
    for what in ("final", "overall", "action"):
        grp = defaultdict(list)
        for d in out["designs"]:
            p = d["action"]
            k = key_of(p[-1] if what == "final" else [p[0], p[-1]] if what == "overall" else p)
            grp[k].append(d["key"])
        out["ambiguity"][f"design_{what}"] = [v for v in grp.values()]
        print(f"design level, {what}: {len(out['designs'])} cases -> {len(grp)} distinct; shared:",
              [v for v in grp.values() if len(v) > 1], flush=True)
    # code level
    rnd = random.Random(1)
    for fd in ("orig", "sr4", "pi1", "P16", "S16", "padsr4"):
        seq = {(r["run"], r["id"]): r["seq"] for r in csv.DictReader(
            open(os.path.join(HERE, "data", "zpa5", f"{fd}_species.tsv")), delimiter="\t")}
        w = defaultdict(int)
        for r in csv.DictReader(open(os.path.join(HERE, "data", "zpa5", f"{fd}_triplesig.tsv")), delimiter="\t"):
            w[r["signature"]] += int(r["n"])
        by = defaultdict(set)
        for r in csv.DictReader(open(os.path.join(HERE, "data", "zpa5", f"{fd}_pairsig.tsv")), delimiter="\t"):
            if r["initiator"] in ("A", "B"):
                by[r["signature"]].add((seq[(r["run"], r["side1"])], seq[(r["run"], r["side0"])], r["initiator"]))
        todo = []
        for sg, ps in sorted(by.items()):
            ps = sorted(ps)
            rnd.shuffle(ps)
            todo += ps[:PER]
        with Pool(11) as pool:
            res = dict(pool.imap_unordered(job, todo, chunksize=4))
        rec = [dict(sig=r["sig"], fam=G.family(r["sig"]), final=key_of(r["path"][-1]), full=key_of(r["path"]),
                    overall=key_of([r["path"][0], r["path"][-1]]),
                    wt=w.get(r["sig"], 0)) for r in res.values() if r and r["path"] is not None]
        bad = Counter(r["why"] for r in res.values() if r and r["path"] is None)
        # weight each sampled reaction by its signature's in vivo product share / its number of samples
        ns = Counter(r["sig"] for r in rec)
        for r in rec:
            r["wt"] = r["wt"] / ns[r["sig"]]
        tot = sum(r["wt"] for r in rec)
        amb = {}
        for what in ("final", "overall", "full"):
            sigs, fams, wts = defaultdict(set), defaultdict(set), defaultdict(float)
            for r in rec:
                sigs[r[what]].add(r["sig"]); fams[r[what]].add(r["fam"]); wts[r[what]] += r["wt"]
            named = lambda fs: {f for f in fs if f not in ("other", "ambiguous", "unmatched")}  # noqa: E731
            fw, sw = defaultdict(lambda: defaultdict(float)), defaultdict(lambda: defaultdict(float))
            for r in rec:
                fw[r[what]][r["fam"]] += r["wt"]; sw[r[what]][r["sig"]] += r["wt"]
            amb[what] = dict(
                forms=len(sigs),
                mixed_fam=1 - sum(max(v.values()) for v in fw.values()) / tot,   # mass not in its form's main family
                mixed_sig=1 - sum(max(v.values()) for v in sw.values()) / tot,
                multi_sig_forms=sum(len(v) > 1 for v in sigs.values()),
                multi_fam_forms=sum(len(named(v)) > 1 for v in fams.values()),
                max_sigs=max(len(v) for v in sigs.values()),
                wt_multi_sig=sum(wts[k] for k in sigs if len(sigs[k]) > 1) / tot,
                wt_multi_fam=sum(wts[k] for k in fams if len(named(fams[k])) > 1) / tot,
                examples=[dict(sigs=sorted(sigs[k]), fams=sorted(fams[k]), wt=wts[k] / tot, form=k) for k in
                          sorted((k for k in fams if len(named(fams[k])) > 1), key=lambda k: -wts[k])[:6]],
                sig_examples=[dict(sigs=sorted(sigs[k]), fams=sorted(fams[k]), wt=wts[k] / tot, form=k) for k in
                              sorted((k for k in sigs if len(sigs[k]) > 1), key=lambda k: -wts[k])[:6]])
        split = defaultdict(set)
        for r in rec:
            split[r["sig"]].add(r["final"])
        amb["sig_to_final_forms"] = dict(sigs=len(split), multi=sum(len(v) > 1 for v in split.values()),
                                         max=max(len(v) for v in split.values()))
        amb["sampled"] = len(todo); amb["used"] = len(rec); amb["failed"] = dict(bad)
        out["code"][fd] = amb
        print(fd, json.dumps({k: (v if k not in ("final", "overall", "full") else
                              {x: y for x, y in v.items() if "examples" not in x})
                              for k, v in amb.items()}), flush=True)
    json.dump(out, open(os.path.join(HERE, "data", "zpa6_textual.json"), "w"), indent=1)
    open(os.path.join(HERE, "data", "zpa6_paths.md"), "w", encoding="utf-8").write("\n".join(md) + "\n")
    print("done")
