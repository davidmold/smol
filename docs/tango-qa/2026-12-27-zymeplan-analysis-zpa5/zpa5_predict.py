#!/usr/bin/env python3
"""ZPA Step 5 (Susan Stepney, 27 Dec 2026; exploratory). Early predictors of extinction in the orig founder's 40
POINTERS 2222 runs (t2b1), from data/zpa5/orig_{series,bins,runs,events}.tsv (zpa5_aida.py) and, if present,
data/zpa5/orig_triplesig.tsv (zpa5_classify.py: products by in vitro design signature).

For a checkpoint T, only the runs still alive at T are used; outcome = extinct by 2M or not. Features, measured over
the 50k steps before T (series: mean of the samples in (T-50k, T]; products: the 50k bin ending at T; product features only at T a multiple of 50k):
  N, bound fraction, richness, Shannon diversity, dominant share, CV of N over (T-100k, T]
  products per molecule; shares of products: copies (eqA + eqB), eqA, self-reactions, mutant (mutA + mutB),
  fragments (subA + subB), others (AA BB AB BA supA supB other); products per distinct pair
  die-offs so far
  with signatures: shares of products by design family (copyoff, regrow, shed, retail, copyoffpart, other designs,
  unmatched)
For each feature: AUC (probability that a random survivor's value exceeds a random doomed run's; 0.5 = no
information) and the two-sided Mann-Whitney p (exact), with no correction for the many features and checkpoints:
these are exploratory. Threshold rules that make no error on one side:
  necessary for survival   every survivor has feature >= c (or <= c): doomed runs outside are certainly doomed
  sufficient for survival  every run with feature >= c (or <= c) survives
Writes data/zpa5_predict.json.   Usage: zpa5_predict.py   (ends with "done")
"""
import json, os
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "data", "zpa5")
TS = [20000, 40000, 50000, 100000, 200000, 300000, 500000]
FAM = {"copyoff": "copyoff", "copyoffpart": "copyoffpart", "regrow": "regrow", "regrow-onto": "regrow",
       "regrow-from": "regrow", "regrow-over": "regrow", "regrow-over-onto": "regrow", "regrow-all": "regrow",
       "shed": "shed", "shedall": "shed", "shedpart": "shed", "shedover": "shed", "retail": "retail",
       "retailpart": "retail", "retail2": "retail", "retailpart2": "retail", "graft": "other design",
       "pinch": "other design", "spit2": "other design", "donateshed": "other design", "inert": "inert"}


def family_of(sig, table):
    if sig in ("unmatched", "no reaction"):
        return "unmatched"
    fams = set()
    for s in sig.split(" | "):
        ds = table.get(s)
        fams.add(FAM.get(ds[0], "other design") if ds else "new signature")
    return fams.pop() if len(fams) == 1 else "ambiguous"


def features(fd="orig"):
    se = pd.read_csv(os.path.join(D, f"{fd}_series.tsv"), sep="\t", dtype={"dominant": str})
    bi = pd.read_csv(os.path.join(D, f"{fd}_bins.tsv"), sep="\t")
    ru = pd.read_csv(os.path.join(D, f"{fd}_runs.tsv"), sep="\t")
    ev = pd.read_csv(os.path.join(D, f"{fd}_events.tsv"), sep="\t")
    ext = {r.run: (int(r.extinct) if not pd.isna(r.extinct) else None) for r in ru.itertuples()}
    fam = None
    ts_path = os.path.join(D, f"{fd}_triplesig.tsv")
    if os.path.exists(ts_path):
        import zpa5_signature as G
        tsg = pd.read_csv(ts_path, sep="\t", dtype=str, keep_default_na=False)
        tsg["fam"] = [G.family(s) for s in tsg.signature]
        tri = pd.read_csv(os.path.join(D, f"{fd}_triples.tsv"), sep="\t", dtype=str)
        tri = tri.merge(tsg[["run", "side1", "side0", "product", "fam"]], on=["run", "side1", "side0", "product"],
                        how="left").fillna({"fam": "below NMIN"})
        fam = {}
        for r in tri.itertuples():
            a = fam.setdefault(r.run, {}).setdefault(r.fam, np.zeros(40))
            for kv in str(r.bins).split(","):
                if kv:
                    i, v = kv.split(":")
                    a[int(i)] += int(v)
    rows = []
    for T in TS:
        b = T // 50000 - 1
        for run, e in ext.items():
            if e is not None and e <= T:
                continue
            s = se[(se.run == run) & (se.t > T - 50000) & (se.t <= T)]
            s2 = se[(se.run == run) & (se.t > T - 100000) & (se.t <= T)]
            x = bi[(bi.run == run) & (bi.bin == max(b, 0))].iloc[0]
            p = max(x.products, 1)
            prod_ok = T % 50000 == 0                # a product bin must end at T (no later data)
            f = dict(T=T, run=run, doomed=e is not None, ext=e,
                     N=s.N.mean(), bound=(s.nbound / s.N.clip(lower=1)).mean(), richness=s.richness.mean(),
                     shannon=s.shannon.mean(), dominant_share=s.share.mean(), cv_N=s2.N.std() / max(s2.N.mean(), 1),
                     dieoffs=int(((ev.run == run) & (ev.kind == "die-off") & (ev.t <= T)).sum()))
            if prod_ok:
                f.update(prod_per_mol=x.products / max(s.N.mean(), 1), copies=(x.eqA + x.eqB) / p, eqA=x.eqA / p,
                     self=x.self / p, mutant=(x.mutA + x.mutB) / p, fragments=(x.subA + x.subB) / p,
                     others=(x.AA + x.BB + x.AB + x.BA + x.supA + x.supB + x.other) / p,
                     prod_per_pair=x.products / max(x.pairs, 1),
                     dieoffs=int(((ev.run == run) & (ev.kind == "die-off") & (ev.t <= T)).sum()))
            if fam is not None and run in fam and prod_ok:
                fr = {k: v[b] for k, v in fam[run].items()}
                tot = max(sum(fr.values()), 1)
                for k in ("copyoff", "regrow", "retail", "release A", "release B", "selfcopy", "shed",
                          "unmatched"):
                    f["fam_" + k] = fr.get(k, 0) / tot
            rows.append(f)
    return pd.DataFrame(rows)


def rules(v, y):
    """Zero-error threshold rules. v: values, y: True = doomed. Returns the best of each kind."""
    surv, doom = v[~y], v[y]
    out = {}
    if len(surv) and len(doom):
        lo, hi = surv.min(), surv.max()
        out["necessary"] = max(((">=", lo, int((doom < lo).sum())), ("<=", hi, int((doom > hi).sum()))),
                               key=lambda t: t[2])
        dlo, dhi = doom.min(), doom.max()
        out["sufficient"] = max(((">", dhi, int((surv > dhi).sum())), ("<", dlo, int((surv < dlo).sum()))),
                                key=lambda t: t[2])
    return out


if __name__ == "__main__":
    F = features()
    feats = [c for c in F.columns if c not in ("T", "run", "doomed", "ext")]
    res = []
    for T in TS:
        d = F[F["T"] == T]
        y = d.doomed.values
        line = dict(T=T, alive=len(d), doomed=int(y.sum()), feats={})
        for c in feats:
            if c not in d:
                continue
            v = d[c].values.astype(float)
            if np.isnan(v).any() or y.sum() == 0 or (~y).sum() == 0:
                continue
            u = mannwhitneyu(v[~y], v[y], alternative="two-sided", method="exact")
            auc = u.statistic / ((~y).sum() * y.sum())
            line["feats"][c] = dict(auc=round(float(auc), 3), p=float(u.pvalue),
                                    surv_median=float(np.median(v[~y])), doom_median=float(np.median(v[y])),
                                    rules={k: (r[0], float(r[1]), r[2]) for k, r in rules(v, y).items()})
        res.append(line)
        best = sorted(line["feats"].items(), key=lambda kv: -abs(kv[1]["auc"] - 0.5))[:8]
        print(f"T={T}: alive {line['alive']}, doomed {line['doomed']}")
        for c, q in best:
            r = q["rules"]
            print(f"   {c:18s} AUC {q['auc']:.2f} p {q['p']:.3g}  surv {q['surv_median']:.3g} doom {q['doom_median']:.3g}"
                  f" | necessary {r['necessary'][0]}{r['necessary'][1]:.3g} excludes {r['necessary'][2]}/{line['doomed']}"
                  f" doomed | sufficient {r['sufficient'][0]}{r['sufficient'][1]:.3g} covers {r['sufficient'][2]}/"
                  f"{line['alive'] - line['doomed']} survivors")
    F.to_csv(os.path.join(HERE, "data", "zpa5_features.tsv"), sep="\t", index=False)
    json.dump(res, open(os.path.join(HERE, "data", "zpa5_predict.json"), "w"), indent=1)
    print("done")
