"""Page 4: Survivors. Late-window (1.5–2M) measures of the worlds alive at 2M, per founder and I–R level,
from each founder's v3 analysis (alive_worlds.tsv.gz, net/track.worlds.tsv.gz) and the confirmatory worlds.tsv.

Founders: orig = batch 1 (t2/b1v3), the others batch 2 (t2b2/<name>). Scope = each founder's analysed conditions
(T1-viable plus the conditions added after checking: pi1 36 = 28 + 8 (18 Dec), P16 30 = 26 + 4 and
S16 34 = 28 + 6 (20 Dec)).
"""
import collections
import csv
import gzip
import html
import os
import statistics

ARMS = [("orig", "t2/b1v3"), ("P16", "t2b2/P16"), ("S16", "t2b2/S16"), ("sr4", "t2b2/sr4"),
        ("sr4pad", "t2b2/padsr4"), ("pi1", "t2b2/pi1")]
CLASSES = [("self", "self"), ("parasitic_xfam", "parasitic, cross-family"), ("parasitic_same", "parasitic, same-family"),
           ("mutual_all", "mutual (incl. hypercycle)"), ("hypercycle", "hypercycle"), ("nonrep", "non-replicating")]
LATE_W = range(15, 20)  # windows 15-19: the last 10k steps of each 100k window from 1.5M to 2M
REGIMES = ["replicator", "network", "other"]
# t2_analysis.py calls the third regime "collapsed"; shown here as "other" (neither rule met): the world is alive at 2M
REGIME_NAME = {"collapsed": "other"}
REGIME_LABEL = {"replicator": "replicator", "network": "network", "other": "other (neither rule met)"}


def fnum(v):
    return None if v in ("", None) else float(v)


def late(r, cl):
    v = [fnum(r[f"{cl}_w{w}"]) for w in LATE_W]
    v = [x for x in v if x is not None]
    return statistics.mean(v) if v else None


def quant(xs):
    """n, p10, q1, median, q3, p90 (linear interpolation), mean"""
    xs = sorted(x for x in xs if x is not None)
    if not xs:
        return None

    def q(p):
        k = (len(xs) - 1) * p
        lo = int(k)
        hi = min(lo + 1, len(xs) - 1)
        return xs[lo] + (xs[hi] - xs[lo]) * (k - lo)
    return {"n": len(xs), "p10": q(0.1), "q1": q(0.25), "med": q(0.5), "q3": q(0.75), "p90": q(0.9),
            "mean": statistics.mean(xs)}


def load_arm(B, fk, rel):
    base = os.path.join(B.TANGO, rel)
    onset = {}
    with gzip.open(os.path.join(base, "net", "track.worlds.tsv.gz"), "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            onset[r["label"].split(":")[-1]] = r["onset"]
    rows = []
    with gzip.open(os.path.join(base, "alive_worlds.tsv.gz"), "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            w = {"f": fk, "world": r["world"], "c": r["cond"], "l": r["layout"], "lv": r["irrel"],
                 "dup": r["dup"]}
            for k, _ in CLASSES:
                w[k] = late(r, k)
            for k in ("selfcopy_share", "cross_share", "exact_share", "fam_recip_fam", "fam_scc_fam",
                      "fam_cross_exact", "family_cycle", "fam_families", "recip_pairs_sp"):
                w[k] = fnum(r[k])
            w["regime"], w["regime_v2"] = (REGIME_NAME.get(r[k], r[k]) for k in ("regime", "regime_v2"))
            w["onset"] = int(onset[r["world"]]) if onset.get(r["world"]) else None
            rows.append(w)
    return rows


def build(B):
    IRM = B.irmaps()
    worlds = []
    for fk, rel in ARMS:
        rows = load_arm(B, fk, rel)
        for w in rows:  # the analysis's level must be the founder's in-vitro level
            assert IRM[fk][w["c"]] == w["lv"], (fk, w["world"], w["lv"])
        worlds.extend(rows)

    # ---- aggregates per founder x level x layout option ("both", W1, W3)
    groups = []
    for f in B.MAIN:
        for lv in B.LEVELS:
            for lay in ("both", "W1", "W3"):
                ws = [w for w in worlds if w["f"] == f["key"] and w["lv"] == lv and (lay == "both" or w["l"] == lay)]
                if not ws:
                    continue
                g = {"f": f["key"], "lv": lv, "lay": lay, "n": len(ws),
                     "conds": len({w["c"] for w in ws})}
                for k, _ in CLASSES:
                    g[k] = quant(w[k] for w in ws)
                for k in ("selfcopy_share", "cross_share", "fam_cross_exact"):
                    g[k] = quant(w[k] for w in ws)
                g["recip1"] = sum(1 for w in ws if (w["fam_recip_fam"] or 0) >= 1)
                g["cycle"] = sum(1 for w in ws if (w["family_cycle"] or 0) >= 1)
                g["onset"] = sum(1 for w in ws if w["onset"] is not None)
                g["onset_med"] = statistics.median([w["onset"] for w in ws if w["onset"] is not None]) \
                    if g["onset"] else None
                g["reg"] = dict(collections.Counter(w["regime"] for w in ws))
                g["reg2"] = dict(collections.Counter(w["regime_v2"] for w in ws))
                groups.append(g)

    # ---- confirmatory survivors: measured (exec.tsv) self and hypercycle shares, late parasitic share
    conf = []
    with open(os.path.join(B.TANGO, "t2c", "results", "worlds.tsv")) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["alive"] != "1":
                continue
            conf.append({"f": r["founder"], "world": r["world"], "c": r["cond"], "l": r["layout"],
                         "lv": IRM[r["founder"]][r["cond"]], "par": fnum(r["parasitic"]),
                         "self": fnum(r["m_self"]), "hyper": fnum(r["m_hyper"]),
                         "m_n": int(r["m_n"]) if r["m_n"] else 0})

    # ---- CSV downloads
    hdr = ["founder", "world", "condition", "layout", "IR_level", "duplicate_of"] + \
        [f"late_{k}" for k, _ in CLASSES] + \
        ["selfcopy_share", "cross_share", "exact_share", "families", "reciprocal_family_pairs",
         "largest_family_cycle", "family_cycle", "cross_family_exact_copies", "regime", "regime_v2_no_cycle",
         "two_family_onset_step"]

    def r4(x):
        return "" if x is None else (f"{x:.4f}" if isinstance(x, float) else x)
    B.write_csv("survivors_worlds.csv", hdr, [
        [B.FLABEL[w["f"]], w["world"], w["c"], B.LAYOUT_LABEL[w["l"]], w["lv"], w["dup"]] +
        [r4(w[k]) for k, _ in CLASSES] +
        [r4(w[k]) for k in ("selfcopy_share", "cross_share", "exact_share", "fam_families", "fam_recip_fam",
                            "fam_scc_fam", "family_cycle", "fam_cross_exact")] +
        [w["regime"], w["regime_v2"], w["onset"] or ""] for w in worlds])
    gh = ["founder", "IR_level", "layout", "worlds_alive", "conditions"]
    for k, _ in CLASSES:
        gh += [f"late_{k}_median", f"late_{k}_q1", f"late_{k}_q3"]
    gh += ["selfcopy_share_median", "cross_family_exact_median", "worlds_with_reciprocal_family_pair",
           "worlds_with_family_cycle", "worlds_with_two_family_onset"] + [f"regime_{x}" for x in REGIMES] + \
        [f"regime_v2_{x}" for x in REGIMES]
    grows = []
    for g in groups:
        row = [B.FLABEL[g["f"]], g["lv"], "both" if g["lay"] == "both" else B.LAYOUT_LABEL[g["lay"]], g["n"], g["conds"]]
        for k, _ in CLASSES:
            q = g[k]
            row += [r4(q["med"]), r4(q["q1"]), r4(q["q3"])] if q else ["", "", ""]
        row += [r4(g["selfcopy_share"]["med"]) if g["selfcopy_share"] else "",
                r4(g["fam_cross_exact"]["med"]) if g["fam_cross_exact"] else "",
                g["recip1"], g["cycle"], g["onset"]] + [g["reg"].get(x, 0) for x in REGIMES] + \
            [g["reg2"].get(x, 0) for x in REGIMES]
        grows.append(row)
    B.write_csv("survivors_groups.csv", gh, grows)
    B.write_csv("survivors_confirmatory.csv",
                ["founder", "world", "condition", "layout", "IR_level", "late_parasitic_share",
                 "measured_self_share", "measured_hypercycle_share", "measured_copies"],
                [[B.FLABEL[c["f"]], c["world"], c["c"], B.LAYOUT_LABEL[c["l"]], c["lv"], r4(c["par"]),
                  r4(c["self"]), r4(c["hyper"]), c["m_n"]] for c in conf])

    n_by = collections.Counter(w["f"] for w in worlds)
    meta = {"founders": [{"k": f["key"], "label": f["label"]} for f in B.MAIN],
            "layouts": [{"k": k, "label": v} for k, v in B.LAYOUTS], "levels": B.LEVELS,
            "classes": [{"k": k, "label": t} for k, t in CLASSES], "regimes": REGIMES, "regimeLabel": REGIME_LABEL}
    counts = ", ".join(f"{B.FLABEL[f['key']]} {n_by[f['key']]:,}" for f in B.MAIN)
    with open(os.path.join(B.TANGO, "cards", "parasitism", "dynamics_late.tsv")) as f:
        mech = list(csv.DictReader(f, delimiter="\t"))
    assert len(mech) == 12, len(mech)
    mcols = ["machinery", "catalytic", "par_mixed"]
    def f3(v):
        v = float(v)
        return "0" if v == 0 else f"{v:.3f}"
    mechrows = "".join(
        f'<tr><td>{B.FLABEL.get(m["founder"], m["founder"])}</td><td><code>{m["cond"]}</code></td>'
        f'<td>{m["world"].split("_", 1)[1].replace("WORLD1_", "")}</td>'
        f'<td class="num">{sum(float(m[c]) for c in mcols):.3f}</td>'
        + "".join(f'<td class="num">{f3(m[c])}</td>' for c in mcols)
        + f'<td class="num">{f3(m["para1_of_parasitic"])}</td><td class="num">{f3(m["para2_of_parasitic"])}</td></tr>'
        for m in mech)
    B.write_csv("survivors_parasitic_mechanism.csv",
                ["founder", "condition", "world", "parasitic", "machinery", "catalytic", "mixed", "para1_of_parasitic",
                 "para2_of_parasitic", "share_of"],
                [[m["founder"], m["cond"], m["world"], f"{sum(float(m[c]) for c in mcols):.3f}", m["machinery"],
                  m["catalytic"], m["par_mixed"], m["para1_of_parasitic"], m["para2_of_parasitic"],
                  "exact copies 1.5M-2M (para columns: of parasitic copies)"] for m in mech])

    body = f"""
<h2>Survivors</h2>
<p class="lede">Worlds alive at 2M, in each founder's analysed conditions (T1-viable), grouped by founder and the <b>founder's
in-vitro I–R level</b> of the world's condition (measured on the founder molecule; the strand use of the evolved population,
measured from executed reactions, can differ: page 7). Late window: 1.5M–2M. Alive worlds analysed: {counts}.</p>

<div class="controls" id="p4-controls"></div>

<section class="card">
<h3>Reaction classes of productive reactions, late window</h3>
{B.scope("Exploratory", "Batches 1–2", "Each founder’s analysed conditions (T1-viable + added after checking: pi1 8, P16 4, S16 6)", "Survivors only", "1.5M–2M steps")}
<p class="note">Each observed (active, passive) species pair that released a product is reacted in vitro under the world's
condition and classed by the 2021 definitions (self, parasitic, mutual, hypercycle, other-replicating, non-replicating;
page 8). Shares are of classified products in the last 10k steps of each 100k window from 1.5M to 2M, averaged over
those 5 windows per world (windows with under 50% of products classified are left out). Parasitic reactions are split
by the edit distance between the two species: cross-family above 0.25, same-family at or below. Cell: the median over
worlds; hover for quartiles.</p>
<div class="chart" id="p4-classes"></div>
<p class="note">Row labels give the number of survivors. A cell's median uses only the survivors with a value for that window set (at least one late window with 50% of products classified); hover a cell for “worlds with a value / survivors”. The same holds for the box charts below.</p>
<div id="p4-classes-legend"></div>
<div id="p4-classes-table"></div>
</section>

<section class="card" id="par-family">
<h3>Parasitic share by family</h3>
{B.scope("Exploratory", "Batches 1–2", "Each founder’s analysed conditions (T1-viable + added after checking: pi1 8, P16 4, S16 6)", "Survivors only", "1.5M–2M steps")}
<p class="note">Per-world late parasitic share, cross-family and same-family. Box: quartiles; whiskers: 10th–90th
percentile; tick: median. This split is by <b>family</b> (edit distance between the pair), not by <b>mechanism</b>; for whose
code made the copy, see below.</p>
<div class="chart" id="p4-par"></div>
<div id="p4-par-table"></div>

<h4 style="margin:18px 0 4px" id="par-mechanism">Parasitic copies by mechanism: machinery vs catalytic</h4>
{B.scope("Exploratory", "Confirmatory runs", "12 runs: the first WORLD1 125×100 survivor per founder × condition (no tests)", "1.5M–2M steps")}
<p class="note"><b>Machinery</b> parasitism: the parasite P is copied by its partner R's code. <b>Catalytic</b> self-copying:
P copies itself with its own code, and R is a bound partner (possibly also read). Both keep the 2021 parasite test and add whose code ran, measured from
exec.tsv (<a href="card.html">property card</a>, section 1.2; page 8). The batch 1–2 classifier above records neither the
executor nor the 2021 branch per world, so this split exists only for these 12 confirmatory runs. Shares are of <b>exact
copies</b> (not of classified products, as above). The last two columns give the 2021 branch: <b>para1</b>, the copied P is
string1 (the active); <b>para2</b>, string2 (the passive). The branch matches the mechanism only when the active's code
runs (card section 1.3): in sr4 <code>I0R1W2F2</code>, where I starts on the partner, para1 is machinery.</p>
<div class="tablewrap"><table class="data">
<thead><tr><th>founder</th><th>condition</th><th>world</th><th class="num">parasitic</th><th class="num">machinery</th>
<th class="num">catalytic</th><th class="num">mixed</th><th class="num">para1 of parasitic</th><th class="num">para2 of parasitic</th></tr></thead>
<tbody>{mechrows}</tbody></table></div>
<p class="note">Parasitic = machinery + catalytic + mixed (the copy instructions ran on both strands, or none ran). The rest of the exact copies are
mutual, self-pair, not reproduced in vitro, or untested pairs (card section 3; <a href="observations.html#card">page 7</a>).
Download: <a href="downloads/survivors_parasitic_mechanism.csv">survivors_parasitic_mechanism.csv</a>.</p>
</section>

<section class="card">
<h3>Same-species copying</h3>
{B.scope("Exploratory", "Batches 1–2", "Each founder’s analysed conditions (T1-viable + added after checking: pi1 8, P16 4, S16 6)", "Survivors only", "1.5M–2M steps")}
<p class="note">Same-species copying = the copier is the same species as the copy, whichever strand the template was read from
(not the same as strand use, page 7, or the founder's I–R level). <b>Batches 1–2</b> (copies.tsv): of the placed copies of abundant species (≥ 1% and ≥ 20 molecules) in the late
window, the share whose copier is the same species. The copier is inferred: the passive under I0, otherwise the active
(a toggleable I is credited to the active). For P16 other/act, whose actives often carry <code>^A</code>, this was checked on the 13 confirmatory P16 <code>I2R0W2F2</code> survivors with exec.tsv: the rule matched the measured executor for 0.957 of exact copies (<code>^A</code> is executed but toggled back before copying), but in 2 of the 13 worlds I copied from the partner's strand (0.44 and 0.24 of copies), where the rule gives 0 same-species copying against 0.44 and 0.24 measured, and a family cycle the measured executors do not; other P16 R0 conditions are unchecked (<a href="open.html">page 9</a>). <b>Confirmatory runs</b> (exec.tsv): the measured self share, the copier being the
molecule on I's strand at the copy (three 10k windows ending 1.5M, 1.75M, 2M, exact copies of abundant species).</p>
<div class="chart" id="p4-self"></div>
<div id="p4-self-table"></div>
<h4 style="margin:16px 0 4px">Confirmatory survivors, measured from exec.tsv</h4>
{B.scope("Exploratory", "Confirmatory runs", "12 confirmatory conditions", "Survivors with a value (see counts)", "Three 10k windows ending 1.5M, 1.75M, 2M; parasitic: windows 15–19")}
<p class="note" id="p4-conf-counts"></p>
<div class="controls" id="p4-conf-controls"></div>
<div class="chart" id="p4-conf"></div>
<div id="p4-conf-table"></div>
</section>

<section class="card">
<h3>Reciprocal copying</h3>
{B.scope("Exploratory", "Batches 1–2", "Each founder’s analysed conditions (T1-viable + added after checking: pi1 8, P16 4, S16 6)", "Survivors only", "Time points 1.5M, 1.75M, 2M")}
<p class="note">Copy networks between families (net_family.py: families by single linkage at edit distance 0.25; exact copies
only; an edge needs ≥ 5% of the exact copies of a family's abundant species; median over the single time points 1.5M,
1.75M, 2M). A <b>reciprocal family pair</b> is two families with edges both ways; a <b>family cycle</b> is a strongly
connected set of ≥ 2 families with ≥ 1 reciprocal pair. <b>Cross-family exact copies</b>: the share of exact copies made by
an abundant species of another family. Measured hypercycle share (confirmatory) is in the chart above (toggle).</p>
<div class="chart" id="p4-recip"></div>
<div class="chart" id="p4-xfam" style="margin-top:12px"></div>
<div id="p4-recip-table"></div>
</section>

<section class="card">
<h3>Regimes and networks</h3>
{B.scope("Exploratory", "Batches 1–2", "Each founder’s analysed conditions (T1-viable + added after checking: pi1 8, P16 4, S16 6)", "Survivors only", "1.5M–2M steps; onset over the whole run")}
<p class="note">Regime per world (late window): <b>replicator</b> if ≥ 50% of the late abundant molecules belong to species
that copy themselves by T1's rule; else <b>network</b> if the exact-copy share of births ≥ 0.5, ≥ 50% of copies of abundant
species are made by an abundant species of another family, and the family graph has a cycle; else <b>other (neither rule met)</b>.
“Other” worlds are alive at 2M; the label says only that neither rule is met, not that the world is declining (the analysis
output calls it “collapsed”). The replicator rule uses T1's self-copy test, which misses replication that needs a helper
(e.g. pi1, page 7).
The “no cycle required” rule is the earlier (v2) rule. <b>Two-family onset</b> (net_track.py, 50k bins over the whole run):
the first of 4 consecutive two-family bins, a two-family bin being one where the top two families hold ≥ 50% of abundant
molecules, ≥ 50% of the bin's copies of abundant species are made by another family, and the bin's family graph has a
cycle. Copiers in batches 1–2 are inferred as above.</p>
<div class="controls" id="p4-reg-controls"></div>
<div class="chart" id="p4-reg"></div>
<div id="p4-reg-legend"></div>
<div id="p4-reg-table"></div>
</section>

<section class="card">
<h3>Downloads</h3>
<p class="dl"><a href="downloads/survivors_worlds.csv">survivors_worlds.csv</a> (every analysed surviving world)
<a href="downloads/survivors_groups.csv">survivors_groups.csv</a> (the group summaries above)
<a href="downloads/survivors_confirmatory.csv">survivors_confirmatory.csv</a></p>
<p class="note">Sources: <code>t2/b1v3</code> and <code>t2b2/&lt;name&gt;</code>: <code>alive_worlds.tsv.gz</code>, <code>net/track.worlds.tsv.gz</code>
(t2_analysis.py v3, net_track.py); <code>t2c/results/worlds.tsv</code>. Duplicate worlds (byte-identical to the matched
world of another condition) are counted, as in the analysis; the CSV flags them.</p>
</section>
"""
    with open(os.path.join(B.HERE, "assets", "p4.js")) as f:
        script = f.read()
    B.page("survivors.html", "Survivors", body, {"p4groups": groups, "p4conf": conf, "p4meta": meta}, script)
