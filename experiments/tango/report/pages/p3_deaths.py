"""Page 3, Deaths: extinction timing per founder and by condition, the boom analysis per founder, the orig first-pass check.

Sources (all read-only):
- data/world_fates.tsv (extinction step of every world; batches 1-2 and the confirmatory runs)
- each founder's analysis report.txt, "Boom control" section (t2/b1v3 for orig batch 1, t2b2/<name>)
- each founder's boom_trajectories_first.png (copied to img/p3/)
- rmix/death/summary_out.txt and README.md (orig I2R2W2F2 confirmatory worlds)
"""
import collections
import html
import math
import os
import re
import shutil

# T1-non-viable conditions whose arena survivors were confirmed as replicating (t2b2/nv_P16S16, 20 Dec; not in the
# analysed sets). In P16 I0R0W0F2 and S16 I0R2W0F2 the worlds are carried by a screen-passing ^ point mutant.
NV_CONFIRMED = {"P16": ["I0R0W0F2", "I0R0W2F2", "I0R2W0F0", "I0R2W2F0"],
                "S16": ["I0R0W1F2", "I0R0W2F2", "I0R1W2F2", "I0R2W0F2", "I0R2W1F2", "I0R2W2F2"]}
NV_MUTANT = {("P16", "I0R0W0F2"), ("S16", "I0R2W0F2")}

ARMS = [  # founder key, label, analysis dir (relative to experiments/tango), pending note
    ("orig", "orig", "t2/b1v3", None),
    ("P16", "P16", "t2b2/P16", None),
    ("S16", "S16", "t2b2/S16", None),
    ("sr4", "sr4", "t2b2/sr4", None),
    ("sr4pad", "sr4pad", "t2b2/padsr4", None),
    ("pi1", "pi1", "t2b2/pi1", ""),
]
MEASURES = [("rose_parasitic", "parasitic"), ("rose_parasitic_xfam", "parasitic, cross-family"),
            ("rose_noncopier", "non-copier")]
ROWNAMES = ["fatal", "survived, all", "survived, surviving worlds", "survived, extinct worlds",
            "fatal, world's first boom", "survived, world's first boom"]


def esc(s):
    return html.escape(str(s))


# ------------------------------------------------------------------ boom sections
def parse_boom(path):
    txt = open(path).read()
    scope = txt.splitlines()[0]
    i = txt.index("=== Boom control")
    sec = txt[i:]
    j = sec.find("\n===", 5)
    sec = sec if j < 0 else sec[:j]
    lines = sec.splitlines()
    out = {"scope": scope, "definition": lines[1], "rows": [], "cmh": {}, "strata": {}}
    for ln in lines:
        if ln.startswith("excluded booms:"):
            out["excluded"] = dict((k, int(v)) for k, v in re.findall(r"'(\w+)': (\d+)", ln))
        elif ln.startswith("extinct worlds without a fatal boom:"):
            out["nofatal"] = ln.split(":", 1)[1].strip()
        elif ln.startswith("first booms, parasitic share rose by the peak:"):
            out["fisher"] = ln
        elif ln.startswith("peak-size strata"):
            out["pbins"] = re.findall(r"'([^']+)'", ln.split("):", 1)[1])
    for name in ROWNAMES:
        for ln in lines:
            if ln.startswith(name + " ") and "|" in ln:
                left, mid, right = [x.strip() for x in ln.split("|")]
                n, w, p = left[len(name):].split()
                rose = mid.split()
                ch = right.split()
                out["rows"].append({"name": name, "n": int(n), "worlds": int(w), "pmed": int(p),
                                    "rose": rose, "change": ch})
                break
    assert len(out["rows"]) == 6, path
    # CMH blocks: "first booms (one per world)" then "all booms"
    blocks = re.split(r"\nStratified by condition x peak quartile \(", sec)
    for b in blocks[1:]:
        kind = "first" if b.startswith("first booms") else "all"
        res = {}
        for key, _lab in MEASURES:
            m = re.search(rf"  {key}: (\d+) informative strata; within them fatal (\d+)/(\d+) vs survived (\d+)/(\d+); "
                          rf"MH odds ratio (\S+), p (\S+)", b)
            res[key] = m.groups()
        out["cmh"][kind] = res
        st = []
        for m in re.finditer(r"^    (I\dR\dW\dF\d) (\[[^)]*\))\s+(\d+)/(\d+)\s+\|\s+(\d+)/(\d+)", b, re.M):
            st.append(m.groups())
        out["strata"][kind] = st
    assert set(out["cmh"]) == {"first", "all"}, path
    m = re.match(r"worlds in scope: (\d+) \((\d+) (?:T1-viable )?conditions.*?\); alive (\d+), extinct (\d+)", scope)
    out["sc"] = dict(zip(("worlds", "conds", "alive", "extinct"), map(int, m.groups())))
    m = re.search(r"extinct before ever reaching 500 molecules \(no run-up analysed\): (\d+)", scope)
    out["sc"]["early"] = int(m.group(1)) if m else None
    assert "/" not in str(out["sc"])
    return out


def scope_prose(a):
    sc = a["sc"]
    t = (f"{sc['worlds']:,} worlds in scope ({sc['conds']} conditions × 2 layouts × 20 seeds): alive {sc['alive']:,}, "
         f"extinct {sc['extinct']:,}.")
    if sc["early"] is not None:
        t += f" Extinct before ever reaching 500 molecules (no run-up analysed): {sc['early']}."
    return t


def excluded_prose(a):
    ex = a.get("excluded", {})
    parts = [f"{ex.get('fall', 0)} “fall” (a later boom inside a fatal fall)",
             f"{ex.get('unresolved', 0)} “unresolved” (an extinct world's boom that never recovered but peaked more "
             "than 200k steps before extinction)"]
    return "Booms left out: " + "; ".join(parts) + "."


def boom_html(B, arms_data):
    # overview table across founders (first booms, within informative strata)
    head = ("<tr><th>founder</th><th class='num'>fatal booms</th><th class='num'>extinct worlds without a fatal boom</th>"
            "<th class='num'>first booms: fatal / survived</th>")
    for _k, lab in MEASURES:
        head += f"<th class='num'>rose, {esc(lab)}: fatal vs survived (strata)</th><th class='num'>MH OR, p</th>"
    head += "</tr>"
    body = ""
    csv_rows, cmh_rows, strata_rows = [], [], []
    for (fk, lab, d, pending), a in arms_data:
        r = {x["name"]: x for x in a["rows"]}
        tag = " " + B.pend("pending") if pending else ""
        body += (f"<tr><td><b>{esc(lab)}</b>{tag}</td><td class='num'>{r['fatal']['n']}</td>"
                 f"<td class='num'>{esc(a['nofatal'])}</td>"
                 f"<td class='num'>{r[ROWNAMES[4]]['n']} / {r[ROWNAMES[5]]['n']}</td>")
        for key, _l in MEASURES:
            ns, fa, fn, sa, sn, orr, p = a["cmh"]["first"][key]
            body += f"<td class='num'>{fa}/{fn} vs {sa}/{sn} <span class='muted'>({ns})</span></td><td class='num'>{orr}, {p}</td>"
        body += "</tr>"
        for x in a["rows"]:
            csv_rows.append([lab, x["name"], x["n"], x["worlds"], x["pmed"]] + x["rose"] + x["change"])
        for kind in ("first", "all"):
            for key, mlab in MEASURES:
                cmh_rows.append([lab, kind, mlab] + list(a["cmh"][kind][key]))
            for s in a["strata"][kind]:
                strata_rows.append([lab, kind] + list(s))
    B.write_csv("deaths_booms.csv",
                ["founder", "booms", "n", "worlds", "median_peak", "rose_parasitic", "rose_crossfam", "rose_samefam",
                 "rose_noncopier", "median_change_parasitic", "median_change_crossfam", "median_change_samefam",
                 "median_change_noncopier"], csv_rows)
    B.write_csv("deaths_booms_cmh.csv",
                ["founder", "booms", "share", "informative_strata", "fatal_rose", "fatal_n", "survived_rose", "survived_n",
                 "MH_odds_ratio", "p"], cmh_rows)
    B.write_csv("deaths_booms_strata.csv",
                ["founder", "booms", "condition", "peak_bin", "fatal_rose", "fatal_n", "survived_rose", "survived_n"],
                strata_rows)
    overview = f"<div class='tablewrap'><table class='data'><thead>{head}</thead><tbody>{body}</tbody></table></div>"

    # one panel per founder, chosen with a segmented control
    panels = ""
    for (fk, lab, d, pending), a in arms_data:
        rows = ""
        for x in a["rows"]:
            rows += (f"<tr><td>{esc(x['name'])}</td><td class='num'>{x['n']:,}</td><td class='num'>{x['worlds']:,}</td>"
                     f"<td class='num'>{x['pmed']:,}</td>" + "".join(f"<td class='num'>{esc(v)}</td>" for v in x["rose"])
                     + "".join(f"<td class='num'>{esc(v)}</td>" for v in x["change"]) + "</tr>")
        tab = ("<div class='tablewrap'><table class='data'><thead><tr><th>booms</th><th class='num'>n</th>"
               "<th class='num'>worlds</th><th class='num'>median peak</th>"
               "<th class='num'>rose: parasitic</th><th class='num'>cross-family</th><th class='num'>same-family</th>"
               "<th class='num'>non-copier</th><th class='num'>median change up50→peak: parasitic</th>"
               "<th class='num'>cross-family</th><th class='num'>same-family</th><th class='num'>non-copier</th></tr></thead>"
               f"<tbody>{rows}</tbody></table></div>")
        cmh = ""
        for kind, klab in (("first", "first booms (one per world)"), ("all", "all booms")):
            cmh += f"<tr><td colspan='6'><b>{klab}</b></td></tr>"
            for key, mlab in MEASURES:
                ns, fa, fn, sa, sn, orr, p = a["cmh"][kind][key]
                cmh += (f"<tr><td>{esc(mlab)}</td><td class='num'>{ns}</td><td class='num'>{fa}/{fn}</td>"
                        f"<td class='num'>{sa}/{sn}</td><td class='num'>{orr}</td><td class='num'>{p}</td></tr>")
        cmhtab = ("<div class='tablewrap'><table class='data' style='max-width:760px'><thead><tr><th>rose by the peak</th>"
                  "<th class='num'>informative strata</th><th class='num'>fatal</th><th class='num'>survived</th>"
                  "<th class='num'>MH odds ratio</th><th class='num'>p</th></tr></thead>"
                  f"<tbody>{cmh}</tbody></table></div>")
        strata = ""
        for kind, klab in (("first", "first booms"), ("all", "all booms")):
            srows = "".join(f"<tr><td><code>{c}</code></td><td>{esc(b)}</td><td class='num'>{fa}/{fn}</td>"
                            f"<td class='num'>{sa}/{sn}</td></tr>" for c, b, fa, fn, sa, sn in a["strata"][kind])
            strata += (f"<details class='tableview'><summary>{esc(lab)}: strata, {klab} (parasitic rose by the peak; "
                       f"{len(a['strata'][kind])} strata)</summary><table class='data' style='max-width:560px'><thead><tr>"
                       "<th>condition</th><th>peak bin</th><th class='num'>fatal rose/n</th><th class='num'>survived rose/n</th>"
                       f"</tr></thead><tbody>{srows}</tbody></table></details>")
        pnote = f"<p class='note'>{B.pend('pending')} {esc(pending)}.</p>" if pending else ""
        panels += f"""<div class="boom-arm" data-arm="{fk}" hidden>
<h4 style="margin:4px 0 4px">{esc(lab)}: booms</h4>
{pnote}<p class="note"><b>Scope:</b> {esc(scope_prose(a))}<br>{esc(excluded_prose(a))}<br>
Extinct worlds without a fatal boom: {esc(a['nofatal'])}. Peak-size quartiles of this founder's booms: {esc(', '.join(a['pbins']))}.</p>
{tab}
<p class="note">{esc(a['fisher'])}</p>
<h4 style="margin:14px 0 4px">{esc(lab)}: stratified by condition × peak quartile (Cochran–Mantel–Haenszel, continuity-corrected; only strata holding both fatal and survived booms)</h4>
{cmhtab}
{strata}
<figure style="margin:14px 0 0"><img src="img/p3/booms_first_{fk}.png" alt="First booms, {esc(lab)}: median shares around the population peak, fatal and survived, one row per peak-size quartile" style="width:100%;max-width:1100px;border:1px solid var(--ring);border-radius:6px;background:#fff">
<figcaption class="note">First booms, {esc(lab)}: population / peak and the shares of productive reactions (parasitic, cross-family, same-family) and of non-copier molecules, median with IQR band, from 40k steps before to 40k after the peak; one row per peak-size quartile; survived blue, fatal orange (figure from the analysis, <code>experiments/tango/{esc(d)}/boom_trajectories_first.png</code>).</figcaption></figure>
</div>"""
    return overview, panels


# ------------------------------------------------------------------ rmix/death
def parse_rmix(path):
    txt = open(path).read()
    prim = txt.split("=== sensitivity")[0]
    sens = txt.split("=== sensitivity")[1]
    hdr = None
    rows = []
    for ln in prim.splitlines():
        if ln.startswith("world\t"):
            hdr = ln.split("\t")
        elif ln.startswith("WORLD"):
            rows.append(dict(zip(hdr, ln.split("\t"))))
    srows = {}
    for ln in sens.splitlines():
        if ln.startswith("WORLD"):
            v = dict(zip(hdr, ln.split("\t")))
            srows[v["world"]] = v
    lines = {k: re.search(rf"^{k}.*$", prim, re.M).group(0) for k in ("world rule", "top executor")}
    return rows, srows, lines


def fisher(a, b, c, d):
    n = a + b + c + d
    r1, c1 = a + b, a + c

    def p(x):
        return math.exp(math.lgamma(r1 + 1) + math.lgamma(n - r1 + 1) + math.lgamma(c1 + 1) + math.lgamma(n - c1 + 1)
                        - math.lgamma(n + 1) - math.lgamma(x + 1) - math.lgamma(r1 - x + 1) - math.lgamma(c1 - x + 1)
                        - math.lgamma(n - r1 - c1 + x + 1))
    p0 = p(a)
    return sum(p(x) for x in range(max(0, r1 + c1 - n), min(r1, c1) + 1) if p(x) <= p0 * (1 + 1e-9))


def rmix_section(B):
    rows, srows, lines = parse_rmix(os.path.join(B.TANGO, "rmix", "death", "summary_out.txt"))
    mt = parse_matched(B)
    surv = [r for r in rows if r["fate"] == "survived"]
    dead = [r for r in rows if r["fate"] == "dead"]
    assert len(surv) == 35 and len(dead) == 45
    ys, yd = sum(r["Rmixed"] == "yes" for r in surv), sum(r["Rmixed"] == "yes" for r in dead)
    p_world = fisher(ys, 35 - ys, yd, 45 - yd)
    ts, td = sum(r["top_class"] == "firstpass" for r in surv), sum(r["top_class"] == "firstpass" for r in dead)
    p_top = fisher(ts, 35 - ts, td, 45 - td)
    # check against the printed lines
    assert f"survived {ys}/35" in lines["world rule"] and f"dead {yd}/45" in lines["world rule"]
    assert f"survived {ts}/35" in lines["top executor"] and f"dead {td}/45" in lines["top executor"]

    def dom(r):  # dominant class by share among the listed executors' copies
        cl = ["firstpass", "noFP", "noB", "otherSw", "nocopy"]
        return max(cl, key=lambda c: float(r[c]))
    classes = ["firstpass", "noFP", "noB", "nocopy"]
    cnt = {f: collections.Counter(dom(r) for r in rs) for f, rs in (("survived", surv), ("dead", dead))}
    nfp_s, nfp_d = cnt["survived"]["noFP"], cnt["dead"]["noFP"]
    nb_s, nb_d = cnt["survived"]["noB"], cnt["dead"]["noB"]
    p_nfp = fisher(nfp_s, 35 - nfp_s, nfp_d, 45 - nfp_d)
    p_nb = fisher(nb_s, 35 - nb_s, nb_d, 45 - nb_d)
    sens_yes = sum(srows[r["world"]]["Rmixed"] == "yes" for r in dead)
    same_calls = sum(srows[r["world"]]["Rmixed"] == r["Rmixed"] for r in dead)
    # Mann-Whitney (normal approx.) of extinction time, R-mixed vs not, dead worlds
    a = [int(r["t_ext"]) for r in dead if r["Rmixed"] == "yes"]
    b = [int(r["t_ext"]) for r in dead if r["Rmixed"] == "no"]
    U = sum((x > y) + 0.5 * (x == y) for x in a for y in b)
    n1, n2 = len(a), len(b)
    z = (U - n1 * n2 / 2) / math.sqrt(n1 * n2 * (n1 + n2 + 1) / 12)
    p_mw = math.erfc(abs(z) / math.sqrt(2))
    med = lambda v: sorted(v)[len(v) // 2] if len(v) % 2 else (sorted(v)[len(v) // 2 - 1] + sorted(v)[len(v) // 2]) / 2
    B.write_csv("deaths_orig_firstpass.csv",
                ["world", "fate", "t_ext", "window", "executors", "cover", "firstpass", "noFP", "noB", "otherSw", "nocopy",
                 "top_class", "Rmixed", "Rmixed_final_window"],
                [[r["world"], r["fate"], r["t_ext"], r["window"], r["executors"], r["cover"], r["firstpass"], r["noFP"],
                  r["noB"], r["otherSw"], r["nocopy"], r["top_class"], r["Rmixed"],
                  srows[r["world"]]["Rmixed"] if r["world"] in srows else ""] for r in rows])
    ctab = "".join(f"<tr><td>{c}</td><td class='num'>{cnt['survived'][c]}</td><td class='num'>{cnt['dead'][c]}</td></tr>"
                   for c in classes)
    data = [{"w": r["world"], "t": int(r["t_ext"]), "y": r["Rmixed"], "c": dom(r), "fp": float(r["firstpass"]),
             "win": r["window"], "nx": int(r["executors"])} for r in dead]
    stats = {"medYes": med(a), "medNo": med(b)}
    html_ = f"""
<p class="note">Exploratory, no new runs: orig in <code>I2R2W2F2</code>, all 80 confirmatory worlds (35 survived, 45 extinct).
For each world, the executors (the molecule on I's strand) that together made ≥ 50% of the exact copies in a 10k-step window
(at most 40) are traced in vitro with themselves (<code>smol-react --self --steptrace --pointers 2222</code>, seeds 1–3; with their most
frequent arena partner if they make no copy with themselves). <b>Window</b>: survivors (1.99M, 2M]; extinct worlds the 10k steps ending
at the last 100k checkpoint before extinction, or, for the 19 that die before 100k, the last 10k steps of the executed-reaction log.
Classes of each executor (all 540 gave the same class on all 3 seeds):</p>
<table class="data" style="max-width:900px"><tbody>
<tr><td><b>firstpass</b> (“R-mixed”)</td><td>at least one <code>=</code> with R on the active before R first moves to the passive, at least one after, and the move is <code>^B</code></td></tr>
<tr><td><b>noFP</b></td><td>R moves to the passive by <code>^B</code> with no <code>=</code> before it (as the founder)</td></tr>
<tr><td><b>noB</b></td><td>R never reaches the passive (no <code>^B</code> executed)</td></tr>
<tr><td><b>nocopy</b></td><td>no counted <code>=</code> at all in the trace</td></tr>
</tbody></table>
<p class="note">A world counts as R-mixed if firstpass executors made at least half of the listed executors' exact copies.</p>
<h4 style="margin:14px 0 4px">Time-matched comparison</h4>
{B.scope("Exploratory", "Confirmatory runs", "orig I2R2W2F2", "35 survivors re-measured in each extinct world's window", "29 windows, 21k–1.5M")}
<p class="note">Each of the 35 survivors was surveyed again, by the same executor rule, in every one of the 29 windows used for the
extinct worlds (1,015 survivor-windows; the 2,231 new executor sequences traced as above, every one the same class on all 3 seeds).
Each extinct world is compared with the survivors in its own window: a stratified exact test (strata = windows; the number of R-mixed
extinct worlds given each window's margins, two-sided) and the Mantel–Haenszel odds ratio. The same 35 survivors enter every window,
so the strata are not independent samples.</p>
<table class="data" style="max-width:760px"><thead><tr><th>world rule</th><th class="num">extinct worlds, observed</th>
<th class="num">expected if extinct and surviving worlds were alike (given each window's margins)</th><th class="num">p (stratified exact), nominal (assumes independent windows; the same 35 survivors enter every window)</th><th class="num">MH odds ratio, extinct vs survivors</th></tr></thead><tbody>
<tr><td>R-mixed (firstpass ≥ half)</td><td class="num">{mt['fp']['obs']} / 45</td><td class="num">{mt['fp']['exp']:.1f}</td><td class="num">{mt['fp']['p']:.2g}</td><td class="num">{mt['fp']['or']:.2f}</td></tr>
<tr><td>noFP ≥ 50% of listed copies (post hoc)</td><td class="num">{mt['nofp']['obs']} / 45</td><td class="num">{mt['nofp']['exp']:.1f}</td><td class="num">{mt['nofp']['p']:.2g}</td><td class="num">{mt['nofp']['or']:.2f}</td></tr>
</tbody></table>
<p class="note">Survivors' R-mixed share by window (line), with each extinct world's call in its window (marks below; filled =
R-mixed, hollow = not). Horizontal axis: the step at which the window ends, log scale. At 2M: {mt['s2M']}/35.</p>
<div class="chart" id="rmix-matched-chart"></div>
<div id="rmix-matched-table"></div>
<h4 style="margin:18px 0 4px">Untimed comparison: not time-matched, superseded by the comparison above</h4>
<p class="note" style="border-left:3px solid var(--accent);padding-left:10px"><b>Measured at different times.</b> In the comparison
below, survivors are measured in the window ending at 2M and extinct worlds just before they died (median extinction step about
110k; 19 of 45 before 100k). It therefore compares mostly early populations with late ones, and cannot separate a link between the
first pass and survival from survivors having had longer to acquire it.</p>
<div class="cols" style="margin-top:8px">
<div><table class="data"><thead><tr><th></th><th class="num">R-mixed</th><th class="num">not</th><th class="num">Fisher exact, two-sided</th></tr></thead><tbody>
<tr><td>survived</td><td class="num">{ys}</td><td class="num">{35 - ys}</td><td class="num" rowspan="2">p = {p_world:.2g}</td></tr>
<tr><td>extinct</td><td class="num">{yd}</td><td class="num">{45 - yd}</td></tr>
</tbody></table>
<p class="note">By the top executor alone: survived {ts}/35, extinct {td}/45 (p = {p_top:.2g}). Final 10k steps before extinction instead
(extinct worlds): {sens_yes}/45 R-mixed; {same_calls} of 45 worlds get the same call in both windows.</p></div>
<div><table class="data"><thead><tr><th>dominant class</th><th class="num">survived</th><th class="num">extinct</th></tr></thead><tbody>{ctab}</tbody></table>
<p class="note">Post hoc (not planned): dominant noFP survived {nfp_s}/35 vs extinct {nfp_d}/45, p = {p_nfp:.2g};
dominant noB {nb_s}/35 vs {nb_d}/45, p = {p_nb:.2g}.</p></div>
</div>
<h4 style="margin:14px 0 4px">Extinction step of the 45 extinct worlds</h4>
<p class="note">Median {stats['medYes']:,.0f} (R-mixed, n = {n1}) and {stats['medNo']:,.0f} (not, n = {n2}); Mann–Whitney (normal approximation) z = {z:.2f}, p = {p_mw:.2f}.
Range {min(a + b):,} to {max(a + b):,}; {sum(t < 100000 for t in a + b)} of 45 before step 100,000.</p>
<div class="chart" id="rmix-chart"></div>
<div id="rmix-table"></div>
<p class="note">Method, deviations and the per-world lists: <code>experiments/tango/rmix/death/README.md</code>.</p>"""
    mdata = {"surv": [dict(r) for r in mt["fp"]["rows"]] + [{"win": "1990000-2000000", "end": 2000000, "dn": 0, "dy": 0, "sm": 35, "sy": mt["s2M"]}],
             "dead": [{"w": r["world"], "end": int(r["window"].split("-")[1]), "t": int(r["t_ext"]), "y": r["Rmixed"]} for r in dead]}
    assert sum(r["dn"] for r in mt["fp"]["rows"]) == 45 and sum(r["dy"] for r in mt["fp"]["rows"]) == mt["fp"]["obs"]
    B.write_csv("deaths_orig_firstpass_matched.csv",
                ["window", "extinct_worlds", "extinct_Rmixed", "survivors_measured", "survivors_Rmixed"],
                [[r["win"], r["dn"], r["dy"], r["sm"], r["sy"]] for r in mdata["surv"]])
    return html_, data, mdata


def parse_matched(B):
    """rmix/death/matched_out.txt (+ matched_noFP_out.txt): per-window table and the stratified result."""
    d = os.path.join(B.TANGO, "rmix", "death")
    out = {}
    for key, fn in (("fp", "matched_out.txt"), ("nofp", "matched_noFP_out.txt")):
        lines = open(os.path.join(d, fn)).read().splitlines()
        rows = []
        for ln in lines[1:]:
            if not ln.strip():
                break
            w, dn, dy, sm, sy, _sh = ln.split("\t")
            rows.append({"win": w, "end": int(w.split("-")[1]), "dn": int(dn), "dy": int(dy), "sm": int(sm), "sy": int(sy)})
        res = next(l for l in lines if l.startswith("extinct worlds R-mixed"))
        tst = next(l for l in lines if l.startswith("stratified exact test"))
        m1 = re.search(r"observed (\d+) of 45; expected .* windows ([\d.]+)", res)
        m2 = re.search(r"two-sided p ([\d.e-]+); Mantel-Haenszel OR .*? ([\d.]+)$", tst)
        out[key] = {"rows": rows, "obs": int(m1.group(1)), "exp": float(m1.group(2)), "p": float(m2.group(1)), "or": float(m2.group(2))}
    final = next(l for l in open(os.path.join(d, "matched_out.txt")) if "(primary)" in l)
    out["s2M"] = int(re.search(r": (\d+)/35", final).group(1))
    return out


# ------------------------------------------------------------------ extinction timing data
def timing_data(B):
    V, IRM = B.viable_sets(), B.irmaps()
    F = B.fates()
    founders = [f["key"] for f in B.MAIN]
    conds = B.CONDS
    fi = {k: i for i, k in enumerate(founders)}
    ci = {c: i for i, c in enumerate(conds)}
    cells = collections.defaultdict(lambda: [0, 0])  # (src, f, layout, cond) -> [alive, extinct]
    ext = []
    csv_rows = []
    for x in F:
        if x["founder"] not in fi or x["status"] not in ("alive", "extinct"):
            continue
        src = 1 if x["source"] == "t2c" else 0
        key = (src, fi[x["founder"]], int(x["layout"][1]), ci[x["cond"]])
        if x["status"] == "alive":
            cells[key][0] += 1
        else:
            cells[key][1] += 1
            ext.append(list(key) + [int(x["step"]), x["seed"]])
            csv_rows.append(["confirmatory" if src else "batch " + x["source"][-1], B.FLABEL[x["founder"]], x["cond"],
                             B.LAYOUT_LABEL[x["layout"]], x["seed"], IRM[x["founder"]][x["cond"]],
                             1 if x["cond"] in V[x["founder"]] else 0,
                             1 if (x["founder"] == "pi1" and x["cond"] in B.PI1_ADDED) else 0, x["step"]])
    B.write_csv("deaths_extinction_steps.csv",
                ["set", "founder", "condition", "layout", "seed", "IR_level", "T1_viable", "pi1_added", "extinction_step"],
                csv_rows)
    bycond_csv(B, founders, conds, ext, cells, V, IRM)
    lv = [[B.LEVELS.index(IRM[f][c]) for c in conds] for f in founders]
    # 1 = T1-viable; 2 = pi1 added (analysed); 3 = screen failed, confirmed replicating (nv_P16S16; not analysed);
    # 4 = as 3, carried by a screen-passing ^ point mutant; 0 = screen failed
    def code(f, c):
        if c in V[f]:
            return 1
        if f == "pi1" and c in B.PI1_ADDED:
            return 2
        if c in NV_CONFIRMED.get(f, ()):
            return 4 if (f, c) in NV_MUTANT else 3
        return 0
    vb = [[code(f, c) for c in conds] for f in founders]
    return {"founders": [{"k": k, "label": B.FLABEL[k]} for k in founders], "conds": conds, "levels": B.LEVELS,
            "layouts": [{"k": 1, "label": B.LAYOUT_LABEL["W1"]}, {"k": 3, "label": B.LAYOUT_LABEL["W3"]}],
            "lv": lv, "vb": vb, "cells": [list(k) + v for k, v in sorted(cells.items())], "ext": ext}


def _quant(v, q):
    """linear interpolation between order statistics (as p3.js quant)."""
    s = sorted(v)
    i = (len(s) - 1) * q
    lo = int(math.floor(i))
    return s[lo] + (s[min(lo + 1, len(s) - 1)] - s[lo]) * (i - lo)


def bycond_csv(B, founders, conds, ext, cells, V, IRM):
    """Extinction step by condition: batches 1-2, every founder x condition (all 81, flagged), per layout and
    both layouts."""
    rows = []
    for fi, f in enumerate(founders):
        for ci, c in enumerate(conds):
            for lab, ls in (("both", (1, 3)), (B.LAYOUT_LABEL["W1"], (1,)), (B.LAYOUT_LABEL["W3"], (3,))):
                st = [e[4] for e in ext if e[0] == 0 and e[1] == fi and e[3] == ci and e[2] in ls]
                n = sum(sum(cells[(0, fi, l, ci)]) for l in ls if (0, fi, l, ci) in cells)
                q = [min(st), _quant(st, 0.25), _quant(st, 0.5), _quant(st, 0.75), max(st)] if st else [""] * 5
                pa = int(f == "pi1" and c in B.PI1_ADDED)
                nv = int(c in NV_CONFIRMED.get(f, ()))
                rows.append([B.FLABEL[f], c, IRM[f][c], 1 if c in V[f] else 0, pa, int(c in V[f] or pa), nv,
                             int((f, c) in NV_MUTANT), lab, n, len(st), n - len(st)]
                            + [round(x) if x != "" else "" for x in q])
    B.write_csv("deaths_extinction_by_condition.csv",
                ["founder", "condition", "IR_level", "T1_viable", "pi1_added", "analysed", "nv_confirmed_replicating",
                 "nv_mutant_carried", "layout", "worlds", "extinct", "alive_at_2M",
                 "min", "q1", "median", "q3", "max"], rows)


# ------------------------------------------------------------------ build
def build(B):
    imgdir = os.path.join(B.HERE, "img", "p3")
    os.makedirs(imgdir, exist_ok=True)
    arms_data = []
    for fk, lab, d, pending in ARMS:
        src = os.path.join(B.TANGO, d)
        shutil.copyfile(os.path.join(src, "boom_trajectories_first.png"), os.path.join(imgdir, f"booms_first_{fk}.png"))
        arms_data.append(((fk, lab, d, pending), parse_boom(os.path.join(src, "report.txt"))))
    definition = arms_data[0][1]["definition"]
    assert all(a["definition"] == definition for _, a in arms_data)
    boom_overview, boom_panels = boom_html(B, arms_data)
    rmix_html, rmix_data, rmix_matched = rmix_section(B)
    timing = timing_data(B)

    body = f"""
<style>
.panels {{ display: grid; grid-template-columns: repeat(auto-fill, minmax(360px, 1fr)); gap: 14px 18px; }}
.panels .ptitle {{ font-weight: 650; font-size: 14px; }}
.panels .psub {{ color: var(--ink-2); font-size: 12px; font-variant-numeric: tabular-nums; }}
.panels svg {{ max-width: 100%; height: auto; }}
.seg-off {{ opacity: 0.4; pointer-events: none; }}
</style>
<h2>Deaths</h2>
<p class="lede">When worlds go extinct, the boom analysis of each founder, and the first-pass check on orig's standard-condition
worlds.</p>

<section class="card">
<h3>Extinction timing</h3>
<div id="ext-scope"></div>
<p class="note">Extinction step = the step at which the world's last molecule is gone (log.txt). One panel per founder, bars = number of
extinct worlds per bin of the extinction step (log scale; each panel has its own vertical scale). Default scope as on page 2:
T1-viable conditions, with pi1's 8 added conditions. The I–R level control uses the founder's in-vitro I–R level of each
condition.</p>
<div class="controls" id="ext-controls"></div>
<div class="panels chart" id="ext-panels"></div>
<div id="ext-table"></div>
</section>

<section class="card">
<h3>Extinction step by condition</h3>
<div id="bc-scope"></div>
<p class="note">One founder at a time; one row per condition. Dot = one extinct world (colour = layout), at its extinction step (log
scale). Box outline = the quartiles of the row's extinction steps over the selected layouts, dark tick = median (rows with at least 4
extinct worlds). Right: extinct worlds of all worlds in the row (20 seeds per layout). Conditions: the analysed set (default: the
T1-viable conditions plus pi1's 8 added) or all 81. The mark before each condition: ● T1 self-copy screen passed; ○ screen failed,
added to pi1's analysed set (18 Dec); and, shown under “All 81”: × screen failed; ◆ screen failed, but the arena survivors were
confirmed as replicating (P16 4, S16 6; <code>t2b2/nv_P16S16</code>, 20 Dec; not in the analysed sets); ◆^ the same, carried by a
<code>^</code> point mutant of the founder that passes the screen (P16 <code>I0R0W0F2</code>, S16 <code>I0R2W0F2</code>). Rows can be
sorted by condition or by median extinction step; conditions with no extinct world sort last. Hover a dot for the world, a row label
for its numbers.</p>
<div class="controls" id="bc-controls"></div>
<div class="chart" id="bc-chart"></div>
<div id="bc-legend"></div>
<div id="bc-table"></div>
</section>

<section class="card">
<h3>Booms: parasite rise in fatal and survived booms</h3>
{B.scope("Exploratory", "Batches 1–2", "Each founder's analysed conditions (T1-viable; pi1 also its 8 added I0 conditions)", "All worlds in scope", "Booms of ≥ 500 molecules")}
<p class="note">Per founder, every world in that founder's analysed conditions (orig: batch 1, the 16 T1-viable conditions; the others: batch 2,
their viable lists). Definitions as printed by the analysis:</p>
<p class="note" style="border-left:3px solid var(--grid);padding-left:10px">{esc(definition)}</p>
<p class="note">Shares are of productive reactions (parasitic, cross-family parasitic, same-family parasitic: in-vitro reaction classes;
see Definitions) and of molecules (non-copier), over the 5k steps up to each point. up50 = the first population sample
(every 1,000 steps) after the last sample below half the peak, within the 200k steps before the peak.</p>
<h4 style="margin:12px 0 4px">First booms, all founders (within the CMH strata)</h4>
{boom_overview}
<h4 style="margin:18px 0 4px">One founder</h4>
<p class="note">Everything in the framed block below (scope, booms table, stratified tests, strata and figure) is for the founder
selected here; the selector stays at the top of the window while you scroll through the block.</p>
<div class="armblock">
<div class="controls sticky" id="boom-controls"></div>
{boom_panels}
</div>
</section>

<section class="card">
<h3>orig, standard condition: the R-mixed first pass in surviving and extinct worlds</h3>
{B.scope("Exploratory", "Confirmatory runs", "orig I2R2W2F2", "All 80 worlds: 35 survived, 45 extinct", "One 10k-step window per world")}
{rmix_html}
</section>

<section class="card">
<h3>Downloads</h3>
<p class="dl"><a href="downloads/deaths_extinction_steps.csv">deaths_extinction_steps.csv</a>
<a href="downloads/deaths_extinction_by_condition.csv">deaths_extinction_by_condition.csv</a>
<a href="downloads/deaths_booms.csv">deaths_booms.csv</a>
<a href="downloads/deaths_booms_cmh.csv">deaths_booms_cmh.csv</a>
<a href="downloads/deaths_booms_strata.csv">deaths_booms_strata.csv</a>
<a href="downloads/deaths_orig_firstpass.csv">deaths_orig_firstpass.csv</a>
<a href="downloads/deaths_orig_firstpass_matched.csv">deaths_orig_firstpass_matched.csv</a></p>
</section>
"""
    with open(os.path.join(B.HERE, "assets", "p3.js")) as f:
        script = f.read()
    B.page("deaths.html", "Deaths", body,
           {"timing": timing, "rmix": rmix_data, "rmixMatched": rmix_matched, "arms": [{"k": a[0], "label": a[1]} for a in ARMS]}, script)
