/* page 4, Survivors (inlined into survivors.html by pages/p4_survivors.py) */
(function () {
  const R = window.Report;
  const groups = R.data("p4groups"), conf = R.data("p4conf"), meta = R.data("p4meta");
  const FL = Object.fromEntries(meta.founders.map((f) => [f.k, f.label]));
  const LL = Object.fromEntries(meta.layouts.map((l) => [l.k, l.label]));
  const G = Object.fromEntries(groups.map((g) => [`${g.f}|${g.lv}|${g.lay}`, g]));
  const st = { lay: "both", reg: "reg", conf: "self" };
  const f2 = (x) => (x === null || x === undefined ? "–" : x.toFixed(2));
  const layName = () => (st.lay === "both" ? "both layouts" : LL[st.lay]);

  /* rows: founder x level, in founder then level order, present in the "both" aggregate */
  const ROWS = [];
  meta.founders.forEach((f) => meta.levels.forEach((lv) => { if (G[`${f.k}|${lv}|both`]) ROWS.push({ f: f.k, lv }); }));
  const grp = (r) => G[`${r.f}|${r.lv}|${st.lay}`];

  const LBL = 190, ROWH = 26;
  function rowLabels(svg, y0, rows, rowh) {
    let prev = null;
    rows.forEach((r, i) => {
      const y = y0 + i * rowh + rowh / 2 + 4;
      if (r.f !== prev) {
        R.text(svg, 8, y, FL[r.f], { style: "font-weight:650;font-size:12.5px" });
        if (i) R.el("line", { x1: 0, x2: 4000, y1: y0 + i * rowh - 1, y2: y0 + i * rowh - 1, stroke: "var(--grid)" }, svg);
      }
      prev = r.f;
      const g = grp(r);
      R.text(svg, LBL - 10, y, `${r.lv}  (${g ? g.n : 0})`, { "text-anchor": "end", class: "tick" });
    });
  }
  const quantRows = (q) => q ? [["worlds", q.n], ["median", f2(q.med)], ["quartiles", `${f2(q.q1)} – ${f2(q.q3)}`],
    ["10th–90th percentile", `${f2(q.p10)} – ${f2(q.p90)}`], ["mean", f2(q.mean)]] : [["worlds", 0]];

  /* ---------- value matrix: median shares, rows x measures ---------- */
  function classMatrix() {
    const host = document.getElementById("p4-classes");
    host.innerHTML = "";
    const cw = 108, ch = 24, top = 40;
    const W = LBL + meta.classes.length * (cw + 2), H = top + ROWS.length * (ch + 2) + 4;
    const svg = R.el("svg", { viewBox: `0 0 ${W} ${H}`, width: W, height: H, role: "img", "aria-label": "Median late reaction-class shares" }, host);
    meta.classes.forEach((c, j) => {
      const words = c.label.split(/, | (?=\()/);
      words.forEach((w, k) => R.text(svg, LBL + j * (cw + 2) + cw / 2, top - 8 - (words.length - 1 - k) * 13, w, { "text-anchor": "middle", class: "ttl" }));
    });
    rowLabels(svg, top, ROWS, ch + 2);
    ROWS.forEach((r, i) => {
      const g = grp(r);
      meta.classes.forEach((c, j) => {
        const x = LBL + j * (cw + 2), y = top + i * (ch + 2);
        const q = g && g[c.k];
        if (!q) {
          R.el("rect", { x, y, width: cw, height: ch, fill: "none", stroke: "var(--grid)", "stroke-dasharray": "3 3" }, svg);
          return;
        }
        const rect = R.el("rect", { x, y, width: cw, height: ch, rx: 3, fill: R.seqFill(q.med), class: "hit" }, svg);
        R.text(svg, x + cw / 2, y + ch / 2 + 4, f2(q.med), { "text-anchor": "middle", style: `fill:${R.seqInk(q.med)};font-size:11.5px;font-variant-numeric:tabular-nums;pointer-events:none` });
        R.hover(rect, () => R.tipRows(`${FL[r.f]} · ${r.lv} · ${c.label}`, [["layout", layName()], ["worlds with a value / survivors", `${q.n} / ${g.n}`]].concat(quantRows(q).slice(1))));
      });
    });
    const t = document.getElementById("p4-classes-table");
    t.innerHTML = "";
    const rows = [];
    ROWS.forEach((r) => { const g = grp(r); if (g) rows.push([FL[r.f], r.lv, g.n].concat(meta.classes.map((c) => (g[c.k] ? f2(g[c.k].med) : "–")))); });
    R.tableView(t, "Table view (medians)", ["founder", "founder's in-vitro I–R level", "worlds"].concat(meta.classes.map((c) => c.label)), rows, [2, 3, 4, 5, 6, 7, 8]);
  }

  /* ---------- box charts: panels of per-world distributions on 0..1 ---------- */
  function boxChart(host, panels, aria) {
    host.innerHTML = "";
    const pw = 300, gap = 30, top = 34, bot = 26;
    const W = LBL + panels.length * (pw + gap), H = top + ROWS.length * ROWH + bot;
    const svg = R.el("svg", { viewBox: `0 0 ${W} ${H}`, width: W, height: H, role: "img", "aria-label": aria }, host);
    rowLabels(svg, top, ROWS, ROWH);
    panels.forEach((p, j) => {
      const x0 = LBL + j * (pw + gap) + 8, sx = (v) => x0 + v * (pw - 16);
      R.text(svg, x0, top - 14, p.label, { class: "ttl" });
      [0, 0.25, 0.5, 0.75, 1].forEach((v) => {
        R.el("line", { x1: sx(v), x2: sx(v), y1: top - 4, y2: top + ROWS.length * ROWH, stroke: v === 0 ? "var(--axis)" : "var(--grid)" }, svg);
        R.text(svg, sx(v), top + ROWS.length * ROWH + 16, String(v), { class: "tick", "text-anchor": "middle" });
      });
      ROWS.forEach((r, i) => {
        const g = grp(r), q = g && p.get(g), yc = top + i * ROWH + ROWH / 2;
        if (!q) return;
        const col = p.color || "var(--s1)";
        R.el("line", { x1: sx(q.p10), x2: sx(q.p90), y1: yc, y2: yc, stroke: col, "stroke-width": 2, "stroke-linecap": "round" }, svg);
        R.el("rect", { x: sx(q.q1), y: yc - 7, width: Math.max(2, sx(q.q3) - sx(q.q1)), height: 14, rx: 3, fill: col, "fill-opacity": 0.35, stroke: col, "stroke-width": 1.2 }, svg);
        R.el("line", { x1: sx(q.med), x2: sx(q.med), y1: yc - 9, y2: yc + 9, stroke: "var(--ink)", "stroke-width": 2 }, svg);
        const hit = R.el("rect", { x: x0 - 6, y: yc - ROWH / 2, width: pw - 4, height: ROWH, fill: "transparent", class: "hit" }, svg);
        R.hover(hit, () => R.tipRows(`${FL[r.f]} · ${r.lv} · ${p.label}`, [["layout", layName()], ["worlds with a value / survivors", `${q.n} / ${g.n}`]].concat(quantRows(q).slice(1))));
      });
    });
  }
  function quantTable(host, title, cols) {
    host.innerHTML = "";
    const rows = [];
    ROWS.forEach((r) => {
      const g = grp(r);
      if (!g) return;
      const row = [FL[r.f], r.lv, g.n];
      cols.forEach((c) => { const q = c.get(g); row.push(q ? f2(q.med) : "–", q ? `${f2(q.q1)}–${f2(q.q3)}` : "–"); });
      rows.push(row);
    });
    const hdr = ["founder", "founder's in-vitro I–R level", "worlds"];
    cols.forEach((c) => hdr.push(`${c.label}: median`, `${c.label}: quartiles`));
    R.tableView(host, title, hdr, rows, [2]);
  }

  /* ---------- confirmatory strip: per-world dots ---------- */
  const CONF_ROWS = [];
  ["orig", "sr4", "P16", "S16"].forEach((f) => ["I2R0W2F2", "I2R1W2F2", "I0R1W2F2", "I2R2W2F2"].forEach((c) => {
    if (conf.some((x) => x.f === f && x.c === c)) CONF_ROWS.push({ f, c });
  }));
  const CONF_LABEL = { self: "measured self share", hyper: "measured hypercycle share", par: "late parasitic share" };
  function confStrip() {
    const host = document.getElementById("p4-conf");
    host.innerHTML = "";
    const pw = 520, top = 26, rowh = 30, lbl = 230;
    const W = lbl + pw + 20, H = top + CONF_ROWS.length * rowh + 26;
    const svg = R.el("svg", { viewBox: `0 0 ${W} ${H}`, width: W, height: H, role: "img", "aria-label": "Confirmatory survivors, per world" }, host);
    const sx = (v) => lbl + v * pw;
    [0, 0.25, 0.5, 0.75, 1].forEach((v) => {
      R.el("line", { x1: sx(v), x2: sx(v), y1: top - 4, y2: top + CONF_ROWS.length * rowh, stroke: v === 0 ? "var(--axis)" : "var(--grid)" }, svg);
      R.text(svg, sx(v), top + CONF_ROWS.length * rowh + 16, String(v), { class: "tick", "text-anchor": "middle" });
    });
    const inLay = conf.filter((x) => st.lay === "both" || x.l === st.lay);
    const withV = inLay.filter((x) => x[st.conf] !== null);
    R.text(svg, 10, top - 10, `${CONF_LABEL[st.conf]}: one dot per surviving world with a value (${withV.length} of ${inLay.length} survivors)`, { class: "ttl" });
    const byF = ["orig", "sr4", "P16", "S16"].map((f) => `${FL[f] || f} ${withV.filter((x) => x.f === f).length}/${inLay.filter((x) => x.f === f).length}`);
    document.getElementById("p4-conf-counts").textContent = `Survivors with a value / survivors (${layName()}): ${byF.join(", ")}. ` +
      (st.conf === "par" ? "No value: no late window (15–19) with at least 50% of products classified." : "No value: no measured exact copy of an abundant species in the three windows.");
    let prev = null;
    CONF_ROWS.forEach((r, i) => {
      const ws = conf.filter((x) => x.f === r.f && x.c === r.c && (st.lay === "both" || x.l === st.lay));
      const yc = top + i * rowh + rowh / 2;
      if (r.f !== prev) {
        R.text(svg, 8, yc + 4, FL[r.f], { style: "font-weight:650;font-size:12.5px" });
        if (i) R.el("line", { x1: 0, x2: W, y1: top + i * rowh, y2: top + i * rowh, stroke: "var(--grid)" }, svg);
      }
      prev = r.f;
      const lv = ws.length ? ws[0].lv : "";
      const nv = ws.filter((w) => w[st.conf] !== null).length;
      R.text(svg, lbl - 10, yc + 4, `${r.c} · ${lv} (${nv}/${ws.length})`, { "text-anchor": "end", class: "tick" });
      const vals = ws.map((w) => w[st.conf]).filter((v) => v !== null).sort((a, b) => a - b);
      ws.forEach((w, k) => {
        const v = w[st.conf];
        if (v === null) return;
        const jit = ((k * 7919) % 13) / 13 - 0.5;
        const c = R.el("circle", { cx: sx(v), cy: yc + jit * 14, r: 3.2, fill: "var(--s1)", "fill-opacity": 0.75, stroke: "var(--surface)", "stroke-width": 1, class: "hit" }, svg);
        R.hover(c, () => R.tipRows(`${FL[w.f]} · ${w.world}`, [["layout", LL[w.l]], ["I–R level", w.lv], [CONF_LABEL.self, f2(w.self)],
          [CONF_LABEL.hyper, f2(w.hyper)], [CONF_LABEL.par, f2(w.par)], ["measured copies", R.fmt(w.m_n)]]));
      });
      if (vals.length) {
        const m = vals.length % 2 ? vals[(vals.length - 1) / 2] : (vals[vals.length / 2 - 1] + vals[vals.length / 2]) / 2;
        R.el("line", { x1: sx(m), x2: sx(m), y1: yc - 11, y2: yc + 11, stroke: "var(--ink)", "stroke-width": 2, "pointer-events": "none" }, svg);
      }
    });
    const t = document.getElementById("p4-conf-table");
    t.innerHTML = "";
    R.tableView(t, "Table view (every confirmatory survivor)", ["founder", "world", "layout", "I–R level", "measured self", "measured hypercycle", "late parasitic", "measured copies"],
      conf.filter((w) => st.lay === "both" || w.l === st.lay).map((w) => [FL[w.f], w.world, LL[w.l], w.lv, f2(w.self), f2(w.hyper), f2(w.par), R.fmt(w.m_n)]), [4, 5, 6, 7]);
  }

  /* ---------- regimes: stacked shares ---------- */
  const RCOL = { replicator: "var(--s1)", network: "var(--s2)", other: "var(--s3)" };
  function regimes() {
    const host = document.getElementById("p4-reg");
    host.innerHTML = "";
    const bw = 520, top = 14, extra = 180;
    const W = LBL + bw + extra, H = top + ROWS.length * ROWH + 8;
    const svg = R.el("svg", { viewBox: `0 0 ${W} ${H}`, width: W, height: H, role: "img", "aria-label": "Regimes of surviving worlds" }, host);
    rowLabels(svg, top, ROWS, ROWH);
    ROWS.forEach((r, i) => {
      const g = grp(r);
      if (!g) return;
      const cnt = g[st.reg], y = top + i * ROWH + 4, h = ROWH - 8;
      let x = LBL;
      meta.regimes.forEach((k) => {
        const v = cnt[k] || 0;
        if (!v) return;
        const w = (bw * v) / g.n;
        const rect = R.el("rect", { x: x + 1, y, width: Math.max(1, w - 2), height: h, rx: 2, fill: RCOL[k], class: "hit" }, svg);
        R.hover(rect, () => R.tipRows(`${FL[r.f]} · ${r.lv}`, [["layout", layName()], ["rule", st.reg === "reg" ? "cycle required" : "no cycle required (v2)"]]
          .concat(meta.regimes.map((kk) => [meta.regimeLabel[kk], `${cnt[kk] || 0} / ${g.n}`]))));
        x += w;
      });
      R.text(svg, LBL + bw + 10, y + h / 2 + 4, `net ${cnt.network || 0} · onset ${g.onset}`, { class: "tick" });
    });
    const t = document.getElementById("p4-reg-table");
    t.innerHTML = "";
    const rows = [];
    ROWS.forEach((r) => {
      const g = grp(r);
      if (!g) return;
      rows.push([FL[r.f], r.lv, g.n].concat(meta.regimes.map((k) => g.reg[k] || 0), meta.regimes.map((k) => g.reg2[k] || 0),
        [g.onset, g.onset_med === null ? "–" : R.fmt(g.onset_med)]));
    });
    R.tableView(t, "Table view", ["founder", "founder's in-vitro I–R level", "worlds"].concat(meta.regimes.map((k) => meta.regimeLabel[k]), meta.regimes.map((k) => `${meta.regimeLabel[k]} (v2)`), ["two-family onset", "median onset step"]),
      rows, [2, 3, 4, 5, 6, 7, 8, 9, 10]);
  }
  const lg = document.getElementById("p4-reg-legend");
  lg.className = "legend";
  lg.innerHTML = meta.regimes.map((k) => `<span><svg width="12" height="12"><rect width="12" height="12" rx="2" fill="${RCOL[k]}"/></svg> ${meta.regimeLabel[k]}</span>`).join("") +
    "<span>right: worlds in the network regime · worlds with a two-family onset</span>";

  /* ---------- reciprocal: share of worlds with a reciprocal family pair ---------- */
  function recip() {
    R.heatTable(document.getElementById("p4-recip"), {
      rows: meta.founders.map((f) => ({ key: f.k, label: f.label })),
      cols: meta.levels.map((l) => ({ key: l, label: l, sub: "≥ 1 reciprocal family pair" })),
      cell: (f, lv) => {
        const g = G[`${f}|${lv}|${st.lay}`];
        if (!g) return { a: 0, n: 0, empty: "no survivors" };
        return { a: g.recip1, n: g.n, label: "worlds with reciprocal family pairs / survivors", tip: [["layout", layName()], ["worlds with a family cycle", `${g.cycle} / ${g.n}`], ["worlds with a two-family onset", `${g.onset} / ${g.n}`]] };
      },
      cellW: 140, cellH: 46, labelW: 90, top: 50, aria: "Share of surviving worlds with a reciprocal family pair",
    });
    boxChart(document.getElementById("p4-xfam"), [{ label: "cross-family exact copies (share)", get: (g) => g.fam_cross_exact }], "Cross-family exact copies");
    const t = document.getElementById("p4-recip-table");
    t.innerHTML = "";
    const rows = [];
    ROWS.forEach((r) => {
      const g = grp(r);
      if (g) rows.push([FL[r.f], r.lv, g.n, g.recip1, g.cycle, g.fam_cross_exact ? f2(g.fam_cross_exact.med) : "–"]);
    });
    R.tableView(t, "Table view", ["founder", "founder's in-vitro I–R level", "worlds", "≥ 1 reciprocal family pair", "family cycle", "cross-family exact copies, median"], rows, [2, 3, 4, 5]);
  }

  function drawAll() {
    classMatrix();
    boxChart(document.getElementById("p4-par"), [
      { label: "parasitic, cross-family", get: (g) => g.parasitic_xfam },
      { label: "parasitic, same-family", get: (g) => g.parasitic_same },
    ], "Late parasitic share by family");
    quantTable(document.getElementById("p4-par-table"), "Table view", [
      { label: "cross-family", get: (g) => g.parasitic_xfam }, { label: "same-family", get: (g) => g.parasitic_same }]);
    boxChart(document.getElementById("p4-self"), [{ label: "same-species share of copies (inferred copier)", get: (g) => g.selfcopy_share }], "Same-species copying");
    quantTable(document.getElementById("p4-self-table"), "Table view", [{ label: "same-species share", get: (g) => g.selfcopy_share }]);
    confStrip();
    recip();
    regimes();
  }

  R.seg(document.getElementById("p4-controls"), "Layout", [["both", "Both"]].concat(meta.layouts.map((l) => [l.k, l.label])), st.lay, (v) => { st.lay = v; drawAll(); });
  R.seg(document.getElementById("p4-conf-controls"), "Measure", [["self", "Measured self"], ["hyper", "Measured hypercycle"], ["par", "Late parasitic"]], st.conf, (v) => { st.conf = v; confStrip(); });
  R.seg(document.getElementById("p4-reg-controls"), "Rule", [["reg", "Cycle required"], ["reg2", "No cycle required (v2)"]], st.reg, (v) => { st.reg = v; regimes(); });
  R.rampLegend(document.getElementById("p4-classes-legend"), "Median share");
  drawAll();
})();
