/* page 5: Stepney & Hickinbotham (2024) measures (inlined into sh2024.html by build.py) */
(function () {
  const R = window.Report;
  const W = R.data("p5worlds"), PUB = R.data("p5pub"), M = R.data("p5meta");
  const FL = Object.fromEntries(M.founders.map((f) => [f.k, f.label]));
  const LL = Object.fromEntries(M.layouts.map((l) => [l.k, l.label]));
  const LCOL = { W1: "var(--s1)", W3: "var(--s2)" };

  /* rows: founder x condition (only those run), then the published runs */
  const ROWS = [];
  M.founders.forEach((f) => M.conds.forEach((c) => {
    if (W.some((w) => w.f === f.k && w.c === c)) ROWS.push({ key: `${f.k}|${c}`, label: `${f.label} · ${c}`, sub: M.role[c], f: f.k, c });
  }));
  ROWS.push({ key: "pub", label: "published runs 1–4, 7–8", sub: "2021 archive", pub: true });

  const quant = (v) => {
    v = v.filter((x) => x !== null && x !== undefined && !Number.isNaN(x)).sort((a, b) => a - b);
    if (!v.length) return null;
    const n = v.length;
    const med = n % 2 ? v[(n - 1) / 2] : (v[n / 2 - 1] + v[n / 2]) / 2;
    /* quartiles as Python statistics.quantiles(n=4), method 'exclusive' (as the source tables) */
    const q = (p) => {
      if (n < 2) return v[0];
      let j = Math.floor(p * (n + 1)), d = p * (n + 1) - j;
      if (j < 1) { j = 1; d = 0; }
      if (j > n - 1) { j = n - 1; d = 1; }
      return v[j - 1] + d * (v[j] - v[j - 1]);
    };
    return { n, med, q1: q(0.25), q3: q(0.75) };
  };
  const g3 = (x) => (x === null || x === undefined ? "–" : Math.abs(x) >= 1000 ? Math.round(x).toLocaleString("en-GB") : Number(x.toPrecision(3)).toString());
  const qtxt = (q) => (!q ? "–" : q.n < 4 ? `${g3(q.med)} (n ${q.n})` : `${g3(q.med)} [${g3(q.q1)}–${g3(q.q3)}] (n ${q.n})`);

  /* ---------- strip chart: one dot per world ---------- */
  function strip(id, measures, opts) {
    const st = { m: measures[0][0], scope: "alive", log: false };
    const host = document.getElementById(id + "-chart");
    const ctl = document.getElementById(id + "-controls");
    const sel = document.createElement("select");
    sel.className = "btn";
    sel.innerHTML = measures.map(([k, t]) => `<option value="${k}">${R.esc(t)}</option>`).join("");
    sel.addEventListener("change", () => { st.m = sel.value; draw(); });
    const wrap = document.createElement("span");
    wrap.innerHTML = '<span class="ctl-label">Measure</span>';
    wrap.appendChild(sel);
    ctl.appendChild(wrap);
    R.seg(ctl, "Worlds", [["alive", "Survivors"], ["all", "All worlds"]], st.scope, (v) => { st.scope = v; draw(); });
    R.seg(ctl, "Axis", [["lin", "Linear"], ["log", "Log"]], "lin", (v) => { st.log = v === "log"; draw(); });
    const lg = document.getElementById(id + "-legend");
    lg.innerHTML = `<div class="p5-legend">${M.layouts.map((l) => `<span><svg width="10" height="10"><circle cx="5" cy="5" r="4" fill="${LCOL[l.k]}"/></svg> ${R.esc(l.label)}</span>`).join("")}
      <span><svg width="10" height="10"><circle cx="5" cy="5" r="4" fill="var(--ink-2)"/></svg> published run</span>
      <span><svg width="14" height="12"><line x1="7" y1="0" x2="7" y2="12" stroke="var(--ink)" stroke-width="2"/></svg> median</span></div>`;
    const tbl = document.getElementById(id + "-table");

    function rowWorlds(r) {
      if (r.pub) return PUB;
      return W.filter((w) => w.f === r.f && w.c === r.c && (st.scope === "all" || w.alive));
    }
    function draw() {
      host.innerHTML = "";
      const mlabel = measures.find((x) => x[0] === st.m)[1];
      const usePub = !opts.noPub || !opts.noPub.includes(st.m);
      const rows = ROWS.filter((r) => !r.pub || (usePub && st.scope === "alive"));
      const all = [];
      rows.forEach((r) => rowWorlds(r).forEach((w) => { if (w[st.m] !== null && w[st.m] !== undefined) all.push(w[st.m]); }));
      const LW = 210, PW = 640, RH = 30, TOP = 30, H = TOP + rows.length * RH + 34, Wd = LW + PW + 20;
      let lo = Math.min(0, ...all), hi = Math.max(...all, 1e-9);
      const canLog = st.log && all.length && all.every((x) => x > 0);
      if (canLog) { lo = Math.min(...all); hi = Math.max(...all); }
      const tx = (v) => {
        if (canLog) return LW + ((Math.log10(v) - Math.log10(lo)) / (Math.log10(hi) - Math.log10(lo) || 1)) * PW;
        return LW + ((v - lo) / (hi - lo || 1)) * PW;
      };
      const svg = R.el("svg", { viewBox: `0 0 ${Wd} ${H}`, width: Wd, height: H, role: "img", "aria-label": mlabel }, host);
      // grid + ticks
      let ticks = [];
      if (canLog) {
        for (let e = Math.floor(Math.log10(lo)); e <= Math.ceil(Math.log10(hi)); e++) { const v = 10 ** e; if (v >= lo * 0.999 && v <= hi * 1.001) ticks.push(v); }
        if (ticks.length < 2) ticks = [lo, hi];
      } else {
        const span = hi - lo, step = 10 ** Math.floor(Math.log10(span / 5 || 1));
        const k = span / step > 25 ? 5 : span / step > 10 ? 2 : 1;
        for (let v = Math.ceil(lo / (step * k)) * step * k; v <= hi + 1e-12; v += step * k) ticks.push(v);
      }
      ticks.forEach((v) => {
        const x = tx(v);
        R.el("line", { x1: x, x2: x, y1: TOP - 6, y2: TOP + rows.length * RH, stroke: "var(--grid)" }, svg);
        R.text(svg, x, H - 16, g3(v), { class: "tick", "text-anchor": "middle" });
      });
      if (!canLog && lo < 0) R.el("line", { x1: tx(0), x2: tx(0), y1: TOP - 6, y2: TOP + rows.length * RH, stroke: "var(--axis)" }, svg);
      R.text(svg, LW + PW / 2, H - 2, mlabel + (st.log && !canLog ? " (log axis needs all values > 0: linear shown)" : canLog ? " (log axis)" : ""), { class: "ttl", "text-anchor": "middle" });
      const trows = [];
      rows.forEach((r, i) => {
        const y = TOP + i * RH + RH / 2;
        if (i % 2 === 0) R.el("rect", { x: 0, y: y - RH / 2, width: Wd, height: RH, fill: "var(--page)", opacity: 0.5 }, svg);
        const ws = rowWorlds(r);
        const lab = R.text(svg, LW - 12, y + 1, r.label, { "text-anchor": "end", style: "font-size:12px;font-weight:600" });
        R.text(svg, LW - 12, y + 12, r.sub, { "text-anchor": "end", class: "tick", style: "font-size:9.5px" });
        const hitL = R.el("rect", { x: 0, y: y - RH / 2, width: LW - 4, height: RH, fill: "transparent", class: "hit" }, svg);
        const per = r.pub ? [["published runs", quant(ws.map((w) => w[st.m]))]] :
          M.layouts.map((l) => [l.label, quant(ws.filter((w) => w.l === l.k).map((w) => w[st.m]))]);
        R.hover(hitL, () => R.tipRows(R.esc(r.label), [["measure", R.esc(mlabel)]].concat(per.map(([k, q]) => [R.esc(k), qtxt(q)]))));
        per.forEach(([k, q]) => trows.push([r.label, k, q ? q.n : 0, q ? g3(q.med) : "–", q && q.n >= 4 ? g3(q.q1) : "–", q && q.n >= 4 ? g3(q.q3) : "–"]));
        const qa = quant(ws.map((w) => w[st.m]));
        ws.forEach((w, j) => {
          const v = w[st.m];
          if (v === null || v === undefined || (canLog && v <= 0)) return;
          const jit = (((j * 37) % 17) / 16 - 0.5) * (RH * 0.55);
          const c = R.el("circle", { cx: tx(v), cy: y + jit, r: 3.6, fill: r.pub ? "var(--ink-2)" : LCOL[w.l], "fill-opacity": 0.75, stroke: "var(--surface)", "stroke-width": 1, class: "hit" }, svg);
          R.hover(c, () => R.tipRows(R.esc(r.pub ? `published ${w.w}` : `${FL[w.f]} · ${w.w}`),
            [["measure", R.esc(mlabel)], ["value", g3(v)]].concat(r.pub ? [] : [["layout", LL[w.l]], ["survived", w.alive ? "yes" : "no"]])));
        });
        if (qa) R.el("line", { x1: tx(qa.med), x2: tx(qa.med), y1: y - RH * 0.4, y2: y + RH * 0.4, stroke: "var(--ink)", "stroke-width": 2.2, "pointer-events": "none" }, svg);
        if (!ws.length) R.text(svg, LW + 6, y + 4, "no worlds", { class: "tick" });
      });
      tbl.innerHTML = "";
      R.tableView(tbl, "Table view", ["row", "layout", "n", "median", "Q1", "Q3"], trows, [2, 3, 4, 5]);
    }
    draw();
  }

  strip("q", [
    ["qnn_total", "QNN, total (0–2M)"], ["qnn_h1", "QNN, 1st half"], ["qnn_h2", "QNN, 2nd half"],
    ["d20", "QNN − neutral shadow, 20k grid (exploratory)"], ["d1", "QNN − neutral shadow, 1k grid (exploratory)"],
    ["sh20", "neutral shadow QNN, 20k grid (exploratory)"],
  ], { noPub: ["d1"] });
  strip("s", [
    ["sp_max2", "species present, max over 2nd half"], ["sp_min2", "species present, min over 2nd half"],
    ["unique", "total unique species"], ["new_mean", "new species per record point (mean)"],
    ["pop_max2", "population, max over 2nd half"], ["pop_min2", "population, min over 2nd half"],
    ["top1_peak", "top-1 species peak count"], ["ll_n", "long-lived species (lifespan > 1 point, length 3–150)"],
    ["ll_life_med", "median lifespan of long-lived species (record points)"], ["ll_rho", "Spearman ρ(length, lifespan)"],
  ], {});

  /* ---------- reaction-class matrix (medians), own heat cells ---------- */
  const CLS = [["repl", "replicating"], ["par", "parasitic"], ["mut", "mutual"], ["hyp", "hypercycle"]];
  const cst = { scope: "alive", layout: "both" };
  function cdraw() {
    const host = document.getElementById("c-chart");
    host.innerHTML = "";
    const rows = ROWS.filter((r) => !r.pub || cst.scope === "alive");
    const LW = 230, CW = 108, CH = 40, TOP = 34, GAP = 2;
    const Wd = LW + (CLS.length + 1) * (CW + GAP) + 10, H = TOP + rows.length * (CH + GAP) + 6;
    const svg = R.el("svg", { viewBox: `0 0 ${Wd} ${H}`, width: Wd, height: H, role: "img", "aria-label": "Reaction class shares" }, host);
    CLS.concat([["tog", "toggles / reaction"]]).forEach(([k, t], j) => R.text(svg, LW + j * (CW + GAP) + CW / 2, TOP - 10, t, { "text-anchor": "middle", class: "ttl" }));
    const trows = [];
    rows.forEach((r, i) => {
      const y = TOP + i * (CH + GAP);
      R.text(svg, LW - 12, y + CH / 2 - 1, r.label, { "text-anchor": "end", style: "font-size:12px;font-weight:600" });
      R.text(svg, LW - 12, y + CH / 2 + 11, r.sub, { "text-anchor": "end", class: "tick", style: "font-size:9.5px" });
      let ws = r.pub ? PUB : W.filter((w) => w.f === r.f && w.c === r.c && (cst.scope === "all" || w.alive) && (cst.layout === "both" || w.l === cst.layout));
      ws = ws.filter((w) => w.nobs);
      CLS.concat([["tog", "toggles per reaction"]]).forEach(([k, t], j) => {
        const x = LW + j * (CW + GAP);
        const q = quant(ws.map((w) => w[k]));
        if (!q) {
          R.el("rect", { x, y, width: CW, height: CH, rx: 4, fill: "none", stroke: "var(--grid)", "stroke-dasharray": "3 3" }, svg);
          R.text(svg, x + CW / 2, y + CH / 2 + 4, r.pub && k === "tog" ? "not computed" : "no worlds", { "text-anchor": "middle", class: "tick" });
          return;
        }
        const isShare = k !== "tog";
        const fill = isShare ? R.seqFill(q.med) : "var(--surface)";
        const rect = R.el("rect", { x, y, width: CW, height: CH, rx: 4, fill, stroke: isShare ? "none" : "var(--grid)", class: "hit" }, svg);
        const ink = isShare ? R.seqInk(q.med) : "var(--ink)";
        const txt = isShare ? (q.med < 0.01 && q.med > 0 ? (100 * q.med).toPrecision(2) + "%" : (100 * q.med).toFixed(1) + "%") : g3(q.med);
        R.text(svg, x + CW / 2, y + CH / 2 + 1, txt, { "text-anchor": "middle", style: `fill:${ink};font-size:13px;font-weight:650;pointer-events:none` });
        R.text(svg, x + CW / 2, y + CH / 2 + 14, `n ${q.n}`, { "text-anchor": "middle", style: `fill:${ink};font-size:9.5px;opacity:.85;pointer-events:none` });
        R.hover(rect, () => R.tipRows(`${R.esc(r.label)} · ${t}`, [["median [IQR]", qtxt(q)], ["worlds with reactions", q.n],
          ["layout", r.pub ? "–" : cst.layout === "both" ? "both" : LL[cst.layout]], ["worlds", cst.scope === "all" ? "all" : "survivors"]]));
        trows.push([r.label, t, q.n, isShare ? q.med.toFixed(4) : g3(q.med), q.n >= 4 ? (isShare ? q.q1.toFixed(4) : g3(q.q1)) : "–", q.n >= 4 ? (isShare ? q.q3.toFixed(4) : g3(q.q3)) : "–"]);
      });
    });
    const tbl = document.getElementById("c-table");
    tbl.innerHTML = "";
    R.tableView(tbl, "Table view", ["row", "class", "worlds with reactions", "median", "Q1", "Q3"], trows, [2, 3, 4, 5]);
  }
  const cc = document.getElementById("c-controls");
  R.seg(cc, "Worlds", [["alive", "Survivors"], ["all", "All worlds"]], cst.scope, (v) => { cst.scope = v; cdraw(); });
  R.seg(cc, "Layout", [["both", "Both"]].concat(M.layouts.map((l) => [l.k, l.label])), cst.layout, (v) => { cst.layout = v; cdraw(); });
  const cl = document.getElementById("c-legend");
  R.rampLegend(cl, "Median share");
  const n = document.createElement("div");
  n.className = "note";
  n.textContent = "Published runs: survivors only, layouts not applicable; their toggles were not recomputed at the 100k points.";
  cl.appendChild(n);
  cdraw();
})();
