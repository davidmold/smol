/* survival page (inlined into survival.html by build.py) */
(function () {
  const R = window.Report;
  const grid = R.data("grid"), conf = R.data("conf"), meta = R.data("meta");
  const FL = Object.fromEntries(meta.founders.map((f) => [f.k, f.label]));
  const LL = Object.fromEntries(meta.layouts.map((l) => [l.k, l.label]));

  /* ---------- 1. founder x I-R level ---------- */
  const st = { scope: "viable", layout: "both", added: "with" };
  const lvHost = document.getElementById("lv-chart");
  const lvTable = document.getElementById("lv-table");
  function lvCell(f, lv) {
    const sel = grid.filter((g) => g.f === f && g.lv === lv &&
      (st.layout === "both" || g.l === st.layout) &&
      (st.scope === "all" || g.v || (g.add && st.added === "with")));
    const s = (arr) => arr.reduce((p, g) => [p[0] + g.a, p[1] + g.n], [0, 0]);
    const [a, n] = s(sel);
    const conds = new Set(sel.map((g) => g.c));
    const tip = [["conditions", conds.size]];
    if (st.layout === "both")
      meta.layouts.forEach((l) => { const [aa, nn] = s(sel.filter((g) => g.l === l.k)); tip.push([l.label, `${aa} / ${nn} (${R.pct(aa, nn)})`]); });
    const inc = sel.reduce((p, g) => p + g.inc, 0);
    if (inc) tip.push(["worlds unfinished (excluded)", inc]);
    return { a, n, tip, empty: conds.size ? "no worlds" : "no conditions" };
  }
  function drawLv() {
    R.heatTable(lvHost, {
      rows: meta.founders.map((f) => ({ key: f.k, label: f.label })),
      cols: meta.levels.map((l) => ({ key: l, label: l })),
      cell: lvCell, cellW: 128, cellH: 50, labelW: 130,
      aria: "Share of worlds alive at 2M by founder and I–R level",
    });
    lvTable.innerHTML = "";
    const rows = [];
    meta.founders.forEach((f) => meta.levels.forEach((l) => { const c = lvCell(f.k, l); rows.push([f.label, l, c.a, c.n, R.pct(c.a, c.n)]); }));
    R.tableView(lvTable, "Table view", ["founder", "I–R level", "alive", "worlds", "share"], rows, [2, 3, 4]);
  }
  const lvc = document.getElementById("lv-controls");
  let addedCtl;
  const scopeCap = document.getElementById("lv-scope");
  const setScope = () => {
    const c = st.scope === "all" ? "All 81 conditions" : st.added === "with" ? "T1-viable conditions + those added after checking" : "T1-viable conditions";
    const l = st.layout === "both" ? "Both layouts" : LL[st.layout];
    scopeCap.innerHTML = ["Exploratory", "Batches 1–2 (20 seeds per layout)", c, l, "All worlds: alive at 2M"].map((x) => `<span>${R.esc(x)}</span>`).join("");
    addedCtl.querySelectorAll("button").forEach((b) => (b.disabled = st.scope === "all"));
    addedCtl.style.opacity = st.scope === "all" ? 0.45 : 1;
    addedCtl.title = st.scope === "all" ? "All 81 conditions already include the added ones" : "";
  };
  R.seg(lvc, "Conditions", [["viable", "T1-viable"], ["all", "All 81"]], st.scope, (v) => { st.scope = v; setScope(); drawLv(); });
  addedCtl = R.seg(lvc, "Added after checking (pi1 8, P16 4, S16 6)", [["with", "Include"], ["without", "Leave out"]], st.added, (v) => { st.added = v; setScope(); drawLv(); });
  R.seg(lvc, "Layout", [["both", "Both"]].concat(meta.layouts.map((l) => [l.k, l.label])), st.layout, (v) => { st.layout = v; setScope(); drawLv(); });
  setScope();
  R.rampLegend(document.getElementById("lv-legend"), "Share alive at 2M");
  const lvNote = document.createElement("div");
  lvNote.className = "note";
  lvNote.textContent = "Hover a cell for the layout split. An empty cell: the founder has no condition at that level in this selection.";
  document.getElementById("lv-legend").appendChild(lvNote);
  drawLv();

  /* ---------- 2. founder x condition grid ---------- */
  const key = (g) => `${g.f}|${g.l}|${g.c}`;
  const G = Object.fromEntries(grid.map((g) => [key(g), g]));
  const CS = 24, GAP = 1, PAD = 26, LBL = 46, HEAD = 44;
  const panelW = LBL + 9 * (CS + GAP), panelH = HEAD + 9 * (CS + GAP);
  const LEFT = 30;
  const gst = { show: "count", layout: "W1" };
  /* one layout: founders in 3 columns x 2 rows (readable without zooming); both: founders across, layouts down */
  function geometry() {
    const lays = gst.layout === "both" ? meta.layouts : meta.layouts.filter((l) => l.k === gst.layout);
    const cols = gst.layout === "both" ? meta.founders.length : 3;
    const rowsPerLayout = Math.ceil(meta.founders.length / cols);
    const nRows = lays.length * rowsPerLayout;
    return { lays, cols, rowsPerLayout,
      W: LEFT + cols * panelW + (cols - 1) * PAD + 10, H: nRows * panelH + (nRows - 1) * PAD + 20 };
  }
  const wrap = document.getElementById("grid-wrap");
  const svg = R.el("svg", { preserveAspectRatio: "xMidYMid meet", role: "img", "aria-label": "Survival in every founder, layout and condition" }, wrap);
  const panels = [];
  const rowsIR = [], colsWF = [];
  for (const i of "012") for (const r of "012") rowsIR.push(`I${i}R${r}`);
  for (const w of "012") for (const f of "012") colsWF.push(`W${w}F${f}`);
  const cellLayer = R.el("g", {}, svg);
  function drawGrid() {
    cellLayer.innerHTML = "";
    panels.length = 0;
    const geo = geometry();
    geo.lays.forEach((l, li) => meta.founders.forEach((f, fIdx) => {
      const fi = fIdx % geo.cols, row = li * geo.rowsPerLayout + Math.floor(fIdx / geo.cols);
      const x0 = LEFT + fi * (panelW + PAD), y0 = 10 + row * (panelH + PAD);
      panels.push({ label: `${f.label} · ${l.label}`, x: x0, y: y0, w: panelW, h: panelH });
      const g = R.el("g", {}, cellLayer);
      if (fi === 0) R.text(g, 14, y0 + HEAD + 4.5 * (CS + GAP), l.label, { "text-anchor": "middle", class: "ttl", transform: `rotate(-90 14 ${y0 + HEAD + 4.5 * (CS + GAP)})` });
      R.text(g, x0 + LBL, y0 + 14, f.label, { style: "font-size:15px;font-weight:650" });
      R.text(g, x0 + panelW, y0 + 14, l.label.split(" ")[0], { class: "tick", "text-anchor": "end" });
      colsWF.forEach((c, j) => {
        const t = R.text(g, x0 + LBL + j * (CS + GAP) + CS / 2, y0 + HEAD - 6, c, { class: "tick", "text-anchor": "middle", style: "font-size:7.5px" });
      });
      rowsIR.forEach((rr, i) => {
        R.text(g, x0 + LBL - 5, y0 + HEAD + i * (CS + GAP) + CS / 2 + 3, rr, { class: "tick", "text-anchor": "end", style: "font-size:9px" });
        colsWF.forEach((cc, j) => {
          const d = G[`${f.k}|${l.k}|${rr}${cc}`];
          const x = x0 + LBL + j * (CS + GAP), y = y0 + HEAD + i * (CS + GAP);
          if (!d || !d.n) {
            R.el("rect", { x, y, width: CS, height: CS, fill: "none", stroke: "var(--grid)", "stroke-dasharray": "2 2" }, g);
            const r = R.el("rect", { x, y, width: CS, height: CS, fill: "transparent", class: "hit" }, g);
            R.hover(r, () => R.tipRows(`${f.label} · ${rr}${cc}`, [["layout", l.label], ["worlds finished", 0], ["unfinished / not run", d ? d.inc : "–"]]));
            return;
          }
          const fr = d.a / d.n;
          const r = R.el("rect", { x, y, width: CS, height: CS, rx: 2, fill: R.seqFill(fr), class: "hit" }, g);
          const ink = R.seqInk(fr);
          const lab = gst.show === "count" ? String(d.a) : gst.show === "level" ? meta.levelCode[d.lv] : "";
          if (lab) R.text(g, x + CS / 2, y + CS / 2 + 3.5, lab, { "text-anchor": "middle", style: `fill:${ink};font-size:9.5px;font-variant-numeric:tabular-nums;pointer-events:none` });
          if (d.v) R.el("circle", { cx: x + CS - 4, cy: y + 4, r: 1.9, fill: ink, "pointer-events": "none" }, g);
          if (d.add) R.el("circle", { cx: x + CS - 4.5, cy: y + 4.5, r: 2.4, fill: "none", stroke: ink, "stroke-width": 1, "pointer-events": "none" }, g);
          R.hover(r, () => {
            const rows = [["layout", l.label], ["alive / worlds", `${d.a} / ${d.n} (${R.pct(d.a, d.n)})`], ["I–R level", d.lv],
              ["T1-viable", d.v ? "yes" : d.add ? "no (added after checking)" : "no"]];
            if (d.mut) rows.push(["carried by", "a screen-passing ^ point mutant"]);
            if (d.med !== null) rows.push(["median extinction step", R.fmt(d.med)], ["latest extinction step", R.fmt(d.max)]);
            if (d.inc) rows.push(["unfinished / not run", d.inc]);
            return R.tipRows(`${f.label} · ${rr}${cc}`, rows);
          });
        });
      });
    }));
  }
  drawGrid();
  const fitHeight = () => { const g = geometry(); wrap.style.height = Math.max(380, Math.round(wrap.clientWidth * g.H / g.W) + 8) + "px"; return g; };
  const g0 = fitHeight();
  const zoom = R.zoomable(wrap, svg, g0.W, g0.H);
  const gc = document.getElementById("grid-controls");
  R.seg(gc, "Layout", meta.layouts.map((l) => [l.k, l.label]).concat([["both", "Both"]]), gst.layout, (v) => {
    gst.layout = v; drawGrid(); const g = fitHeight(); zoom.resize(g.W, g.H); fillPanels();
  });
  R.seg(gc, "Cell text", [["count", "Alive count"], ["level", "I–R level"], ["none", "None"]], gst.show, (v) => { gst.show = v; drawGrid(); });
  const zb = document.createElement("span");
  zb.innerHTML = '<span class="ctl-label">Zoom</span>';
  [["−", () => zoom.zoom(1.4)], ["+", () => zoom.zoom(1 / 1.4)], ["Fit", () => zoom.fit()]].forEach(([t, fn]) => {
    const b = document.createElement("button");
    b.className = "btn"; b.type = "button"; b.textContent = t; b.style.marginRight = "4px";
    b.addEventListener("click", fn);
    zb.appendChild(b);
  });
  gc.appendChild(zb);
  const sel = document.createElement("select");
  sel.className = "btn";
  const fillPanels = () => { sel.innerHTML = '<option value="">Go to panel…</option>' + panels.map((p, i) => `<option value="${i}">${R.esc(p.label)}</option>`).join(""); };
  fillPanels();
  sel.addEventListener("change", () => { const p = panels[+sel.value]; if (p) zoom.focus(p.x, p.y, p.w, p.h); });
  gc.appendChild(sel);
  const gl = document.getElementById("grid-legend");
  R.rampLegend(gl, "Share alive at 2M");
  const k = document.createElement("div");
  k.className = "legend";
  k.innerHTML = `<span><svg width="10" height="10"><circle cx="5" cy="5" r="2.2" fill="currentColor"/></svg> T1-viable</span>
    <span><svg width="10" height="10"><circle cx="5" cy="5" r="3" fill="none" stroke="currentColor"/></svg> added after checking (screen failed; pi1 8, P16 4, S16 6)</span>
        <span>I–R codes: ${meta.levels.map((l) => `${meta.levelCode[l]} = ${l}`).join(", ")}</span>`;
  gl.appendChild(k);
  R.tableView(document.getElementById("grid-table"), `Table view (all ${R.fmt(grid.length)} cells)`,
    ["founder", "layout", "condition", "I–R level", "T1-viable", "alive", "worlds", "median extinction step"],
    grid.map((g) => [FL[g.f], LL[g.l], g.c, g.lv, g.v ? "yes" : g.add ? (g.mut ? "added (^ mutant)" : "added") : "no", g.a, g.n, g.med === null ? "–" : R.fmt(g.med)]),
    [5, 6, 7]);

  /* ---------- 3. confirmatory ---------- */
  const cst = { layout: "both" };
  const cconds = ["I2R0W2F2", "I2R1W2F2", "I0R1W2F2", "I2R2W2F2"];
  const cf = ["orig", "sr4", "P16", "S16"];
  function cfCell(f, c) {
    const sel = conf.filter((x) => x.f === f && x.c === c && (cst.layout === "both" || x.l === cst.layout));
    if (!sel.length) return { a: 0, n: 0, empty: "not run" };
    const a = sel.reduce((p, x) => p + x.a, 0), n = sel.reduce((p, x) => p + x.n, 0);
    const tip = [["I–R level", sel[0].lv]];
    if (cst.layout === "both") sel.forEach((x) => tip.push([LL[x.l], `${x.a} / ${x.n}`]));
    sel.forEach((x) => { if (x.med !== null) tip.push([`median extinction, ${LL[x.l]}`, R.fmt(x.med)]); });
    return { a, n, tip };
  }
  function drawCf() {
    R.heatTable(document.getElementById("cf-chart"), {
      rows: cf.map((f) => ({ key: f, label: FL[f] })),
      cols: cconds.map((c) => ({ key: c, label: c, sub: { I2R0W2F2: "R on partner", I2R1W2F2: "R on own strand", I0R1W2F2: "I on partner, R own", I2R2W2F2: "standard" }[c] })),
      cell: cfCell, cellW: 140, cellH: 50, labelW: 80, aria: "Confirmatory survival",
    });
    const t = document.getElementById("cf-table");
    t.innerHTML = "";
    R.tableView(t, "Table view", ["founder", "layout", "condition", "I–R level", "alive", "worlds", "median extinction step"],
      conf.map((x) => [FL[x.f], LL[x.l], x.c, x.lv, x.a, x.n, x.med === null ? "–" : R.fmt(x.med)]), [4, 5, 6]);
  }
  R.seg(document.getElementById("cf-controls"), "Layout", [["both", "Both"]].concat(meta.layouts.map((l) => [l.k, l.label])), cst.layout, (v) => { cst.layout = v; drawCf(); });
  drawCf();
})();
