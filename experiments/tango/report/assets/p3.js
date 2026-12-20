/* page 3, Deaths (inlined into deaths.html by pages/p3_deaths.py) */
(function () {
  const R = window.Report;
  const T = R.data("timing"), RM = R.data("rmix"), ARMS = R.data("arms");

  /* ---------- shared: log-step axis ---------- */
  const LO = Math.log10(4000), HI = Math.log10(2.1e6), BW = 0.1;
  const TICKS = [[1e4, "10k"], [1e5, "100k"], [1e6, "1M"], [2e6, "2M"]];
  const median = (v) => { const s = [...v].sort((a, b) => a - b), n = s.length; return n ? (n % 2 ? s[(n - 1) / 2] : (s[n / 2 - 1] + s[n / 2]) / 2) : null; };
  const quant = (v, q) => { const s = [...v].sort((a, b) => a - b); if (!s.length) return null; const i = (s.length - 1) * q, lo = Math.floor(i); return s[lo] + (s[Math.min(lo + 1, s.length - 1)] - s[lo]) * (i - lo); };

  /* ---------- 1. extinction timing, small multiples ---------- */
  const st = { set: 0, scope: "viable", level: "all", layout: 0 };
  const inScope = (f, c) => st.set === 1 || st.scope === "all" || T.vb[f][c] > 0;
  const keep = (src, f, l, c) => src === st.set && inScope(f, c) && (st.level === "all" || T.levels[T.lv[f][c]] === st.level) && (!st.layout || l === st.layout);
  const host = document.getElementById("ext-panels");
  const nb = Math.ceil((HI - LO) / BW);

  function panel(fi) {
    const f = T.founders[fi];
    const steps = T.ext.filter((e) => e[1] === fi && keep(e[0], e[1], e[2], e[3])).map((e) => e[4]);
    let alive = 0, worlds = 0;
    const conds = new Set();
    T.cells.forEach(([src, ff, l, c, a, x]) => { if (ff === fi && keep(src, ff, l, c)) { alive += a; worlds += a + x; conds.add(c); } });
    const div = document.createElement("div");
    const med = median(steps);
    div.innerHTML = `<div class="ptitle">${R.esc(f.label)}</div><div class="psub">${worlds ? `extinct ${R.fmt(steps.length)} of ${R.fmt(worlds)} worlds (${conds.size} conditions)` + (med !== null ? ` · median ${R.fmt(Math.round(med))} (dashed)` : "") + ` · alive at 2M ${R.fmt(alive)}` : "no worlds in this selection"}</div>`;
    host.appendChild(div);
    if (!worlds) return { f, steps, alive, worlds };
    const W = 380, H = 150, ml = 34, mr = 8, mt = 8, mb = 22, pw = W - ml - mr, ph = H - mt - mb;
    const svg = R.el("svg", { viewBox: `0 0 ${W} ${H}`, width: W, height: H, role: "img", "aria-label": `Extinction steps, ${f.label}` }, div);
    const bins = new Array(nb).fill(0);
    steps.forEach((s) => { const b = Math.min(nb - 1, Math.max(0, Math.floor((Math.log10(s) - LO) / BW))); bins[b]++; });
    const ymax = Math.max(1, ...bins);
    const X = (lg) => ml + ((lg - LO) / (HI - LO)) * pw, Y = (v) => mt + ph - (v / ymax) * ph;
    [0, ymax].forEach((v) => {
      R.el("line", { x1: ml, x2: W - mr, y1: Y(v), y2: Y(v), stroke: v ? "var(--grid)" : "var(--axis)" }, svg);
      R.text(svg, ml - 4, Y(v) + 4, R.fmt(v), { class: "tick", "text-anchor": "end" });
    });
    TICKS.forEach(([v, t]) => { const x = X(Math.log10(v)); R.el("line", { x1: x, x2: x, y1: mt + ph, y2: mt + ph + 4, stroke: "var(--axis)" }, svg); R.text(svg, x, H - 6, t, { class: "tick", "text-anchor": "middle" }); });
    const bw = (BW / (HI - LO)) * pw;
    bins.forEach((v, i) => {
      if (!v) return;
      const x = X(LO + i * BW), y = Y(v);
      const r = R.el("rect", { x: x + 1, y, width: Math.max(1, bw - 2), height: mt + ph - y, rx: 1.5, fill: "var(--s1)", class: "hit" }, svg);
      const a = Math.round(10 ** (LO + i * BW)), b = Math.round(10 ** (LO + (i + 1) * BW));
      R.hover(r, () => R.tipRows(`${R.esc(f.label)}: steps ${R.fmt(a)}–${R.fmt(b)}`, [["extinct worlds", v], ["share of this panel's extinct", R.pct(v, steps.length)]]));
    });
    if (med !== null) {
      const x = X(Math.log10(med));
      R.el("line", { x1: x, x2: x, y1: mt, y2: mt + ph, stroke: "var(--ink)", "stroke-dasharray": "3 3", "stroke-width": 1 }, svg);
    }
    return { f, steps, alive, worlds };
  }
  const tableHost = document.getElementById("ext-table");
  const scopeHost = document.getElementById("ext-scope");
  function drawScope() {
    const parts = ["Exploratory", st.set ? "Confirmatory runs" : "Batches 1–2",
      st.set ? "Confirmatory conditions" : st.scope === "all" ? "All 81 conditions" : "T1-viable + added after checking",
      "Extinct worlds (alive counted in the totals)",
      st.level === "all" ? "All founder in-vitro I–R levels" : `Founder's in-vitro I–R level: ${st.level}`,
      st.layout ? T.layouts.find((l) => l.k === st.layout).label : "Both layouts"];
    scopeHost.innerHTML = `<div class="scope" aria-label="scope">${parts.map((p) => `<span>${R.esc(p)}</span>`).join("")}</div>`;
    if (condCtl) condCtl.classList.toggle("seg-off", st.set === 1);
  }
  let condCtl = null;
  function draw() {
    drawScope();
    host.innerHTML = "";
    const stats = T.founders.map((_, i) => panel(i));
    tableHost.innerHTML = "";
    R.tableView(tableHost, "Table view", ["founder", "worlds", "alive at 2M", "extinct", "min", "25%", "median", "75%", "max"],
      stats.map((s) => [s.f.label, s.worlds, s.alive, s.steps.length].concat(s.steps.length ? [Math.min(...s.steps), Math.round(quant(s.steps, 0.25)), Math.round(median(s.steps)), Math.round(quant(s.steps, 0.75)), Math.max(...s.steps)].map(R.fmt) : ["–", "–", "–", "–", "–"])),
      [1, 2, 3, 4, 5, 6, 7, 8]);
  }
  const c = document.getElementById("ext-controls");
  R.seg(c, "Runs", [[0, "Batches 1–2"], [1, "Confirmatory"]], st.set, (v) => { st.set = v; draw(); });
  condCtl = R.seg(c, "Conditions", [["viable", "T1-viable + added"], ["all", "All 81"]], st.scope, (v) => { st.scope = v; draw(); });
  R.seg(c, "Founder's in-vitro I–R level", [["all", "All"]].concat(T.levels.map((l) => [l, l])), st.level, (v) => { st.level = v; draw(); });
  R.seg(c, "Layout", [[0, "Both"]].concat(T.layouts.map((l) => [l.k, l.label])), st.layout, (v) => { st.layout = v; draw(); });
  draw();

  /* ---------- 1b. extinction step by condition (batches 1-2; analysed set, T1-viable only, or all 81) ---------- */
  (function () {
    const LCOL = { 1: "var(--s1)", 3: "var(--s2)" };
    const bs = { f: 0, layout: 0, sort: "cond", scope: "analysed" };
    const MARK = { 0: "×", 1: "●", 2: "○", 3: "○^" };
    const STATUS = { 0: "screen failed; not analysed", 1: "screen passed (T1-viable)", 2: "screen failed; added after checking",
      3: "screen failed; added after checking; carried by a screen-passing ^ point mutant" };
    const SCOPE = { analysed: "Analysed set: T1-viable + added after checking (pi1 8, P16 4, S16 6)", viable: "T1-viable only", all: "All 81 conditions" };
    const hostC = document.getElementById("bc-chart"), tabC = document.getElementById("bc-table");
    const lo = Math.log10(3000), hi = Math.log10(2.1e6);
    const ticks = [[1e4, "10k"], [3e4, "30k"], [1e5, "100k"], [3e5, "300k"], [1e6, "1M"], [2e6, "2M"]];
    const lname = (l) => T.layouts.find((x) => x.k === l).label;
    document.getElementById("bc-legend").innerHTML = `<div class="p5-legend" style="display:flex;gap:16px;font-size:12.5px;color:var(--ink-2);margin:6px 0">${T.layouts.map((l) => `<span><svg width="10" height="10" style="vertical-align:middle"><circle cx="5" cy="5" r="4" fill="${LCOL[l.k]}"/></svg> ${R.esc(l.label)}</span>`).join("")}<span><svg width="22" height="10" style="vertical-align:middle"><rect x="1" y="1" width="20" height="8" rx="2" fill="none" stroke="var(--ink-2)" stroke-width="1.5"/><line x1="11" x2="11" y1="0" y2="10" stroke="var(--ink)" stroke-width="2.5"/></svg> quartiles, median</span><span>T1 screen: ● passed · ○ failed, added after checking · ○^ added, carried by a ^ point mutant · × failed, not analysed</span></div>`;
    function rows() {
      const fi = bs.f, out = [];
      T.conds.forEach((c, ci) => {
        const vb = T.vb[fi][ci];
        if (bs.scope === "viable" ? vb !== 1 : bs.scope === "analysed" ? vb === 0 : false) return;
        const lays = bs.layout ? [bs.layout] : [1, 3];
        let n = 0;
        T.cells.forEach(([src, ff, l, cc, a, x]) => { if (src === 0 && ff === fi && cc === ci && lays.includes(l)) n += a + x; });
        const ex = T.ext.filter((e) => e[0] === 0 && e[1] === fi && e[3] === ci && lays.includes(e[2]));
        const st = ex.map((e) => e[4]);
        out.push({ c, ci, n, ex, st, med: median(st), q1: quant(st, 0.25), q3: quant(st, 0.75), lv: T.levels[T.lv[fi][ci]], vb });
      });
      if (bs.sort === "med") out.sort((a, b) => (a.med === null) - (b.med === null) || a.med - b.med || a.c.localeCompare(b.c));
      return out;
    }
    function draw() {
      const rs = rows(), f = T.founders[bs.f];
      document.getElementById("bc-scope").innerHTML = `<div class="scope" aria-label="scope">${["Exploratory", "Batches 1–2", SCOPE[bs.scope],
        "Extinct worlds (alive counted in the totals)", bs.layout ? lname(bs.layout) : "Both layouts", "0–2M steps"].map((p) => `<span>${R.esc(p)}</span>`).join("")}</div>`;
      hostC.innerHTML = "";
      const W = 820, ml = 150, mr = 92, mt = 8, rh = 22, mb = 26, pw = W - ml - mr, H = mt + rs.length * rh + mb;
      const svg = R.el("svg", { viewBox: `0 0 ${W} ${H}`, width: W, height: H, role: "img", "aria-label": `Extinction step by condition, ${f.label}` }, hostC);
      const X = (s) => ml + ((Math.log10(s) - lo) / (hi - lo)) * pw, Yr = (i) => mt + i * rh + rh / 2;
      ticks.forEach(([v, t]) => {
        const x = X(v);
        R.el("line", { x1: x, x2: x, y1: mt, y2: H - mb, stroke: "var(--grid)", "stroke-dasharray": "2 3" }, svg);
        R.text(svg, x, H - 8, t, { class: "tick", "text-anchor": "middle" });
      });
      rs.forEach((r, i) => {
        const y = Yr(i);
        R.el("line", { x1: ml, x2: W - mr, y1: y, y2: y, stroke: "var(--grid)" }, svg);
        const lab = R.text(svg, ml - 30, y + 4, r.c, { class: "tick hit", "text-anchor": "end" });
        R.text(svg, ml - 26, y + 4, MARK[r.vb], { class: "tick", "text-anchor": "start" });
        R.text(svg, W - mr + 8, y + 4, `${r.st.length} / ${r.n} extinct`, { class: "tick" });
        R.hover(lab, () => R.tipRows(`${R.esc(f.label)} ${r.c}`, [["in-vitro I–R level", r.lv], ["T1 screen", STATUS[r.vb]]]
          .concat([["worlds", r.n], ["extinct", r.st.length]]).concat(r.st.length ? [["min", R.fmt(Math.min(...r.st))], ["25%", R.fmt(Math.round(r.q1))], ["median", R.fmt(Math.round(r.med))], ["75%", R.fmt(Math.round(r.q3))], ["max", R.fmt(Math.max(...r.st))]] : [])));
        [...r.ex].sort((a, b) => a[4] - b[4]).forEach((e, j) => {
          const dot = R.el("circle", { cx: X(e[4]), cy: y + ((j % 3) - 1) * 4, r: 4, fill: LCOL[e[2]], stroke: "var(--surface)", "stroke-width": 2, class: "hit" }, svg);
          R.hover(dot, () => R.tipRows(`${R.esc(f.label)} ${r.c} ${R.esc(lname(e[2]))} seed ${R.esc(e[5])}`, [["extinction step", R.fmt(e[4])]]));
        });
        if (r.st.length >= 4) {
          R.el("rect", { x: X(r.q1), y: y - 8, width: Math.max(2, X(r.q3) - X(r.q1)), height: 16, rx: 3, fill: "none", stroke: "var(--ink-2)", "stroke-width": 1.5, "pointer-events": "none" }, svg);
          R.el("line", { x1: X(r.med), x2: X(r.med), y1: y - 10, y2: y + 10, stroke: "var(--ink)", "stroke-width": 2.5, "pointer-events": "none" }, svg);
        }
      });
      tabC.innerHTML = "";
      R.tableView(tabC, `Table view (${f.label}, ${rs.length} conditions)`, ["condition", "T1 screen", "I–R level", "worlds", "extinct", "min", "25%", "median", "75%", "max"],
        rs.map((r) => [r.c, STATUS[r.vb], r.lv, r.n, r.st.length].concat(r.st.length ? [Math.min(...r.st), Math.round(r.q1), Math.round(r.med), Math.round(r.q3), Math.max(...r.st)].map(R.fmt) : ["–", "–", "–", "–", "–"])),
        [3, 4, 5, 6, 7, 8, 9]);
    }
    const cc = document.getElementById("bc-controls");
    R.seg(cc, "Founder", T.founders.map((f, i) => [i, f.label]), bs.f, (v) => { bs.f = v; draw(); });
    R.seg(cc, "Conditions", [["analysed", "Analysed (T1-viable + added)"], ["viable", "T1-viable only"], ["all", "All 81"]], bs.scope, (v) => { bs.scope = v; draw(); });
    R.seg(cc, "Layout", [[0, "Both"]].concat(T.layouts.map((l) => [l.k, l.label])), bs.layout, (v) => { bs.layout = v; draw(); });
    R.seg(cc, "Sort", [["cond", "Condition"], ["med", "Median extinction step"]], bs.sort, (v) => { bs.sort = v; draw(); });
    draw();
  })();

  /* ---------- 2. boom panels: one founder at a time ---------- */
  const show = (k) => document.querySelectorAll(".boom-arm").forEach((d) => (d.hidden = d.getAttribute("data-arm") !== k));
  R.seg(document.getElementById("boom-controls"), "Founder", ARMS.map((a) => [a.k, a.label]), ARMS[0].k, show);
  show(ARMS[0].k);

  /* ---------- 3. orig first pass: extinction steps of the 45 extinct worlds ---------- */
  (function () {
    const hostR = document.getElementById("rmix-chart");
    const W = 780, H = 150, ml = 140, mr = 20, mt = 10, mb = 24, pw = W - ml - mr;
    const lo = Math.log10(3e4), hi = Math.log10(2e6);
    const svg = R.el("svg", { viewBox: `0 0 ${W} ${H}`, width: W, height: H, role: "img", "aria-label": "Extinction step of the 45 extinct worlds, by R-mixed call" }, hostR);
    const X = (s) => ml + ((Math.log10(s) - lo) / (hi - lo)) * pw;
    const rows = [["yes", "R-mixed"], ["no", "not R-mixed"]];
    const rowY = (i) => mt + 22 + i * 46;
    rows.forEach(([k, lab], i) => {
      R.el("line", { x1: ml, x2: W - mr, y1: rowY(i), y2: rowY(i), stroke: "var(--grid)" }, svg);
      R.text(svg, ml - 10, rowY(i) + 4, `${lab} (${RM.filter((d) => d.y === k).length})`, { class: "tick", "text-anchor": "end" });
    });
    [[5e4, "50k"], [1e5, "100k"], [2e5, "200k"], [5e5, "500k"], [1e6, "1M"], [2e6, "2M"]].forEach(([v, t]) => {
      const x = X(v);
      R.el("line", { x1: x, x2: x, y1: mt, y2: H - mb, stroke: "var(--grid)" }, svg);
      R.text(svg, x, H - 6, t, { class: "tick", "text-anchor": "middle" });
    });
    const order = [...RM].sort((a, b) => a.t - b.t);
    order.forEach((d, j) => {
      const i = d.y === "yes" ? 0 : 1;
      const jit = ((j * 7) % 5 - 2) * 4;
      const dot = R.el("circle", { cx: X(d.t), cy: rowY(i) + jit, r: 5, fill: "var(--s1)", stroke: "var(--surface)", "stroke-width": 2, class: "hit" }, svg);
      R.hover(dot, () => R.tipRows(R.esc(d.w), [["extinction step", R.fmt(d.t)], ["R-mixed", d.y], ["dominant class", d.c], ["firstpass share of copies", d.fp.toFixed(2)], ["executors listed", d.nx], ["window", d.win]]));
    });
    R.tableView(document.getElementById("rmix-table"), "Table view (45 extinct worlds)", ["world", "extinction step", "R-mixed", "dominant class", "firstpass share", "window"],
      order.map((d) => [d.w, R.fmt(d.t), d.y, d.c, d.fp.toFixed(3), d.win]), [1, 4]);
  })();

  /* ---------- 4. time-matched: survivors' R-mixed share by window, extinct worlds' calls below ---------- */
  (function () {
    const M = R.data("rmixMatched");
    const host = document.getElementById("rmix-matched-chart");
    const W = 780, ml = 140, mr = 20, mt = 12, ph = 150, gap = 26, rowH = 24, mb = 26;
    const H = mt + ph + gap + 2 * rowH + mb, pw = W - ml - mr;
    const lo = Math.log10(2e4), hi = Math.log10(2.1e6);
    const X = (s) => ml + ((Math.log10(s) - lo) / (hi - lo)) * pw, Y = (v) => mt + ph - v * ph;
    const svg = R.el("svg", { viewBox: `0 0 ${W} ${H}`, width: W, height: H, role: "img", "aria-label": "Survivors' R-mixed share by window, and the extinct worlds' calls" }, host);
    [0, 0.25, 0.5, 0.75, 1].forEach((v) => {
      R.el("line", { x1: ml, x2: W - mr, y1: Y(v), y2: Y(v), stroke: v ? "var(--grid)" : "var(--axis)" }, svg);
      R.text(svg, ml - 8, Y(v) + 4, String(v), { class: "tick", "text-anchor": "end" });
    });
    R.text(svg, ml - 36, mt + ph / 2 - 8, "survivors", { class: "ttl", "text-anchor": "end" });
    R.text(svg, ml - 36, mt + ph / 2 + 8, "R-mixed share", { class: "tick", "text-anchor": "end" });
    const stripY = (i) => mt + ph + gap + i * rowH + rowH / 2;
    [["yes", "extinct, R-mixed"], ["no", "extinct, not"]].forEach(([k, lab], i) => {
      R.el("line", { x1: ml, x2: W - mr, y1: stripY(i), y2: stripY(i), stroke: "var(--grid)" }, svg);
      R.text(svg, ml - 8, stripY(i) + 4, `${lab} (${M.dead.filter((d) => d.y === k).length})`, { class: "tick", "text-anchor": "end" });
    });
    [[3e4, "30k"], [1e5, "100k"], [3e5, "300k"], [1e6, "1M"], [2e6, "2M"]].forEach(([v, t]) => {
      const x = X(v);
      R.el("line", { x1: x, x2: x, y1: mt, y2: H - mb, stroke: "var(--grid)", "stroke-dasharray": "2 3" }, svg);
      R.text(svg, x, H - 8, t, { class: "tick", "text-anchor": "middle" });
    });
    const pts = M.surv.map((r) => [X(r.end), Y(r.sy / r.sm)]);
    R.el("polyline", { points: pts.map((p) => p.join(",")).join(" "), fill: "none", stroke: "var(--s1)", "stroke-width": 2 }, svg);
    M.surv.forEach((r, i) => {
      const c = R.el("circle", { cx: pts[i][0], cy: pts[i][1], r: 4.5, fill: "var(--s1)", stroke: "var(--surface)", "stroke-width": 2, class: "hit" }, svg);
      R.hover(c, () => R.tipRows(`window ${R.esc(r.win)}`, [["survivors R-mixed", `${r.sy} / ${r.sm} (${R.pct(r.sy, r.sm)})`]].concat(r.dn ? [["extinct worlds in this window", r.dn], ["of them R-mixed", r.dy]] : [["extinct worlds in this window", "none (primary survivor window)"]])));
    });
    const seen = {};
    [...M.dead].sort((a, b) => a.end - b.end).forEach((d) => {
      const i = d.y === "yes" ? 0 : 1, k = `${i}|${d.end}`, n = (seen[k] = (seen[k] || 0) + 1) - 1;
      const dot = R.el("circle", { cx: X(d.end) + n * 5 - (n ? 0 : 0), cy: stripY(i), r: 4.5, fill: d.y === "yes" ? "var(--s2)" : "var(--surface)", stroke: "var(--s2)", "stroke-width": 1.8, class: "hit" }, svg);
      const sv = M.surv.find((r) => r.end === d.end);
      R.hover(dot, () => R.tipRows(R.esc(d.w), [["R-mixed", d.y], ["window ends", R.fmt(d.end)], ["extinction step", R.fmt(d.t)], ["survivors R-mixed in this window", sv ? `${sv.sy} / ${sv.sm}` : "–"]]));
    });
    R.tableView(document.getElementById("rmix-matched-table"), "Table view (29 windows + 2M)", ["window", "extinct worlds", "extinct R-mixed", "survivors measured", "survivors R-mixed", "survivor share"],
      M.surv.map((r) => [r.win, r.dn, r.dy, r.sm, r.sy, R.pct(r.sy, r.sm)]), [1, 2, 3, 4, 5]);
  })();
})();
