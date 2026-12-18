/* page 7, Observations (inlined into observations.html by build.py) */
(function () {
  const R = window.Report;
  const strand = R.data("strand"), survey = R.data("survey");

  /* horizontal 100% stacked bars; segs: [{label, color}], rows: [{label, vals:[...], extra:[[k,v]]}] */
  function stackBars(host, rows, segs, opt) {
    host.innerHTML = "";
    const lw = opt.labelW || 120, bw = opt.barW || 360, bh = opt.barH || 18, gap = opt.gap || 6, top = 20;
    const W = lw + bw + 60, H = top + rows.length * (bh + gap) + 4;
    const svg = R.el("svg", { viewBox: `0 0 ${W} ${H}`, width: W, height: H, role: "img", "aria-label": opt.aria || "" }, host);
    [0, 0.5, 1].forEach((t) => {
      R.el("line", { x1: lw + t * bw, x2: lw + t * bw, y1: top - 4, y2: H - 2, stroke: "var(--grid)" }, svg);
      R.text(svg, lw + t * bw, top - 8, t === 0 ? "0" : t === 1 ? "1" : "0.5", { class: "tick", "text-anchor": "middle" });
    });
    rows.forEach((r, i) => {
      const y = top + i * (bh + gap);
      R.text(svg, lw - 8, y + bh / 2 + 4, r.label, { "text-anchor": "end", style: `font-size:${opt.font || 12}px` });
      let x = lw;
      // drawn at face value (no rescaling); opt.rest adds a neutral segment for 1 − sum when the shares fall short
      const sum = r.vals.reduce((a, b) => a + b, 0);
      const vals = opt.rest && sum < 0.9995 ? r.vals.concat([1 - sum]) : r.vals;
      const segsR = opt.rest ? segs.concat([opt.rest]) : segs;
      vals.forEach((v, j) => {
        const w = Math.min(v, Math.max(0, 1 - (x - lw) / bw)) * bw;
        if (w <= 0) return;
        // 2px surface gap between adjacent segments
        const rect = R.el("rect", { x: x + (j ? 1 : 0), y, width: Math.max(0.6, w - (j ? 1 : 0)), height: bh, fill: segsR[j].color, class: "hit" }, svg);
        R.hover(rect, () => R.tipRows(R.esc(r.label), vals.map((vv, k) => [`${k === j ? "▸ " : ""}${segsR[k].label}`, vv.toFixed(3)]).concat(r.extra || [])));
        x += w;
      });
    });
    return svg;
  }
  function legend(host, segs) {
    const d = document.createElement("div");
    d.className = "legend";
    d.innerHTML = segs.map((s) => `<span><svg width="12" height="12"><rect width="12" height="12" rx="2" fill="${s.color}"/></svg> ${R.esc(s.label)}</span>`).join("");
    host.appendChild(d);
  }

  /* P16 / orig / S16 strand use */
  const RS = [{ label: "a: active", color: "var(--s1)" }, { label: "p: passive", color: "var(--s2)" }, { label: "m: both", color: "var(--s3)" }];
  const IS = RS.concat([{ label: "–: no copy instruction", color: "var(--s4)" }]);
  const REST = { label: "not allocated in the source table", color: "var(--axis)" };
  const extra = (s) => [["survivors", s.worlds], ["exact copies", R.fmt(s.copies)], ["main levels", R.esc(s.main)], ["founder in vitro", s.founder]];
  stackBars(document.getElementById("r-chart"), strand.map((s) => ({ label: s.f, vals: s.R, extra: extra(s) })), RS, { aria: "R strand shares", rest: REST });
  stackBars(document.getElementById("i-chart"), strand.map((s) => ({ label: s.f, vals: s.I, extra: extra(s) })), IS, { aria: "I strand shares" });
  legend(document.getElementById("strand-legend"), IS.concat([REST]));
  R.tableView(document.getElementById("strand-table"), "Table view",
    ["founder", "survivors", "exact copies", "R a / p / m", "I a / p / m / –", "main I–R levels", "founder in vitro"],
    strand.map((s) => [s.f, s.worlds, R.fmt(s.copies), s.R.map((v) => v.toFixed(3)).join(" / "), s.I.map((v) => v.toFixed(3)).join(" / "), s.main, s.founder]),
    [1, 2]);

  /* rmix survey of the 35 orig standard survivors */
  const SS = [{ label: "partner-copiers", color: "var(--s1)" }, { label: "self-copiers", color: "var(--s2)" }, { label: "cut releases", color: "var(--s3)" }];
  stackBars(document.getElementById("survey-chart"),
    survey.map((r) => ({
      label: r.w, vals: [r.pas, r.act, r.cut],
      extra: [["call", r.call], ["executors listed", r.ex], ["cover", r.cover.toFixed(3)], ["I mixed / none", r.imix.toFixed(3)],
        ["arena: = passive / = active", `${R.fmt(r.eqp)} / ${R.fmt(r.eqa)}`]],
    })), SS, { labelW: 110, barW: 520, barH: 13, gap: 3, font: 11, aria: "Executor classes in the 35 orig I2R2W2F2 survivors" });
  legend(document.getElementById("survey-legend"), SS);
  R.tableView(document.getElementById("survey-table"), "Table view (35 worlds)",
    ["world", "executors", "cover", "I mixed/none", "partner-copiers", "self-copiers", "cut releases", "arena = passive / = active", "call"],
    survey.map((r) => [r.w, r.ex, r.cover.toFixed(3), r.imix.toFixed(3), r.pas.toFixed(3), r.act.toFixed(3), r.cut.toFixed(3), `${r.eqp} / ${r.eqa}`, r.call]),
    [1, 2, 3, 4, 5, 6]);
  /* P16 standard: pooled same/act and other/act share by window (to 200k), and each world's switch step */
  (function () {
    const host = document.getElementById("p16sw-chart");
    if (!host) return;
    const D = R.data("p16switch");
    const pts = D.pooled.filter((p) => p.t <= 200000);
    const W = 720, ml = 56, mr = 24, top = 14, ph = 170, sh = 70, H = top + ph + 34 + sh + 28;
    const X = (t) => ml + (t / 200000) * (W - ml - mr), Y = (v) => top + (1 - v) * ph;
    const svg = R.el("svg", { viewBox: `0 0 ${W} ${H}`, width: W, height: H, role: "img",
      "aria-label": "P16 standard condition: share of exact copies same/act and other/act by window, and each world's switch step" }, host);
    [0, 0.25, 0.5, 0.75, 1].forEach((v) => {
      R.el("line", { x1: ml, x2: W - mr, y1: Y(v), y2: Y(v), stroke: v === 0 ? "var(--axis)" : "var(--grid)" }, svg);
      R.text(svg, ml - 8, Y(v) + 4, String(v), { class: "tick", "text-anchor": "end" });
    });
    [0, 50000, 100000, 150000, 200000].forEach((t) => R.text(svg, X(t), top + ph + 16, t ? `${t / 1000}k` : "0", { class: "tick", "text-anchor": "middle" }));
    R.text(svg, 14, top + ph / 2, "share of exact copies", { class: "tick", "text-anchor": "middle", transform: `rotate(-90 14 ${top + ph / 2})` });
    const S = [{ k: "aa", label: "same/act", c: "var(--s1)" }, { k: "ap", label: "other/act", c: "var(--s2)" }];
    S.forEach((s) => {
      R.el("path", { d: pts.map((p, i) => `${i ? "L" : "M"}${X(p.t)},${Y(p[s.k])}`).join(""), fill: "none", stroke: s.c, "stroke-width": 2 }, svg);
      pts.forEach((p) => R.el("circle", { cx: X(p.t), cy: Y(p[s.k]), r: 3.5, fill: s.c, stroke: "var(--surface)", "stroke-width": 1.5 }, svg));
      const last = pts[pts.length - 1];
      R.text(svg, X(last.t) - 4, Y(last[s.k]) + (s.k === "aa" ? -8 : -8), s.label, { class: "tick", "text-anchor": "end" });
    });
    const cross = R.el("line", { x1: 0, x2: 0, y1: top, y2: top + ph, stroke: "var(--axis)", "stroke-dasharray": "3 3", visibility: "hidden" }, svg);
    const step = X(10000) - X(0);
    pts.forEach((p) => {
      const hit = R.el("rect", { x: X(p.t) - step / 2, y: top, width: step, height: ph, fill: "transparent" }, svg);
      R.hover(hit, () => R.tipRows(`window ending at ${R.fmt(p.t)}`, [["same/act", p.aa.toFixed(3)], ["other/act", p.ap.toFixed(3)],
        ["other codes", p.rest.toFixed(3)], ["exact copies", R.fmt(p.n)], ["worlds", p.worlds]]));
      hit.addEventListener("mouseenter", () => { cross.setAttribute("x1", X(p.t)); cross.setAttribute("x2", X(p.t)); cross.setAttribute("visibility", "visible"); });
      hit.addEventListener("mouseleave", () => cross.setAttribute("visibility", "hidden"));
    });
    // switch-step strip: one dot per world, stacked where steps coincide
    const sy = top + ph + 34;
    R.text(svg, ml - 8, sy + sh / 2 + 4, "switch", { class: "tick", "text-anchor": "end" });
    R.el("line", { x1: ml, x2: W - mr, y1: sy + sh, y2: sy + sh, stroke: "var(--axis)" }, svg);
    const stack = {};
    D["switch"].slice().sort((a, b) => a.t - b.t || (a.w < b.w ? -1 : 1)).forEach((w) => {
      const k = stack[w.t] = (stack[w.t] || 0) + 1;
      const c = R.el("circle", { cx: X(w.t), cy: sy + sh - 4 - (k - 1) * 4.2, r: 2.6, fill: "var(--s1)", class: "hit" }, svg);
      R.hover(c, () => R.tipRows(R.esc(w.w), [["switch step", R.fmt(w.t)], ["top species at 100k", `${w.len} symbols`], ["at the ^B site", R.esc(w.site)]]));
    });
    [0, 50000, 100000, 150000, 200000].forEach((t) => R.text(svg, X(t), sy + sh + 16, t ? `${t / 1000}k` : "0", { class: "tick", "text-anchor": "middle" }));
    const lg = document.getElementById("p16sw-legend");
    lg.className = "legend";
    lg.innerHTML = S.map((s) => `<span><svg width="12" height="12"><rect width="12" height="12" rx="2" fill="${s.c}"/></svg> ${s.label}</span>`).join("") +
      "<span>dots below: each world's switch step (one dot per world)</span>";
    R.tableView(document.getElementById("p16sw-table"), "Table view (all windows to 2M)",
      ["window ending at", "same/act", "other/act", "other codes", "exact copies", "worlds"],
      D.pooled.map((p) => [R.fmt(p.t), p.aa.toFixed(3), p.ap.toFixed(3), p.rest.toFixed(3), R.fmt(p.n), p.worlds]), [1, 2, 3, 4, 5]);
  })();
})();
