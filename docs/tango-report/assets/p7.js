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
})();
