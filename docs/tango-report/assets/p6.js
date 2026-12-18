/* page 6: forest plot of the 18 confirmatory tests (inlined into tests.html by build.py) */
(function () {
  const R = window.Report;
  const tests = R.data("tests"), groups = R.data("groups");
  const host = document.getElementById("forest");
  const ci = (t) => (t.lo === null ? "–" : `[${t.lo.toFixed(4)}, ${t.hi.toFixed(4)}]`) +
    (t.ci_post ? " † (computed after the frozen run)" : "");
  const ICON = { confirmed: "✓", "not confirmed": "–", "not testable": "○" };

  const LW = 130, PW = 560, DW = 140, RH = 24, GH = 30, TOP = 34;
  const W = LW + PW + DW + 20;
  let H = TOP;
  groups.forEach((g) => (H += GH + tests.filter((t) => t.group === g.k).length * RH));
  H += 10;
  const svg = R.el("svg", { viewBox: `0 0 ${W} ${H}`, width: W, height: H, role: "img",
    "aria-label": "Effect and 95% interval of each confirmatory test" }, host);
  const x = (v) => LW + ((v + 1) / 2) * PW;

  // axis: ticks every 0.25, zero line
  [-1, -0.75, -0.5, -0.25, 0, 0.25, 0.5, 0.75, 1].forEach((v) => {
    R.el("line", { x1: x(v), x2: x(v), y1: TOP - 6, y2: H - 6, stroke: v === 0 ? "var(--axis)" : "var(--grid)",
      "stroke-width": v === 0 ? 1.5 : 1 }, svg);
    R.text(svg, x(v), TOP - 12, (v > 0 ? "+" : "") + v, { class: "tick", "text-anchor": "middle" });
  });
  R.text(svg, LW + PW + 12, TOP - 12, "decision", { class: "ttl" });
  R.text(svg, LW - 8, TOP - 12, "effect A − B", { class: "ttl", "text-anchor": "end" });

  let y = TOP;
  groups.forEach((g) => {
    R.text(svg, 4, y + GH - 10, g.title, { class: "grpt" });
    y += GH;
    tests.filter((t) => t.group === g.k).forEach((t) => {
      const cy = y + RH / 2;
      R.text(svg, LW - 10, cy + 4, t.id + (t.ci_post ? " †" : ""), { class: "lbl", "text-anchor": "end" });
      if (t.lo !== null) {
        R.el("line", Object.assign({ x1: x(t.lo), x2: x(t.hi), y1: cy, y2: cy, stroke: "var(--s1)", "stroke-width": 2, "stroke-linecap": "round" },
          t.ci_post ? { "stroke-dasharray": "1 5" } : {}), svg);
      }
      R.el("circle", t.testable
        ? { cx: x(t.effect), cy, r: 4.5, fill: "var(--s1)", stroke: "var(--surface)", "stroke-width": 2 }
        : { cx: x(t.effect), cy, r: 4, fill: "var(--surface)", stroke: "var(--s1)", "stroke-width": 1.75 }, svg);
      R.text(svg, LW + PW + 12, cy + 4, `${ICON[t.decision]} ${t.decision}`, { class: "dect" });
      const hit = R.el("rect", { x: 0, y, width: W, height: RH, fill: "transparent" }, svg);
      R.hover(hit, () => R.tipRows(t.id, [
        ["founder", R.esc(t.founder)], ["endpoint", R.esc(t.endpoint)],
        ["A", R.esc(t.A)], ["B", R.esc(t.B)], ["n", R.esc(t.n)],
        ["effect A − B", (t.effect > 0 ? "+" : "") + t.effect.toFixed(4)],
        [t.ci_post ? "95% interval †" : "95% interval", ci(t)],
        ["p", t.testable ? t.p : "–"], ["Holm p", t.testable ? t.p_holm : "–"],
        ["decision", `${ICON[t.decision]} ${t.decision}`],
      ]));
      hit.addEventListener("mouseenter", () => hit.setAttribute("fill", "var(--ring)"));
      hit.addEventListener("mouseleave", () => hit.setAttribute("fill", "transparent"));
      y += RH;
    });
  });

  R.tableView(document.getElementById("forest-table"), "Table view",
    ["test", "endpoint", "effect A − B", "95% interval", "p", "Holm p", "decision"],
    tests.map((t) => [t.id, t.endpoint, t.effect.toFixed(4), ci(t),
      t.testable ? t.p : "–", t.testable ? t.p_holm : "–", t.decision]), [2, 3, 4, 5]);
})();
