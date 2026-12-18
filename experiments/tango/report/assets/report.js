/* Two to Tango results report: shared behaviour (theme, tooltip, controls, charts).
   No dependencies; every page works from file:// (data is embedded in each page). */
(function () {
  "use strict";
  const NS = "http://www.w3.org/2000/svg";
  const R = (window.Report = {});

  /* ---------- theme ---------- */
  const saved = localStorage.getItem("t2-theme");
  if (saved) document.documentElement.setAttribute("data-theme", saved);
  R.isDark = () => {
    const t = document.documentElement.getAttribute("data-theme");
    if (t) return t === "dark";
    return window.matchMedia && matchMedia("(prefers-color-scheme: dark)").matches;
  };
  document.addEventListener("DOMContentLoaded", () => {
    const b = document.getElementById("theme-btn");
    if (!b) return;
    const label = () => (b.textContent = R.isDark() ? "Light" : "Dark");
    label();
    b.addEventListener("click", () => {
      const next = R.isDark() ? "light" : "dark";
      document.documentElement.setAttribute("data-theme", next);
      localStorage.setItem("t2-theme", next);
      label();
    });
  });

  /* ---------- helpers ---------- */
  R.el = (tag, attrs, parent) => {
    const e = document.createElementNS(NS, tag);
    for (const k in attrs || {}) e.setAttribute(k, attrs[k]);
    if (parent) parent.appendChild(e);
    return e;
  };
  R.text = (parent, x, y, s, attrs) => {
    const t = R.el("text", Object.assign({ x, y }, attrs || {}), parent);
    t.textContent = s;
    return t;
  };
  R.data = (id) => JSON.parse(document.getElementById(id).textContent);
  /* never round a non-zero share to 0% or a non-complete share to 100% */
  R.pct = (a, n) => {
    if (!n) return "–";
    if (a === 0) return "0%";
    if (a === n) return "100%";
    const p = (100 * a) / n;
    let s = Math.round(p);
    if (s > 0 && s < 100) return s + "%";
    if (p < 0.1) return "<0.1%";
    if (p > 99.9) return ">99.9%";
    return p.toFixed(1) + "%";
  };
  R.fmt = (x) => (x === null || x === undefined || x === "" ? "–" : Number(x).toLocaleString("en-GB"));
  const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
  R.esc = esc;

  /* sequential ramp (one hue, light -> dark); 0 is its own neutral so "none" reads as none */
  const STEPS = ["--seq-100", "--seq-200", "--seq-300", "--seq-400", "--seq-500", "--seq-600", "--seq-700"];
  R.seqBin = (f) => (f <= 0 ? -1 : Math.min(6, Math.floor(f * 7 - 1e-9)));
  R.seqFill = (f) => (f === null ? "none" : R.seqBin(f) < 0 ? "var(--zero)" : `var(${STEPS[R.seqBin(f)]})`);
  /* ink on a ramp step is fixed by the step, not the theme (light steps stay light in dark mode) */
  R.seqInk = (f) => { const b = R.seqBin(f); return b < 0 ? "var(--ink)" : b >= 3 ? "#ffffff" : "#191919"; };
  R.rampLegend = (el, caption) => {
    const d = document.createElement("div");
    d.className = "legend";
    let h = `<span>${esc(caption)}</span><span>0</span><span class="ramp"><i style="background:var(--zero)" title="0"></i>`;
    STEPS.forEach((s, i) => (h += `<i style="background:var(${s})" title="${Math.round((i * 100) / 7)}–${Math.round(((i + 1) * 100) / 7)}%"></i>`));
    h += `</span><span>100%</span><span class="muted">(7 equal steps above 0; the first box is exactly 0)</span>`;
    d.innerHTML = h;
    el.appendChild(d);
    return d;
  };

  /* ---------- tooltip ---------- */
  let tip;
  R.tip = (evt, html) => {
    if (!tip) {
      tip = document.createElement("div");
      tip.id = "tip";
      document.body.appendChild(tip);
    }
    if (html === null) return tip.classList.remove("on");
    tip.innerHTML = html;
    tip.classList.add("on");
    const pad = 14, w = tip.offsetWidth, h = tip.offsetHeight;
    let x = evt.clientX + pad, y = evt.clientY + pad;
    if (x + w > innerWidth - 8) x = evt.clientX - w - pad;
    if (y + h > innerHeight - 8) y = evt.clientY - h - pad;
    tip.style.left = x + "px";
    tip.style.top = y + "px";
  };
  R.hover = (node, htmlFn) => {
    node.addEventListener("mousemove", (e) => R.tip(e, htmlFn()));
    node.addEventListener("mouseleave", (e) => R.tip(e, null));
  };
  R.tipRows = (title, rows) =>
    `<b>${title}</b>` + rows.map(([k, v]) => `<div class="row"><span class="k">${k}</span><span>${v}</span></div>`).join("");

  /* ---------- segmented controls ---------- */
  // the sticky header's height, for controls pinned beneath it (.controls.sticky)
  const setTopH = () => { const t = document.querySelector(".top"); if (t) document.documentElement.style.setProperty("--top-h", t.offsetHeight + "px"); };
  window.addEventListener("resize", setTopH); document.addEventListener("DOMContentLoaded", setTopH); setTopH();
  R.seg = (parent, label, options, value, onChange) => {
    const wrap = document.createElement("span");
    wrap.innerHTML = `<span class="ctl-label">${esc(label)}</span>`;
    const seg = document.createElement("span");
    seg.className = "seg";
    seg.setAttribute("role", "group");
    options.forEach(([v, text]) => {
      const b = document.createElement("button");
      b.type = "button";
      b.textContent = text;
      b.setAttribute("aria-pressed", String(v === value));
      b.addEventListener("click", () => {
        seg.querySelectorAll("button").forEach((x) => x.setAttribute("aria-pressed", "false"));
        b.setAttribute("aria-pressed", "true");
        onChange(v);
      });
      seg.appendChild(b);
    });
    wrap.appendChild(seg);
    parent.appendChild(wrap);
    return wrap;
  };

  /* ---------- table view (the accessible twin of every chart) ---------- */
  R.tableView = (parent, summary, header, rows, numCols) => {
    const d = document.createElement("details");
    d.className = "tableview";
    let h = `<summary>${esc(summary)}</summary><div class="tablewrap"><table class="data"><thead><tr>`;
    header.forEach((c, i) => (h += `<th class="${numCols && numCols.includes(i) ? "num" : ""}">${esc(c)}</th>`));
    h += "</tr></thead><tbody>";
    rows.forEach((r) => {
      h += "<tr>" + r.map((c, i) => `<td class="${numCols && numCols.includes(i) ? "num" : ""}">${esc(c)}</td>`).join("") + "</tr>";
    });
    d.innerHTML = h + "</tbody></table></div>";
    parent.appendChild(d);
    return d;
  };

  /* ---------- heat table: rows x columns of a/n shares ---------- */
  /* spec: {rows:[{key,label,sub}], cols:[{key,label,sub}], cell:(rowKey,colKey)=>{a,n,tip:[[k,v]],note}|null,
            cellW, cellH, labelW} */
  R.heatTable = (host, spec) => {
    host.innerHTML = "";
    const cw = spec.cellW || 116, ch = spec.cellH || 48, lw = spec.labelW || 150, top = spec.top || 44, gap = 2;
    const W = lw + spec.cols.length * (cw + gap), H = top + spec.rows.length * (ch + gap) + 4;
    const svg = R.el("svg", { viewBox: `0 0 ${W} ${H}`, width: W, height: H, role: "img", "aria-label": spec.aria || "" }, host);
    spec.cols.forEach((c, j) => {
      const x = lw + j * (cw + gap) + cw / 2;
      R.text(svg, x, top - (c.sub ? 22 : 10), c.label, { "text-anchor": "middle", class: "ttl" });
      if (c.sub) R.text(svg, x, top - 8, c.sub, { "text-anchor": "middle", class: "tick" });
    });
    spec.rows.forEach((r, i) => {
      const y = top + i * (ch + gap);
      R.text(svg, lw - 12, y + ch / 2 + (r.sub ? -3 : 4), r.label, { "text-anchor": "end", class: "ttl", style: "fill:var(--ink)" });
      if (r.sub) R.text(svg, lw - 12, y + ch / 2 + 12, r.sub, { "text-anchor": "end", class: "tick" });
      spec.cols.forEach((c, j) => {
        const x = lw + j * (cw + gap);
        const v = spec.cell(r.key, c.key);
        if (!v || !v.n) {
          R.el("rect", { x, y, width: cw, height: ch, rx: 4, fill: "none", stroke: "var(--grid)", "stroke-dasharray": "3 3" }, svg);
          R.text(svg, x + cw / 2, y + ch / 2 + 4, v && v.empty ? v.empty : "no worlds", { "text-anchor": "middle", class: "tick" });
          return;
        }
        const f = v.a / v.n;
        const rect = R.el("rect", { x, y, width: cw, height: ch, rx: 4, fill: R.seqFill(f), class: "hit" }, svg);
        const ink = R.seqInk(f);
        R.text(svg, x + cw / 2, y + ch / 2 - 2, R.pct(v.a, v.n) + (v.mark || ""), {
          "text-anchor": "middle", style: `fill:${ink};font-size:15px;font-weight:650;pointer-events:none`,
        });
        R.text(svg, x + cw / 2, y + ch / 2 + 14, `${R.fmt(v.a)} / ${R.fmt(v.n)}`, {
          "text-anchor": "middle", style: `fill:${ink};font-size:11px;font-variant-numeric:tabular-nums;pointer-events:none;opacity:.9`,
        });
        R.hover(rect, () => R.tipRows(`${esc(r.label)} · ${esc(c.label)}`, [[v.label || "alive / worlds", `${R.fmt(v.a)} / ${R.fmt(v.n)} (${R.pct(v.a, v.n)})`]].concat(v.tip || [])));
      });
    });
    return svg;
  };

  /* ---------- pan / zoom for a large SVG ---------- */
  R.zoomable = (wrap, svg, W0, H0) => {
    let W = W0, H = H0;
    let vb = { x: 0, y: 0, w: W, h: H };
    const set = () => svg.setAttribute("viewBox", `${vb.x} ${vb.y} ${vb.w} ${vb.h}`);
    const fit = () => { vb = { x: 0, y: 0, w: W, h: H }; set(); };
    const pt = (e) => {
      const r = svg.getBoundingClientRect();
      // preserveAspectRatio xMidYMid meet: map the client point into viewBox units
      const s = Math.max(vb.w / r.width, vb.h / r.height);
      const ox = (r.width * s - vb.w) / 2, oy = (r.height * s - vb.h) / 2;
      return { x: vb.x + (e.clientX - r.left) * s - ox, y: vb.y + (e.clientY - r.top) * s - oy, s };
    };
    const zoomAt = (cx, cy, k) => {
      const nw = Math.min(W * 1.2, Math.max(W / 25, vb.w * k));
      const kk = nw / vb.w;
      vb = { x: cx - (cx - vb.x) * kk, y: cy - (cy - vb.y) * kk, w: vb.w * kk, h: vb.h * kk };
      set();
    };
    /* wheel zooms only with Ctrl/Cmd held, or after the grid was clicked (until the pointer leaves),
       so ordinary scrolling moves the page */
    let active = false;
    wrap.addEventListener("pointerleave", () => { active = false; wrap.classList.remove("zoom-on"); });
    wrap.addEventListener("wheel", (e) => {
      if (!(active || e.ctrlKey || e.metaKey)) return;
      e.preventDefault();
      const p = pt(e);
      zoomAt(p.x, p.y, e.deltaY > 0 ? 1.15 : 1 / 1.15);
    }, { passive: false });
    let drag = null;
    wrap.addEventListener("pointerdown", (e) => {
      active = true; wrap.classList.add("zoom-on");
      drag = { x: e.clientX, y: e.clientY, vb: Object.assign({}, vb), s: pt(e).s };
      wrap.classList.add("dragging");
    });
    window.addEventListener("pointermove", (e) => {
      if (!drag) return;
      vb.x = drag.vb.x - (e.clientX - drag.x) * drag.s;
      vb.y = drag.vb.y - (e.clientY - drag.y) * drag.s;
      set();
    });
    window.addEventListener("pointerup", () => { drag = null; wrap.classList.remove("dragging"); });
    fit();
    return {
      fit,
      resize: (w, h) => { W = w; H = h; fit(); },
      zoom: (k) => zoomAt(vb.x + vb.w / 2, vb.y + vb.h / 2, k),
      focus: (x, y, w, h) => { const m = 12; vb = { x: x - m, y: y - m, w: w + 2 * m, h: h + 2 * m }; set(); },
    };
  };

  /* ---------- founder sequences: opcodes marked ---------- */
  R.markSeq = () => {
    document.querySelectorAll(".seq[data-seq]").forEach((n) => {
      const s = n.getAttribute("data-seq");
      n.innerHTML = [...s].map((c) => ("$%^?}>=".includes(c) ? `<span class="op">${esc(c)}</span>` : esc(c))).join("");
    });
  };
  document.addEventListener("DOMContentLoaded", R.markSeq);
})();
