// Stringmol IDE: illustrative mockups for the parts not built yet (IDE Step 3). They follow the IDE Step 2 design,
// with Step 3's changes: pair-matrix rows and columns can be dragged into any order, and charts show their
// sampling interval as separate samples, with no interpolation between them. Numbers are made up unless marked.
"use strict";
(function () {
  const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
  function mkrnd(seed) { let s = seed; return () => (s = (s * 16807) % 2147483647) / 2147483647; }
  let probe = null;
  function col(v) {                         // a theme colour (light-dark() resolved for the current scheme)
    if (!probe) { probe = document.createElement("span"); probe.style.display = "none"; document.body.appendChild(probe); }
    probe.style.color = `var(${v})`; return getComputedStyle(probe).color;
  }
  const PAL = ["#4e79a7", "#f28e2b", "#59a14f", "#e15759", "#b07aa1"];
  const FND = "EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLGHI";

  // ---------- debugger: plan steps beside the whole ZymeTrack
  function cells(str, cls) { return '<div class="cells">' + [...str].map((ch, i) => `<span class="${cls(i) || ""}">${esc(ch)}</span>`).join("") + "</div>"; }
  function ptr(n, marks) { const a = Array(n).fill(""); for (const [i, t, c] of marks) a[i] = `<span class="${c}">${t}</span>`; return '<div class="cells ptr">' + a.map((x) => x || "<span></span>").join("") + "</div>"; }
  let TRK = 0;
  function track() {
    const hid = "hatch" + TRK++, sx = 3.6, X1 = (p) => 42 + p * sx, X0 = (p) => 330 + p * sx;
    const Y = (t) => (t <= 14 ? 58 + t * 6.5 : t < 122 ? 150 + ((t - 14) / 108) * 100 : 282 + (t - 122) * 9);
    const A_ = "#9ecae1", B_ = "#fdae6b";
    const strip = (x0, p0, p1, y, c, hatch, label) => `<rect x="${x0(p0)}" y="${y}" width="${(p1 - p0) * sx}" height="13" fill="${c}" style="stroke:var(--fg)" stroke-width="0.6"/>` +
      (hatch ? `<rect x="${x0(p0)}" y="${y}" width="${(p1 - p0) * sx}" height="13" fill="url(#${hid})"/>` : "") +
      `<text x="${x0((p0 + p1) / 2)}" y="${y + 10}" font-size="9" text-anchor="middle" style="fill:#222">${label}</text>`;
    const pl = (pts, x0, v, dash) => `<polyline fill="none" style="stroke:var(${v})" stroke-width="1.8" ${dash ? `stroke-dasharray="${dash}"` : ""} points="${pts.map(([p, t]) => `${x0(p)},${Y(t)}`).join(" ")}"/>`;
    let s = `<svg viewBox="0 0 470 470" width="100%" style="max-width:520px"><defs><pattern id="${hid}" width="5" height="5" patternUnits="userSpaceOnUse" patternTransform="rotate(45)"><line x1="0" y1="0" x2="0" y2="5" stroke="#333"/></pattern></defs>
      <text x="${X1(38)}" y="14" font-size="11" text-anchor="middle">side 1</text><text x="${X0(19)}" y="14" font-size="11" text-anchor="middle">side 0</text>
      <rect x="${X1(0)}" y="150" width="${76 * sx}" height="100" style="fill:var(--bg3)"/><rect x="${X0(0)}" y="150" width="${38 * sx}" height="100" style="fill:var(--bg3)"/>
      <text x="${X1(76) - 3}" y="162" font-size="9.5" text-anchor="end" style="fill:var(--dim)">compressed: copy loop,</text><text x="${X1(76) - 3}" y="174" font-size="9.5" text-anchor="end" style="fill:var(--dim)">37 × ( = ? &gt;A )</text>`;
    s += strip(X1, 0, 37, 24, A_, false, "A") + strip(X0, 0, 37, 24, B_, false, "B");
    s += strip(X1, 0, 37, 257, A_, false, "A") + strip(X1, 37, 74, 257, B_, true, "B¹") + strip(X0, 0, 37, 257, B_, false, "B");
    s += strip(X1, 0, 37, 382, A_, false, "A") + strip(X0, 0, 37, 382, B_, false, "B") + strip(X1, 37, 74, 404, B_, true, "B¹ released");
    for (const t of [0, 5, 12, 14, 121.99, 122, 126, 130, 132]) s += `<text x="30" y="${Y(t) + 3}" font-size="9" text-anchor="end" style="fill:var(--dim)">${Math.round(t)}</text>`;
    s += pl([[12, 0], [13, 1], [14, 2], [18, 5], [19, 12], [20, 13], [21, 14]], X1, "--fg") + pl([[21, 14], [24, 30], [21, 31], [24, 60], [21, 61], [24, 100], [21, 101], [24, 121.99]], X1, "--fg", "2 2") + pl([[25, 122], [29, 128], [30, 132]], X1, "--fg");
    s += pl([[12, 0], [12, 12], [37, 12], [37, 14]], X1, "--pW") + pl([[37, 14], [74, 121.99]], X1, "--pW", "1 2") + pl([[74, 122], [74, 132]], X1, "--pW");
    s += pl([[12, 0], [12, 5], [37, 5], [37, 13], [20, 13], [20, 14]], X1, "--pF") + pl([[20, 14], [20, 121.99]], X1, "--pF", "4 2") + pl([[20, 122], [20, 125], [37, 125], [37, 132]], X1, "--pF");
    s += pl([[12, 0], [12, 1]], X1, "--pR") + pl([[0, 1], [0, 14]], X0, "--pR") + pl([[0, 14], [37, 121.99]], X0, "--pR", "1 2") + pl([[37, 122], [37, 132]], X0, "--pR");
    s += `<text x="${X1(15)}" y="${Y(1) + 3}" font-size="9">^B</text><text x="${X1(22)}" y="${Y(5) + 3}" font-size="9">$TUV</text><text x="${X1(40)}" y="${Y(12) - 2}" font-size="9">&gt;C</text>
      <text x="${X1(39)}" y="${Y(125) + 3}" font-size="9">$TUV</text><text x="${X1(39)}" y="${Y(130) + 3}" font-size="9">% cleave</text>`;
    const yn = Y(77);
    s += `<line x1="${X1(0) - 6}" x2="${X0(38)}" y1="${yn}" y2="${yn}" style="stroke:var(--bad)" stroke-width="2"/><text x="${X0(38)}" y="${yn - 4}" font-size="10" text-anchor="end" style="fill:var(--bad)">now · step 77</text>`;
    s += `<g font-size="9.5" transform="translate(42,440)"><text x="0" y="3">I —  R <tspan style="fill:var(--pR)">—</tspan>  W <tspan style="fill:var(--pW)">—</tspan>  F <tspan style="fill:var(--pF)">—</tspan> · grey: compressed stretch · SStr strips at start, after the copy and at the end</text></g></svg>`;
    return s;
  }
  function debuggerMock(el) {
    const copied = 14, A = FND + FND.slice(0, copied), w = A.length;
    el.innerHTML = `<div class="mk-split" style="grid-template-columns:minmax(0,1fr) minmax(0,520px)">
      <div style="border-right:1px solid var(--line)">
        <div class="pane-h">Debug: FND ⋗ FND · step 77 of 132 <button class="btn">▶ Run</button><button class="btn">⤼ Step</button><button class="btn">⤴ Back</button><button class="btn">Next plan step</button></div>
        <div class="dbg" style="padding:0.5rem">
          <div class="row"><span class="lab"></span>${ptr(w + 1, [[21, "I", "pI"], [20, "F", "pF"], [w, "W", "pW"]])}</div>
          <div class="row"><span class="lab">A side 1</span>${cells(A + " ", (i) => (i === 21 ? "cur" : i >= 37 && i < w ? "wr" : ""))}</div>
          <div class="row"><span class="lab">B side 0</span>${cells(FND, (i) => (i < copied ? "rd" : ""))}</div>
          <div class="row"><span class="lab"></span>${ptr(FND.length, [[copied, "R", "pR"]])}</div></div>
        <div class="pane-h">Plan steps · founder, final stage</div>
<pre class="code"><span class="ln">10</span>  <span class="pF">F</span> -&gt; A.end            <span class="ok">✓</span>  <span class="cm">steps 1–5</span>
<span class="ln">11</span>  <span class="pW">W</span> -&gt; <span class="pF">F</span>                <span class="ok">✓</span>  <span class="cm">step 12</span>
<span class="ln">12</span>  <span class="kw">toggle</span> <span class="pR">R</span>             <span class="ok">✓</span>  <span class="cm">step 0</span>
<span class="ln">14</span>  <span class="hlr"><span class="kw">copy</span>                  ▸  <span class="cm">steps 14–121 · now 14 of 37 copied</span></span>
<span class="ln">15</span>  <span class="ss">{ A+B^1 , B }</span>        <span class="cm">… expected after step 121</span>
<span class="ln">16</span>  <span class="pF">F</span> -&gt; B^1.start        <span class="cm">steps 122–126</span>
<span class="ln">17</span>  <span class="kw">cleave</span>                <span class="cm">step 130</span>
<span class="ln">18</span>  <span class="ss">{ A , B , B^1 }</span>      <span class="cm">checked at the end</span></pre>
        <p class="dim" style="padding:0 0.6rem">Clicking a plan step, a ZymeTrack row or a trace line moves “now”. The run is deterministic for a seed, so stepping back is replay.</p>
      </div>
      <div><div class="pane-h">ZymeTrack · the whole reaction <button class="btn">fit</button><button class="btn">export SVG</button></div><div style="padding:0.4rem">${track()}</div></div></div>`;
  }

  // ---------- pair matrix, with drag-and-drop reordering of rows and columns (Step 3, Susan's answer 2)
  const PM_NAMES = ["FND", "selfrep_a A", "repl1_a A", "repl1_a B"];
  const PM = {
    "FND|FND": ["g", "P 1.00 · row executes", "+ FND", 100, "plan founder ✓"], "FND|selfrep_a A": ["y", "P 0.41 · row executes", "+ selfrep_a A", 97, "copy partner, cleave"],
    "FND|repl1_a A": ["n", "P 0.18 · col executes", "nothing made", 100, "no change"],
    "selfrep_a A|FND": ["y", "P 0.41 · row executes", "+ FND", 92, "copy onto itself, lowered"], "selfrep_a A|selfrep_a A": ["g", "P 0.90 · row executes", "+ selfrep_a A", 100, "copy onto itself, lowered"],
    "selfrep_a A|repl1_a A": ["n", "P 0.22 · col executes", "nothing made", 100, ""], "selfrep_a A|repl1_a B": ["n", "P 0.05 · row executes", "nothing made", 100, ""],
    "repl1_a A|FND": ["n", "P 0.18 · row executes", "nothing made", 100, ""], "repl1_a A|selfrep_a A": ["r", "P 0.22 · row executes", "+ new (9) ⚠", 63, "shed a fragment"],
    "repl1_a A|repl1_a A": ["g", "P 0.77 · col executes", "+ repl1_a A", 100, "optimised plan"], "repl1_a A|repl1_a B": ["g", "P 0.95 · row executes", "+ repl1_a A", 100, "optimised plan"],
    "repl1_a B|selfrep_a A": ["n", "P 0.05 · col executes", "nothing made", 100, ""], "repl1_a B|repl1_a A": ["n", "P 0.95 · row executes", "nothing made", 100, ""],
    "repl1_a B|repl1_a B": ["n", "P 0.60 · row executes", "nothing made", 100, ""],
  };
  function pairsMock(el) {
    const KEY = "smolide.pm.mix", ok = (a) => Array.isArray(a) && a.length === PM_NAMES.length && PM_NAMES.every((n) => a.includes(n));
    let saved = {}; try { saved = JSON.parse(localStorage.getItem(KEY) || "{}"); } catch (e) { saved = {}; }
    const st = el._st || (el._st = { rows: ok(saved.rows) ? saved.rows : PM_NAMES.slice(), cols: ok(saved.cols) ? saved.cols : PM_NAMES.slice(), sel: "repl1_a A|selfrep_a A" });
    localStorage.setItem(KEY, JSON.stringify({ rows: st.rows, cols: st.cols }));
    const cell = (r, c) => {
      const x = PM[r + "|" + c]; if (!x) return `<td></td>`;
      const k = r + "|" + c;
      return `<td><div class="box ${x[0]}${st.sel === k ? " sel" : ""}" data-cell="${esc(k)}">${esc(x[1])}<br>${esc(x[2])}<br><span class="bar${x[3] < 90 ? " o" : ""}" style="width:${0.6 * x[3]}px"></span> ${x[3]}%${x[4] ? "<br>" + esc(x[4]) : ""}</div></td>`;
    };
    const s = PM[st.sel] || ["n", "", "", 0, ""], [sr, sc] = st.sel.split("|");
    el.innerHTML = `<div class="mk-split" style="grid-template-columns:minmax(0,1fr) 270px">
      <div><div class="pane-h">Pair matrix: mix.zmol · row initiates with column · 2000 seeds per cell · mutation off <button class="btn">Settings</button><button class="btn" data-pm="reset">Reset order</button></div>
        <div style="padding:0.5rem 0.7rem;overflow:auto"><table class="pm"><tr><th class="dim" style="font-size:10.5px">drag a name ↔ ↕</th>` +
      st.cols.map((c, i) => `<th class="drag" draggable="true" data-ax="cols" data-i="${i}" title="drag to move this column">${esc(c)}</th>`).join("") + `</tr>` +
      st.rows.map((r, i) => `<tr><th class="drag" draggable="true" data-ax="rows" data-i="${i}" title="drag to move this row">${esc(r)}</th>${st.cols.map((c) => cell(r, c)).join("")}</tr>`).join("") +
      `</table><p class="dim">Drag a row or column name to move it. Rows and columns move separately, so the order can follow the reaction network. The order is saved with the matrix (in this browser, for now).</p>
        <div class="card" style="font-size:12px;max-width:640px"><b>Cell key.</b> Row X, column Y is X ⋗ Y: X initiates. 1 · P(bind), and which molecule executes. 2 · what is made.
        3 · the share of seeds giving that result (under 100% means a <code>?</code> choice, or a reaction that does not end). 4 · the plan: ✓/✗ against its plan, or the decompiled plan family.
        <br><span class="legend-sw" style="background:var(--g-bd)"></span>makes a set member by copying its partner · <span class="legend-sw" style="background:var(--y-bd)"></span>makes a member some other way ·
        <span class="legend-sw" style="background:var(--r-bd)"></span>makes something not in the set · <span class="legend-sw" style="background:var(--line)"></span>binds, makes nothing · blank: no binding</div></div></div>
      <div style="padding:0.5rem 0.6rem;background:var(--bg2);border-left:1px solid var(--line)"><div class="pane-h" style="margin:-0.5rem -0.6rem 0.5rem">Selected: ${esc(sr)} ⋗ ${esc(sc)}</div>
        <div class="card">${esc(s[1])}<br>${esc(s[2])}</div>
        <div class="card"><b>Outcomes over 2000 seeds</b><br><span class="bar${s[3] < 90 ? " o" : ""}" style="width:${0.8 * s[3]}px"></span> ${s[3]}% ${esc(s[2])}${s[3] < 100 ? `<br><span class="bar" style="width:${0.8 * (100 - s[3])}px;background:var(--dim)"></span> ${100 - s[3]}% other outcomes` : ""}</div>
        <div class="card">plan of the likeliest outcome: ${esc(s[4] || "none")}<br><a href="#" data-uid="lib:founders/founders.zmol">open the strands</a></div></div></div>`;
    el.querySelectorAll("[data-cell]").forEach((b) => b.addEventListener("click", () => { st.sel = b.dataset.cell; pairsMock(el); }));
    el.querySelector('[data-pm="reset"]').onclick = () => { st.rows = PM_NAMES.slice(); st.cols = PM_NAMES.slice(); pairsMock(el); };
    let drag = null;
    el.querySelectorAll("th.drag").forEach((h) => {
      h.addEventListener("dragstart", (e) => { drag = { ax: h.dataset.ax, i: +h.dataset.i }; e.dataTransfer.effectAllowed = "move"; e.dataTransfer.setData("text/plain", h.textContent); });
      h.addEventListener("dragover", (e) => { if (drag && drag.ax === h.dataset.ax) { e.preventDefault(); h.classList.add("over"); } });
      h.addEventListener("dragleave", () => h.classList.remove("over"));
      h.addEventListener("drop", (e) => {
        e.preventDefault(); if (!drag || drag.ax !== h.dataset.ax) return;
        const a = st[drag.ax], [m] = a.splice(drag.i, 1); a.splice(+h.dataset.i, 0, m); drag = null; pairsMock(el);
      });
    });
  }

  // ---------- charts: samples drawn as samples (Step 3, Susan's answer 3): no lines or areas between them
  const SH = ["1 QNN", "2 cumulative QNN", "3 population + violin", "4 species count + violin", "5 stacked population by species", "6 twelve most abundant",
    "7 length vs life span", "8 length density", "9 species by class", "10 reaction types, stacked", "11 reaction types, log", "12 toggle usage density"];
  function sampledBars(c, seed, every, total) {
    const g = c.getContext("2d"), r = mkrnd(seed), n = Math.floor(total / every);
    const W = c.width, H = c.height, L = 26, B = 22, w = (W - L - 6) / n;
    g.fillStyle = col("--bg"); g.fillRect(0, 0, W, H);
    for (let t = 0; t < n; t++) {
      const ph = Math.sin(t / (3 + seed % 3) + seed);
      const v = [Math.max(0, 0.5 + 0.4 * ph + 0.1 * r()), 0.6 + 0.2 * r(), Math.max(0, 0.2 * Math.sin(t / 4 + seed)) + 0.05 * r(), 0.3 + 0.1 * r()];
      let y0 = H - B;
      v.forEach((x, k) => { const h = (x / 2.2) * (H - B - 8); g.fillStyle = PAL[[0, 1, 2, 3][k]]; g.fillRect(L + t * w + w * 0.18, y0 - h, w * 0.64, h); y0 -= h; });
    }
    g.strokeStyle = col("--dim"); g.beginPath(); g.moveTo(L, 4); g.lineTo(L, H - B); g.lineTo(W - 4, H - B); g.stroke();
    g.fillStyle = col("--dim"); g.font = "10px system-ui";
    for (let t = 0; t <= n; t += Math.max(1, Math.round(n / 5))) { const x = L + t * w; g.fillRect(x, H - B, 1, 4); const v = t * every, lab = v === 0 ? "0" : v >= 1e6 ? `${v / 1e6}M` : `${v / 1000}k`; g.textAlign = x > W - 30 ? "right" : x < L + 10 ? "left" : "center"; g.fillText(lab, x, H - B + 14); g.textAlign = "left"; }
  }
  function chartsMock(el) {
    const st = el._st || (el._st = { every: 100000 });
    el.innerHTML = `<div class="mk-split" style="grid-template-columns:200px minmax(0,1fr) 270px">
      <div style="padding:0.4rem;background:var(--bg2);border-right:1px solid var(--line)"><div class="dim" style="font-size:10.5px;text-transform:uppercase;letter-spacing:.06em;margin:0.2rem">S&amp;H 2024 set</div>` +
      SH.map((s) => `<div class="ti${s.startsWith("10") ? " sel" : ""}"><span class="nm">${esc(s)}</span></div>`).join("") +
      `<div class="dim" style="font-size:10.5px;text-transform:uppercase;letter-spacing:.06em;margin:0.6rem 0.2rem 0.2rem">My charts</div><div class="ti"><span class="nm">survival by condition</span></div><div class="ti"><span class="nm">mechanism census</span></div></div>
      <div><div class="pane-h">Reaction types, stacked (S&amp;H Fig 10) · I2R2W2F2 · 8 seeds <button class="btn" data-ev="20000">sampled every 20k</button><button class="btn" data-ev="100000">every 100k</button><button class="btn pri">Export…</button></div>
        <div style="padding:0.5rem 0.7rem"><div class="card" style="font-size:12px"><b>Sampling: one record point every ${st.every / 1000}k steps</b> (${st.every === 100000 ? "the checkpoints, which hold the bound pairs" : "the S&amp;H 2024 interval. Tango runs keep bound pairs only at the 100k checkpoints, so for Tango data the IDE would refuse 20k for this chart and say why; this view shows a run that recorded them every 20k"}).
          Each bar is one record point. Nothing is drawn between record points, so there is no interpolation.</div>
          <div class="facet" id="fc"></div>
          <div class="dim" style="font-size:11px;margin-top:0.3rem"><span class="legend-sw" style="background:${PAL[0]}"></span>parasitic <span class="legend-sw" style="background:${PAL[1]}"></span>mutual + self-replication
            <span class="legend-sw" style="background:${PAL[2]}"></span>hypercycle <span class="legend-sw" style="background:${PAL[3]}"></span>non-replication · x: steps · <span class="illus">illustrative data</span></div></div></div>
      <div style="padding:0.5rem 0.6rem;background:var(--bg2);border-left:1px solid var(--line)">
        <div class="card"><b>Export</b><br>☑ PDF ☑ SVG ☐ PNG (300 dpi)<br>◉ 1 column (85 mm) ○ 2 columns (178 mm)<br>8 pt · colour-blind-safe palette<br>☑ data as CSV ☑ spec ☑ provenance</div>
        <div class="card"><b>Spec</b><pre class="code" style="padding:0;font-size:11px">chart "reaction types"  -- S&amp;H Fig 10
  data    bound_pairs(run)
  sample  every ${st.every}   -- stated, drawn
  derive  type = repl_class(pair)
  mark    bar stacked       -- one per sample
  x       step
  colour  type
  facet   seed  columns 4</pre></div>
        <div class="card dim" style="font-size:11.5px">A chart never joins samples with lines or areas unless the spec asks for it; even then the sampling interval stays on the axis label and in the exported provenance file.</div></div></div>`;
    const fc = el.querySelector("#fc");
    fc.innerHTML = Array.from({ length: 8 }, (_, k) => `<div><div class="ft">seed ${18018 + 1001 * k}</div><canvas width="250" height="110"></canvas></div>`).join("");
    fc.querySelectorAll("canvas").forEach((c, k) => sampledBars(c, 100 + k, st.every, 2000000));
    el.querySelectorAll("[data-ev]").forEach((b) => { b.classList.toggle("pri", +b.dataset.ev === st.every); b.onclick = () => { st.every = +b.dataset.ev; chartsMock(el); }; });
  }

  function censusMock(el) {
    el.innerHTML = `<div class="page" style="max-width:none"><h1>Mechanism census <span class="dim">fnd-arena · seed 18018</span></h1>
      <p>The commonest reacting pairs, decompiled every 20k steps and grouped by their normal-form plan (ZP26, Test 1). Each bar is one sample; nothing is drawn between samples.</p>
      <canvas id="cz" width="760" height="230"></canvas><div class="dim" id="czl" style="font-size:11.5px"></div></div>`;
    const c = el.querySelector("#cz"), g = c.getContext("2d"), r = mkrnd(5), n = 21;
    const M = ["founder: copy B onto A, cleave", "copy onto itself, then copy", "copied, never copies", "shed a fragment", "no reaction"], P = [PAL[2], PAL[0], PAL[3], PAL[1], PAL[4]];
    g.fillStyle = col("--bg"); g.fillRect(0, 0, c.width, c.height);
    const w = (c.width - 40) / n;
    for (let t = 0; t < n; t++) {
      const raw = [Math.max(0.05, 1 - t / 14), Math.min(0.5, t / 20 + 0.02 * r()), 0.05 + 0.25 * Math.max(0, Math.sin(t / 3.3)), 0.04 + 0.05 * r(), 0.05 + 0.05 * r()];
      const s = raw.reduce((a, b) => a + b); let y = c.height - 22;
      raw.forEach((v, k) => { const h = (v / s) * (c.height - 34); g.fillStyle = P[k]; g.fillRect(30 + t * w + w * 0.15, y - h, w * 0.7, h); y -= h; });
    }
    g.fillStyle = col("--dim"); g.font = "10px system-ui"; g.fillText("0", 30, c.height - 6); g.fillText("400k steps (one bar per 20k sample)", c.width - 190, c.height - 6); g.fillText("share", 0, 12);
    el.querySelector("#czl").innerHTML = M.map((m, k) => `<span class="legend-sw" style="background:${P[k]}"></span>${esc(m)}`).join(" &nbsp; ") + ` · <span class="illus">illustrative data</span>`;
  }

  function testsMock(el) {
    el.innerHTML = `<div class="page"><h1>Test explorer</h1><p class="dim">The checks the ZP Steps ran by script, as one test runner. The counts are from those steps (ZP21, ZP26 and the editor build).</p>
      <table class="t"><tr><th></th><th>test group</th><th>result</th><th>source</th></tr>
      <tr><td class="ok">✓</td><td>plans check (ZP15)</td><td>47/47</td><td class="dim">zp16_build_editor.py</td></tr>
      <tr><td class="ok">✓</td><td>compiled plans behave as planned in smol-react</td><td>42/42</td><td class="dim">zp21_test.py (2000 seeds)</td></tr>
      <tr><td class="ok">✓</td><td>compile ; decompile gives the plan back (normal form)</td><td>40/40</td><td class="dim">zp26_test.py, Test 1</td></tr>
      <tr><td class="warn">!</td><td>decompile the orig 2222 pairs</td><td>53/55</td><td class="dim">2 reactions do not end</td></tr>
      <tr><td class="dim">○</td><td>ZymeSpec properties of a molecule set</td><td>—</td><td class="dim">future</td></tr></table>
      <p><button class="btn" disabled>Run all</button> <span class="dim">Running the tests in the browser is not built yet.</span></p></div>`;
  }
  function zspecMock(el) {
    el.innerHTML = `<div class="mk-split" style="grid-template-columns:1fr 1fr">
      <div style="border-right:1px solid var(--line)"><div class="pane-h">ZymeSpec · uca.zspec</div><pre class="code"><span class="cm">-- the universal constructor architecture, as</span>
<span class="cm">-- reaction properties (placeholder text, not the Step 13 grammar)</span>
<span class="hlr">copier(C, G)      ≜ C ⋗ G ⟶ C , G , G</span>
constructor(K, G) ≜ K ⋗ G ⟶ K , G , machines(G)</pre></div>
      <div><div class="pane-h">ZymePlan · first stage <button class="btn">Make plan skeleton</button></div><pre class="code"><span class="hlr">copier ≜</span>
<span class="hlr">  <span class="ss">{ C , G }</span></span>
<span class="hlr">  <span class="ss">{ C , G , G^1 }</span></span></pre>
        <div class="card" style="margin:0.6rem">Refinement link: copier ⟶ uca-copier.zplan · <span class="ok">checked by hand</span>. A formal check is future work.</div></div></div>`;
  }
  function aidaMock(el) {
    el.innerHTML = `<div class="page"><h1>aida runs <span class="dim">(parked)</span></h1>
      <p>Reading big runs from aida is parked (Susan, IDE Step 3, 30 Dec 2026). The IDE Step 2 design is a read-only browser: the 81 POINTERS
      conditions as a 9 × 9 grid, then seeds, then a run's files, charts and arena replay. See <a href="../2026-12-29-stringmol-ide-step2/#m6" target="_blank">IDE Step 2, Mockup 6</a>.</p></div>`;
  }

  window.MOCKS = {
    debugger: { title: "Debugger with ZymeTrack", blurb: "Plan steps beside the whole ZymeTrack; the current position is marked.", render: debuggerMock },
    pairs: { title: "Pair matrix", blurb: "Every ordered pair of a set in vitro; drag rows and columns to reorder.", render: pairsMock },
    tests: { title: "Test explorer", blurb: "Plan checks, compiled-strand checks and round trips as one runner.", render: testsMock },
    charts: { title: "Charts", blurb: "S&H 2024 presets; samples drawn as samples, with the interval stated.", render: chartsMock },
    census: { title: "Mechanism census", blurb: "Decompiled top pairs grouped by normal-form plan, per sample.", render: censusMock },
    zspec: { title: "ZymeSpec beside ZymePlan", blurb: "A spec and a plan side by side, with refinement links.", render: zspecMock },
    aida: { title: "aida runs (parked)", blurb: "Read-only browser for big runs: parked for now.", render: aidaMock },
  };
})();
