// Syntax-directed editing for the ZymeSpec and ZymePlan editors (IDE Step 8, Susan Stepney, 31 Dec 2026; exploratory).
// The structure and the operations come from analyses/zyme_struct.py (run by Pyodide): web_spans, web_context and
// (ZymeSpec) web_refinements. This file is the menu: right-click in the text (or Shift+F10, or Ctrl+.) for the
// operations at that point; Alt+↑ selects the enclosing item (zoom out), Alt+↓ a smaller one (zoom in). The editor's
// "Insert" pane shows the same operations under "At the cursor", and the menu also lists the pane's inserts.
// The text stays a text: typing is never blocked.
"use strict";
window.StructEdit = function (o) {
  // o = { ed, lang: "zs"|"zp", py: () => module|null, ctx: () => json, apply: (text, selStart, selEnd) => void,
  //       inserts: () => [{label, run}], pane: element|null, lineHeight }
  const ed = o.ed;
  const esc = (s) => String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");
  let outStack = [], inStack = [], lastSel = null, menu = null, spansKey = null, spans = [], paneTimer = null;
  let refKey = null, refs = null;
  const KIND = { item: "item", head: "head", chain: "chain", stage: "stage", formula: "formula", where: "where-predicate",
    link: "link", or: "disjunction", and: "conjunction", not: "negation", cmp: "comparison", reaction: "reaction",
    outcome: "outcome", pair: "pair", call: "use of a property", args: "arguments", count: "count", sum: "sum",
    list: "list", set: "set", names: "names", group: "parenthesis", quant: "quantified formula", tok: "token",
    name: "name", op: "operator", schema: "schema", strand: "strand", action: "action", fact: "fact", place: "place",
    entry: "table entry", entries: "table entries", use: "use", equiv: "equivalence", imp: "implication",
    length: "length", seq: "sequence", expr: "expression", binder: "binder", "table-head": "table head" };

  // ---------------------------------------------------------------- spans and zoom
  function getSpans() {
    const py = o.py();
    if (!py) return [];
    if (ed.value !== spansKey) { spans = JSON.parse(py.web_spans(o.lang, ed.value)).filter((s) => s[2] !== "text"); spansKey = ed.value; }
    return spans;
  }
  const sel = () => [ed.selectionStart, ed.selectionEnd];
  const same = (x, y) => x && y && x[0] === y[0] && x[1] === y[1];
  function fresh() { if (!same(lastSel, sel())) { outStack = []; inStack = []; } }
  function setSel(a, b) { ed.focus(); ed.setSelectionRange(a, b); lastSel = [a, b]; if (o.moved) o.moved(); schedulePane(); }
  function parentOf(a, b) {
    let best = null;
    for (const s of getSpans()) {
      if (s[0] <= a && b <= s[1] && !(s[0] === a && s[1] === b) && (!best || s[1] - s[0] < best[1] - best[0])) best = s;
    }
    return best;
  }
  function childOf(a, b) {
    if (a === b) return null;
    let best = null;
    for (const s of getSpans()) {
      if (a <= s[0] && s[1] <= b && !(s[0] === a && s[1] === b)) {
        // the largest item inside the selection, preferring one that starts where the selection starts
        const k = [s[0] === a ? 1 : 0, s[1] - s[0]];
        if (!best || k[0] > best.k[0] || (k[0] === best.k[0] && k[1] > best.k[1])) best = { s, k };
      }
    }
    return best && best.s;
  }
  function canOut() { return inStack.length || parentOf(...sel()); }
  function canIn() { return outStack.length || childOf(...sel()); }
  function zoomOut() {
    fresh();
    const cur = sel();
    if (inStack.length) { outStack.push(cur); const c = inStack.pop(); setSel(c[0], c[1]); return; }
    const p = parentOf(cur[0], cur[1]);
    if (p) { outStack.push(cur); setSel(p[0], p[1]); }
  }
  function zoomIn() {
    fresh();
    const cur = sel();
    if (outStack.length) { inStack.push(cur); const c = outStack.pop(); setSel(c[0], c[1]); return; }
    const c = childOf(cur[0], cur[1]);
    if (c) { inStack.push(cur); setSel(c[0], c[1]); }
  }
  function kindName(a, b) {
    const s = getSpans().find((x) => x[0] === a && x[1] === b);
    let t = ed.value.slice(a, b).replace(/\s+/g, " ");
    if (t.length > 34) t = t.slice(0, 16) + " … " + t.slice(-14);
    return (s ? (KIND[s[2]] || s[2]) : "item") + ` “${t}”`;
  }

  // ---------------------------------------------------------------- operations
  function opsHere() {
    const py = o.py();
    if (!py) return { ops: [], stage_end: false };
    const [a, b] = sel();
    return JSON.parse(py.web_context(o.lang, ed.value, a, b, o.ctx ? o.ctx() : "{}"));
  }
  function runEdit(op) {
    const v = ed.value, [s, e, rep] = op.edit;
    const t = v.slice(0, s) + rep + v.slice(e);
    const c = op.caret !== undefined ? op.caret : s + rep.length;
    o.apply(t, c, c);
  }
  function refinements() {
    const py = o.py();
    const key = ed.value + "\u0000" + ed.selectionEnd;
    if (key !== refKey) { refs = JSON.parse(py.web_refinements(ed.value, ed.selectionEnd, o.ctx ? o.ctx() : "{}")); refKey = key; }
    return refs;
  }
  function runRefine(r, end) {
    const ins = "\n⊑\n  " + r.stage.replace(/\n/g, "\n  ");
    const v = ed.value;
    o.apply(v.slice(0, end) + ins + v.slice(end), end + ins.length, end + ins.length);
  }
  const refLabel = (r) => (r.suggested ? "suggested: " : "") + r.label + (r.refines === "equivalent" ? " (equivalent)" : "");

  // the items of the menu (and of the pane), as [{group, label, run, off}]
  function items(withInserts) {
    const r = opsHere(), out = [];
    const [a, b] = sel(), p = parentOf(a, b), c = outStack.length && same(lastSel, sel()) ? outStack[outStack.length - 1] : childOf(a, b);
    const pi = inStack.length && same(lastSel, sel()) ? inStack[inStack.length - 1] : p;
    out.push({ group: "select", label: "zoom out" + (pi ? `: the ${kindName(pi[0], pi[1])}` : ""), key: "Alt+↑", run: zoomOut, off: !canOut() });
    out.push({ group: "select", label: "zoom in" + (c ? `: the ${kindName(c[0], c[1])}` : ""), key: "Alt+↓", run: zoomIn, off: !canIn() });
    for (const op of r.ops) out.push({ group: op.group, label: op.label, run: () => runEdit(op) });
    if (r.stage_end) out.push({ group: "refine", label: `refinements of stage ${r.stage} (checked)…`, lazy: true });
    if (withInserts && o.inserts) for (const x of o.inserts()) out.push({ group: x.group || "insert", label: x.label, run: x.run, inline: x.inline });
    return out;
  }
  const GROUP = { select: "select", list: "list", change: "change to", stage: "new stage", refine: "refine (each checked)",
    insert: "insert (as in the pane)", symbols: "insert a symbol" };

  // ---------------------------------------------------------------- the menu
  function closeMenu() { if (menu) { menu.remove(); menu = null; } }
  function caretXY() {
    const r = ed.getBoundingClientRect(), cs = getComputedStyle(ed);
    const before = ed.value.slice(0, ed.selectionEnd).split("\n");
    const c = document.createElement("canvas").getContext("2d");
    c.font = `${cs.fontSize} ${cs.fontFamily}`;
    const w = c.measureText(before[before.length - 1]).width;
    const lh = o.lineHeight || parseFloat(cs.lineHeight);
    return [r.left + parseFloat(cs.paddingLeft) + w - ed.scrollLeft, r.top + parseFloat(cs.paddingTop) + before.length * lh - ed.scrollTop];
  }
  function openMenu(x, y) {
    closeMenu();
    if (!o.py()) return;
    const list = items(true);
    menu = document.createElement("div");
    menu.className = "smenu";
    menu.setAttribute("role", "menu");
    let h = "", g = null;
    list.forEach((it, i) => {
      if (it.group !== g) { g = it.group; h += `<div class="sg">${esc(GROUP[g] || g)}</div>`; }
      h += `<button role="menuitem" data-i="${i}"${it.off ? " disabled" : ""} class="${it.lazy ? "lazy" : ""}${it.inline ? " inl" : ""}">${esc(it.label)}${it.key ? `<span class="k">${esc(it.key)}</span>` : ""}</button>`;
    });
    menu.innerHTML = h;
    document.body.appendChild(menu);
    const W = menu.offsetWidth, H = menu.offsetHeight;
    menu.style.left = Math.max(4, Math.min(x, innerWidth - W - 8)) + "px";
    menu.style.top = Math.max(4, Math.min(y, innerHeight - H - 8)) + "px";
    menu.querySelectorAll("button").forEach((btn) => btn.addEventListener("click", (e) => {
      e.stopPropagation();
      const it = list[+btn.dataset.i];
      if (it.lazy) { fillRefine(btn); return; }
      closeMenu();
      it.run();
    }));
    const first = menu.querySelector("button:not([disabled])");
    if (first) first.focus();
  }
  function fillRefine(btn) {
    const end = ed.selectionEnd;
    btn.textContent = "checking the refinements…";
    btn.disabled = true;
    setTimeout(() => {
      const r = refinements();
      const frag = document.createElement("div");
      if (!r.ops.length) frag.innerHTML = `<div class="sg mute">${esc(r.note || "no refinement found that checks")}</div>`;
      r.ops.forEach((x) => {
        const b = document.createElement("button");
        b.setAttribute("role", "menuitem");
        b.textContent = refLabel(x);
        b.title = x.stage;
        b.addEventListener("click", (e) => { e.stopPropagation(); closeMenu(); runRefine(x, r.end); });
        frag.appendChild(b);
      });
      btn.replaceWith(...frag.childNodes);
      if (menu) {
        const R = menu.getBoundingClientRect();
        if (R.bottom > innerHeight - 4) menu.style.top = Math.max(4, innerHeight - R.height - 8) + "px";
        const f = menu.querySelector(".sg:last-of-type ~ button, button");
        if (f) f.focus();
      }
    }, 20);
  }
  function menuKeys(e) {
    if (!menu) return false;
    const bs = [...menu.querySelectorAll("button:not([disabled])")];
    const i = bs.indexOf(document.activeElement);
    if (e.key === "Escape") { closeMenu(); ed.focus(); }
    else if (e.key === "ArrowDown") bs[(i + 1) % bs.length].focus();
    else if (e.key === "ArrowUp") bs[(i - 1 + bs.length) % bs.length].focus();
    else return false;
    e.preventDefault();
    return true;
  }

  // ---------------------------------------------------------------- the pane mirror ("At the cursor")
  function schedulePane() { clearTimeout(paneTimer); paneTimer = setTimeout(pane, 150); }
  function pane() {
    const box = o.pane && o.pane();
    if (!box || !o.py()) return;
    const list = items(false);
    let h = `<span class="lab">at the cursor</span>`;
    list.forEach((it, i) => {
      h += `<button data-i="${i}"${it.off ? " disabled" : ""} class="${it.lazy ? "lazy" : ""}" title="${esc(GROUP[it.group] || it.group)}">${esc(it.label)}</button>`;
    });
    h += `<span class="mute hint">(the same as the right-click menu)</span>`;
    box.innerHTML = h;
    box.querySelectorAll("button").forEach((btn) => btn.addEventListener("click", () => {
      const it = list[+btn.dataset.i];
      if (!it.lazy) { it.run(); return; }
      btn.textContent = "checking…"; btn.disabled = true;
      setTimeout(() => {
        const r = refinements();
        const span = document.createElement("span");
        span.className = "refs";
        if (!r.ops.length) span.innerHTML = `<span class="mute">${esc(r.note || "no refinement found that checks")}</span>`;
        r.ops.forEach((x) => {
          const b = document.createElement("button");
          b.textContent = refLabel(x); b.title = x.stage;
          b.addEventListener("click", () => runRefine(x, r.end));
          span.appendChild(b);
        });
        btn.replaceWith(span);
      }, 20);
    }));
  }

  // ---------------------------------------------------------------- wiring
  ed.addEventListener("contextmenu", (e) => {
    if (!o.py()) return;                       // before the checker loads, the browser's own menu
    e.preventDefault();
    setTimeout(() => openMenu(e.clientX, e.clientY), 0);
  });
  ed.addEventListener("keydown", (e) => {
    if (e.altKey && !e.ctrlKey && !e.metaKey && (e.key === "ArrowUp" || e.key === "ArrowDown")) {
      e.preventDefault();
      e.key === "ArrowUp" ? zoomOut() : zoomIn();
    } else if ((e.shiftKey && e.key === "F10") || (e.ctrlKey && e.key === ".")) {
      e.preventDefault();
      const [x, y] = caretXY();
      openMenu(x, y);
    }
  });
  ["click", "keyup", "input"].forEach((ev) => ed.addEventListener(ev, schedulePane));
  document.addEventListener("keydown", (e) => { if (menu) menuKeys(e); }, true);
  document.addEventListener("mousedown", (e) => { if (menu && !menu.contains(e.target)) closeMenu(); });
  ed.addEventListener("scroll", closeMenu);
  return { refresh: schedulePane, zoomIn, zoomOut, openMenu, items };
};

// The Insert pane's own buttons, as menu items (so the menu mirrors the pane): each is labelled by its row and, for a
// button that inserts what its row's selects say, by their current values; choosing it clicks the button.
StructEdit.paletteInserts = function (box) {
  if (!box) return [];
  const out = [];
  for (const b of box.querySelectorAll(".prow:not(.here) button")) {
    const row = b.closest(".prow"), lab = row && row.querySelector(".lab") ? row.querySelector(".lab").textContent.trim() : "";
    let t = b.textContent.trim();
    if (/^(insert|copy to)$/.test(t)) {
      const parts = [...row.querySelectorAll("select, span:not(.lab)")].map((x) => x.tagName === "SELECT" ? x.value : x.textContent.trim());
      t = (t === "copy to" ? "copy to " : "") + parts.join(" ");
    }
    if (b.disabled) continue;
    const sym = lab === "symbols";
    out.push({ group: sym ? "symbols" : "insert", label: sym ? t : (lab && !t.startsWith(lab) ? `${lab}: ${t}` : t),
      run: () => b.click(), inline: sym });
  }
  return out;
};
