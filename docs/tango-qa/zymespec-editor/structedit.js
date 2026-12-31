// Syntax-directed editing for the ZymeSpec and ZymePlan editors (IDE Step 8, Susan Stepney, 31 Dec 2026; exploratory).
// The structure and the operations come from analyses/zyme_struct.py (run by Pyodide): web_spans, web_context and
// (ZymeSpec) web_refinements. This file is the menu: right-click in the text (or Shift+F10, or Ctrl+.) for the
// operations at that point. IDE Step 9: Shift+↑ zoom out, Shift+↓ the first component, Shift+←/→ the previous/next
// item, Alt+↓ back to where zoom out started; only grammatical operations and checked refinements. The editor's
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
    if (ed.value !== spansKey) { spans = JSON.parse(py.web_spans(o.lang, ed.value)); /* [start, end, kind, parent]; spans[0] is the whole text */ spansKey = ed.value; }
    return spans;
  }
  const sel = () => [ed.selectionStart, ed.selectionEnd];
  const same = (x, y) => x && y && x[0] === y[0] && x[1] === y[1];
  function fresh() { if (!same(lastSel, sel())) { outStack = []; inStack = []; } }
  function setSel(a, b) { ed.focus(); ed.setSelectionRange(a, b); lastSel = [a, b]; if (o.moved) o.moved(); schedulePane(); }
  function parentOf(a, b) {
    let best = null;
    for (const s of getSpans()) {
      if (s[2] !== "text" && s[0] <= a && b <= s[1] && !(s[0] === a && s[1] === b) && (!best || s[1] - s[0] < best[1] - best[0])) best = s;
    }
    return best;
  }
  function childOf(a, b) {
    if (a === b) return null;
    let best = null;
    for (const s of getSpans()) {
      if (s[2] !== "text" && a <= s[0] && s[1] <= b && !(s[0] === a && s[1] === b)) {
        // the largest item inside the selection, preferring one that starts where the selection starts
        const k = [s[0] === a ? 1 : 0, s[1] - s[0]];
        if (!best || k[0] > best.k[0] || (k[0] === best.k[0] && k[1] > best.k[1])) best = { s, k };
      }
    }
    return best && best.s;
  }
  // IDE Step 9: zoom out (Shift+↑ or Alt+↑) to the smallest item containing the selection; zoom back in (Alt+↓) to
  // where you were, so out ; in is the identity; zoom in to the first component (Shift+↓); and the previous or next
  // item of the same list, conjunction or disjunction (Shift+← / Shift+→).
  function exactIdx(a, b) { return getSpans().findIndex((x) => x[0] === a && x[1] === b); }
  function baseIdx(a, b) {
    const i = exactIdx(a, b);
    if (i >= 0) return i;
    const p = parentOf(a, b);
    return p ? getSpans().indexOf(p) : -1;
  }
  function firstOf(a, b) {
    const sp = getSpans(), i = exactIdx(a, b);
    if (i < 0) return childOf(a, b);
    const kids = sp.filter((x) => x[3] === i).sort((x, y) => x[0] - y[0]);
    return kids[0] || null;
  }
  function siblingOf(a, b, d) {
    const sp = getSpans(), i = baseIdx(a, b);
    if (i < 0 || sp[i][3] < 0 || sp[i][2] === "text") return null;
    const kids = sp.filter((x) => x[3] === sp[i][3]).sort((x, y) => x[0] - y[0]);
    return kids[kids.indexOf(sp[i]) + d] || null;
  }
  const backTo = () => (outStack.length && same(lastSel, sel()) ? outStack[outStack.length - 1] : null);
  function zoomOut() {
    fresh();
    const cur = sel();
    if (inStack.length) { outStack.push(cur); const c = inStack.pop(); setSel(c[0], c[1]); return; }
    const p = parentOf(cur[0], cur[1]);
    if (p) { outStack.push(cur); setSel(p[0], p[1]); }
  }
  function zoomBack() {
    fresh();
    const cur = sel();
    if (outStack.length) { inStack.push(cur); const c = outStack.pop(); setSel(c[0], c[1]); }
  }
  function zoomFirst() {
    fresh();
    const cur = sel(), c = firstOf(cur[0], cur[1]);
    if (c) { outStack = []; inStack = [cur]; setSel(c[0], c[1]); }
  }
  function move(d) {
    const cur = sel(), c = siblingOf(cur[0], cur[1], d);
    if (c) { outStack = []; inStack = []; setSel(c[0], c[1]); }
  }
  const zoomIn = zoomBack;
  function kindName(a, b) {
    const s = getSpans().find((x) => x[0] === a && x[1] === b);
    let t = ed.value.slice(a, b).replace(/\s+/g, " ");
    if (t.length > 34) t = t.slice(0, 16) + " … " + t.slice(-14);
    return (s ? (KIND[s[2]] || s[2]) : "item") + ` “${t}”`;
  }

  // ---------------------------------------------------------------- operations
  function opsHere() {
    const py = o.py();
    if (!py) return { ops: [], stage_ops: [], stage_end: false };
    const [a, b] = sel();
    return JSON.parse(py.web_context(o.lang, ed.value, a, b, o.ctx ? o.ctx() : "{}"));
  }
  function runEdit(op) {
    const v = ed.value, [s, e, rep] = op.edit;
    const t = v.slice(0, s) + rep + v.slice(e);
    if (op.sel) { o.apply(t, op.sel[0], op.sel[1]); return; }
    const c = op.caret !== undefined ? op.caret : s + rep.length;
    o.apply(t, c, c);
  }
  const refKeyNow = () => ed.value + "\u0000" + ed.selectionStart + "\u0000" + ed.selectionEnd;
  const refsCached = () => (refKey === refKeyNow() ? refs : null);
  function refinements() {
    const py = o.py();
    if (refKey !== refKeyNow()) {
      refs = JSON.parse(py.web_refinements(ed.value, ed.selectionEnd, o.ctx ? o.ctx() : "{}", 8, ed.selectionStart));
      refKey = refKeyNow();
    }
    return refs;
  }
  function runRefine(r, end) {
    const ins = "\n⊑\n  " + r.stage.replace(/\n/g, "\n  ");
    const v = ed.value;
    o.apply(v.slice(0, end) + ins + v.slice(end), end + 5, end + ins.length);     // the new stage is selected
  }

  // the items of the menu (and of the pane), as [{group, label, run, key, lazy}]. Only operations that are
  // grammatical here (web_context filters its own; the palette's are checked by web_valid) and checked refinements.
  function items(withInserts) {
    const r = opsHere(), out = [];
    if (r.stage_ops.length) {
      if (o.lang === "zs") {
        const rf = refsCached();
        if (!rf) out.push({ group: "stage", label: "checking the refinements…", lazy: true });
        else {
          for (const x of rf.ops) out.push({ group: "stage", label: x.label, title: x.stage, run: () => runRefine(x, rf.end) });
        }
      }
      for (const op of r.stage_ops) out.push({ group: "stage", label: op.label, run: () => runEdit(op) });
    }
    for (const op of r.ops) out.push({ group: op.group, label: op.label, run: () => runEdit(op) });
    const [a, b] = sel(), p = inStack.length && same(lastSel, sel()) ? inStack[inStack.length - 1] : parentOf(a, b);
    const bk = backTo(), f = firstOf(a, b), pv = siblingOf(a, b, -1), nx = siblingOf(a, b, 1);
    if (p) out.push({ group: "select", label: `zoom out: the ${kindName(p[0], p[1])}`, key: "Shift+↑", run: zoomOut });
    if (bk) out.push({ group: "select", label: `zoom back in: ${kindName(bk[0], bk[1])}`, key: "Alt+↓", run: zoomBack });
    if (f) out.push({ group: "select", label: `zoom in: the first component, ${kindName(f[0], f[1])}`, key: "Shift+↓", run: zoomFirst });
    if (pv) out.push({ group: "select", label: `previous: ${kindName(pv[0], pv[1])}`, key: "Shift+←", run: () => move(-1) });
    if (nx) out.push({ group: "select", label: `next: ${kindName(nx[0], nx[1])}`, key: "Shift+→", run: () => move(1) });
    if (withInserts && o.inserts) for (const x of o.inserts()) out.push({ group: x.group || "insert", label: x.label, run: x.run, inline: x.inline });
    return out;
  }
  const GROUP = { stage: "new stage", list: "list", change: "change to", select: "select",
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
    markPalette();
    const list = items(true);
    menu = document.createElement("div");
    menu.className = "smenu";
    menu.setAttribute("role", "menu");
    let h = "", g = null;
    list.forEach((it, i) => {
      if (it.group !== g) { g = it.group; h += `<div class="sg">${esc(GROUP[g] || g)}</div>`; }
      h += `<button role="menuitem" data-i="${i}"${it.lazy ? " disabled" : ""} class="${it.lazy ? "lazy" : ""}${it.inline ? " inl" : ""}"${it.title ? ` title="${esc(it.title)}"` : ""}>${esc(it.label)}${it.key ? `<span class="k">${esc(it.key)}</span>` : ""}</button>`;
    });
    if (!list.length) h = `<div class="sg">nothing to do here</div>`;
    menu.innerHTML = h;
    document.body.appendChild(menu);
    const W = menu.offsetWidth, H = menu.offsetHeight;
    menu.style.left = Math.max(4, Math.min(x, innerWidth - W - 8)) + "px";
    menu.style.top = Math.max(4, Math.min(y, innerHeight - H - 8)) + "px";
    menu.querySelectorAll("button").forEach((btn) => btn.addEventListener("click", (e) => {
      e.stopPropagation();
      const it = list[+btn.dataset.i];
      closeMenu();
      it.run();
    }));
    const first = menu.querySelector("button:not([disabled])");
    if (first) first.focus();
    if (list.some((it) => it.lazy)) {
      // the refinements are checked (a second or two); then the menu is drawn again, in the same place
      setTimeout(() => { if (!menu) return; refinements(); openMenu(x, y); schedulePane(); }, 30);
    }
  }
  function menuKeys(e) {
    if (!menu) return false;
    const bs = [...menu.querySelectorAll("button:not([disabled])")];
    const i = bs.indexOf(document.activeElement);
    if (e.key === "Escape") { closeMenu(); ed.focus(); }
    else if (e.key === "ArrowDown" && bs.length) bs[(i + 1) % bs.length].focus();
    else if (e.key === "ArrowUp" && bs.length) bs[(i - 1 + bs.length) % bs.length].focus();
    else return false;
    e.preventDefault();
    return true;
  }

  // ---------------------------------------------------------------- the palette: grey out what is not grammatical here
  function markPalette() {
    const box = o.palette && o.palette(), py = o.py();
    if (!box || !py || !o.insertEdit) return;
    const bs = [...box.querySelectorAll(".prow:not(.here) button")].filter((b) => !b.disabled || b.dataset.sdis);
    const eds = bs.map((b) => o.insertEdit(b));
    const idx = eds.map((e, i) => (e ? i : -1)).filter((i) => i >= 0);
    const ok = idx.length ? JSON.parse(py.web_valid(o.lang, ed.value, JSON.stringify(idx.map((i) => eds[i])))) : [];
    bs.forEach((b) => { if (b.dataset.sdis) { b.disabled = false; delete b.dataset.sdis; b.title = ""; } });
    idx.forEach((i, k) => {
      if (!ok[k]) { bs[i].disabled = true; bs[i].dataset.sdis = "1"; bs[i].title = "not grammatical at the cursor"; }
    });
  }

  // ---------------------------------------------------------------- the pane mirror ("at the cursor")
  function schedulePane() { clearTimeout(paneTimer); paneTimer = setTimeout(pane, 150); }
  function pane() {
    const box = o.pane && o.pane();
    if (!box || !o.py()) return;
    markPalette();
    const r0 = opsHere();
    if (r0.stage_selected && o.lang === "zs" && !refsCached()) {
      // a whole stage is selected: its refinements are wanted, so check them now (not on every caret move)
      box.innerHTML = `<span class="lab">at the cursor</span><span class="mute">checking the refinements…</span>`;
      setTimeout(() => { refinements(); pane(); }, 30);
      return;
    }
    const list = items(false);
    let h = `<span class="lab">at the cursor</span>`, g = null;
    list.forEach((it, i) => {
      if (it.group !== g) { g = it.group; h += `<span class="pg">${esc(GROUP[g] || g)}</span>`; }
      h += it.lazy ? `<button data-i="${i}" class="lazy">refinements of this stage…</button>`
        : `<button data-i="${i}"${it.title ? ` title="${esc(it.title)}"` : ""}>${esc(it.label)}</button>`;
    });
    if (!list.length) h += `<span class="mute">nothing to do here</span>`;
    h += `<span class="mute hint">(the same as the right-click menu)</span>`;
    box.innerHTML = h;
    box.querySelectorAll("button").forEach((btn) => btn.addEventListener("click", () => {
      const it = list[+btn.dataset.i];
      if (!it.lazy) { it.run(); return; }
      btn.textContent = "checking…"; btn.disabled = true;
      setTimeout(() => { refinements(); pane(); }, 30);
    }));
  }

  // ---------------------------------------------------------------- wiring
  ed.addEventListener("contextmenu", (e) => {
    if (!o.py()) return;                       // before the checker loads, the browser's own menu
    e.preventDefault();
    setTimeout(() => openMenu(e.clientX, e.clientY), 0);
  });
  ed.addEventListener("keydown", (e) => {
    const arrow = /^Arrow(Up|Down|Left|Right)$/.test(e.key);
    if (arrow && o.py() && e.shiftKey && !e.altKey && !e.ctrlKey && !e.metaKey) {
      e.preventDefault();          // IDE Step 9: Shift+arrows move by syntax, not by character
      ({ ArrowUp: zoomOut, ArrowDown: zoomFirst, ArrowLeft: () => move(-1), ArrowRight: () => move(1) })[e.key]();
    } else if (arrow && o.py() && e.altKey && !e.shiftKey && !e.ctrlKey && !e.metaKey && (e.key === "ArrowUp" || e.key === "ArrowDown")) {
      e.preventDefault();
      e.key === "ArrowUp" ? zoomOut() : zoomBack();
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
  return { refresh: schedulePane, zoomIn, zoomOut, zoomBack, zoomFirst, move, openMenu, items, markPalette };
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
