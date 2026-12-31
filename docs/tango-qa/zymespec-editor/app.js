// ZymeSpec editor and refinement checker (IDE Steps 4 and 5, Susan Stepney, 30 Dec 2026; exploratory).
// IDE Step 5: the Refinement tab shows every chain (the cursor's first); links have their own tab (Links), with
// buttons to the plan and its ZymeCode.
// The checker is analyses/zymespec_ide4.py itself, run by Pyodide (with zymeplan_zp15.py, for plan links):
// web_check, web_format and web_latex are its web interface. This file is the editor, in the style of the
// ZymePlan editor: highlighting, a palette, problems, the refinement of the chain at the cursor, typeset view.
"use strict";
const $ = (id) => document.getElementById(id);
const ed = $("ed"), hl = $("hl"), gutter = $("gutter");
const LH = 19;
let Z = null, S = null, SPECS = [], lastIssues = [], lastRes = null, checkTimer = null, refTimer = null;
let CTX = { lib: [], plans: [] }, ctxJson = "{}", LIBPROPS = [];
const esc = (s) => String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");
// IBM Plex has no ∉: the browser builds it from ∈ and a combining slash it also lacks, so it shows as ∈. Draw it
// from a font that has it, one character wide so the highlighting stays aligned with the text area's caret.
const fixGlyphs = (h) => h.replace(/∉/g, '<span class="ni">∉</span>');

// ---------------------------------------------------------------- highlighting (display only)
const TOK = /(%--.*|--.*)|(\b(?:where|plan|table|in)\b)|([≜⊑])|([⋗▶→])|(\b[a-z][a-z0-9]*(?:-[a-z0-9]+)*\b)|(\b[A-Z][A-Z0-9]*[′']*|⊥)|([^%\-≜⊑⋗▶→A-Za-z⊥]+|.)/g;

function hlLine(line) {
  let out = "", afterPlan = false;
  line.replace(TOK, (m, cm, kw, st, op, dn, nm) => {
    if (cm) out += `<span class="cm">${esc(cm)}</span>`;
    else if (kw) { out += `<span class="kw">${esc(kw)}</span>`; if (kw === "plan" || kw === "table") afterPlan = true; }
    else if (st) out += `<span class="st">${esc(st)}</span>`;
    else if (op) out += `<span class="op">${esc(op)}</span>`;
    else if (dn) { out += `<span class="${afterPlan ? "lk" : "dn"}">${esc(dn)}</span>`; afterPlan = false; }
    else if (nm) out += `<span class="nm">${esc(nm)}</span>`;
    else out += esc(m);
    return m;
  });
  return out;
}

function render() {
  const lines = ed.value.split("\n");
  const bad = new Set(lastIssues.filter((e) => e.line).map((e) => e.line));
  hl.innerHTML = fixGlyphs(lines.map((l, i) => bad.has(i + 1) ? `<span class="errline">${hlLine(l) || " "}</span>` : hlLine(l))
    .join("\n") + "\n");
  const cur = caretLine();
  gutter.innerHTML = lines.map((_, i) => {
    const c = bad.has(i + 1) ? "bad" : (i + 1 === cur ? "cur" : "");
    return c ? `<span class="${c}">${i + 1}</span>` : String(i + 1);
  }).join("\n") + "\n";
  syncScroll();
}

function syncScroll() { hl.scrollTop = ed.scrollTop; hl.scrollLeft = ed.scrollLeft; gutter.scrollTop = ed.scrollTop; }
function caretLine() { return ed.value.slice(0, ed.selectionStart).split("\n").length; }

function gotoLine(n) {
  const lines = ed.value.split("\n");
  let pos = 0;
  for (let i = 0; i < n - 1 && i < lines.length; i++) pos += lines[i].length + 1;
  ed.focus();
  ed.setSelectionRange(pos, pos + (lines[n - 1] || "").length);
  ed.scrollTop = Math.max(0, (n - 4) * LH);
  render(); refine();
}

// ---------------------------------------------------------------- the checker
async function loadChecker() {
  try {
    const py = await loadPyodide();
    for (const f of ["zymeplan_zp15.py", "zymespec_ide4.py", "zyme_struct.py"]) {      // IDE Step 8: zyme_struct
      py.FS.writeFile(f, await (await fetch(f, { cache: "no-cache" })).text());
    }
    py.runPython("import sys; sys.path.insert(0, '.')");
    Z = py.pyimport("zymespec_ide4");
    S = py.pyimport("zyme_struct");
    $("status").textContent = "Checker ready.";
    $("status").className = "status ok";
    ed.value = laid(ed.value).text; ed.setSelectionRange(0, 0); ed.scrollTop = 0; fmtLine = 1;
    render(); check(); palette(); SE.refresh();
  } catch (e) {
    $("status").textContent = "Could not load the checker: " + e;
    $("status").className = "status bad";
  }
}

function setContext(ctx) {
  CTX = { lib: ctx.lib || [], plans: ctx.plans || [] };
  ctxJson = JSON.stringify(CTX);
  LIBPROPS = [];
  for (const t of CTX.lib) {
    for (const m of t.matchAll(/^([a-z][a-z0-9]*(?:-[a-z0-9]+)*)\(([^)]*)\)\s*≜/gm)) {
      if (!LIBPROPS.some((p) => p.name === m[1])) LIBPROPS.push({ name: m[1], head: `${m[1]}(${m[2]})` });
    }
  }
  if (Z) { check(); palette(); }
}

function check() {
  if (!Z) return;
  const r = JSON.parse(Z.web_check(ed.value, ctxJson));
  lastIssues = r.issues; lastRes = r.results;
  const n = r.issues.length;
  $("pcount").textContent = n || "";
  $("pcount").className = "count" + (n ? " bad" : "");
  const box = $("tab-problems");
  const nc = r.results.chains.length;
  const unchecked = r.results.chains.reduce((k, c) => k + c.stages.filter((s) => s.status === "unchecked").length, 0);
  if (!n) {
    box.innerHTML = `<p class="okmsg">No problems.</p><p>${nc} chain${nc === 1 ? "" : "s"} checked: every stage can
      hold and refines the stage before it, and every link's plan meets the stage it refines${unchecked ?
      ` (${unchecked} stage${unchecked === 1 ? "" : "s"} could not be checked; see the Refinement tab)` : ""}.</p>`;
    $("status").textContent = `Checked: ${nc} chain${nc === 1 ? "" : "s"}, no problems.`;
    $("status").className = "status ok";
  } else {
    const kinds = Object.entries(r.summary).map(([k, v]) => `${v} ${k}`).join(", ");
    box.innerHTML = r.issues.map((e) => `<div class="prob ${e.kind}" data-line="${e.line || ""}">
        <span class="k">${e.kind}</span>${e.line ? `<span class="ln">line ${e.line}</span> ` : ""}${esc(e.msg)}
        ${e.fix ? `<span class="fix">suggestion: ${esc(e.fix)}</span>` : ""}</div>`).join("");
    $("status").textContent = `Problems: ${kinds}.`;
    $("status").className = "status bad";
  }
  box.innerHTML += lawsHtml(r.results.laws);
  box.querySelectorAll("[data-line]").forEach((d) => d.addEventListener("click", () => {
    if (d.dataset.line) gotoLine(+d.dataset.line);
  }));
  render();
  refine();
  links();
  typeset();
  if (zsEmbed.onChecked) zsEmbed.onChecked();
}

function lawsHtml(laws) {
  if (!laws.length) return "";
  const n = (s) => laws.filter((l) => l.status === s).length;
  return `<h2 class="sec" style="margin-top:12px">Laws (formulas with ≡ or ⇒ at the top)</h2>
    <p class="mute">${n("holds")} hold, ${n("fails")} fail, ${n("unchecked")} not checked (within the bound).</p>
    <ul class="laws">` + laws.filter((l) => l.status !== "holds").map((l) =>
    `<li data-line="${l.line}" class="${l.status === "fails" ? "bad" : "un"}">line ${l.line}: ${l.status === "fails" ?
      "fails, for example " : "not checked: "}${esc(l.why)}${l.structure ? ` (${esc(l.structure)})` : ""}</li>`).join("") +
    `</ul>` + (laws.some((l) => l.warning) ? `<p class="mute">Some laws were checked with shorter words: ` +
    laws.filter((l) => l.warning).map((l) => `line ${l.line}`).join(", ") + `.</p>` : "");
}

function scheduleCheck() { clearTimeout(checkTimer); checkTimer = setTimeout(check, 350); }
function scheduleRefine() { clearTimeout(refTimer); refTimer = setTimeout(refine, 120); }

// ---------------------------------------------------------------- the refinement of the chain at the cursor
function chainAt(line) {
  if (!lastRes) return null;
  let c = null;
  for (const x of lastRes.chains) if (x.line <= line) c = x;
  return c;
}

function refine() {
  const box = $("tab-refine");
  if (!lastRes) { box.innerHTML = `<p class="mute">The checker is loading.</p>`; return; }
  if (!lastRes.chains.length) { box.innerHTML = `<p class="mute">This spec has no definitions (refinement chains).</p>`; return; }
  // IDE Step 5: like Problems and Typeset, the tab shows the whole spec. The chain the cursor is in comes first and
  // is marked; the others follow, so loading a spec and opening the tab shows every chain.
  const cur = chainAt(caretLine());
  const order = cur ? [cur].concat(lastRes.chains.filter((c) => c !== cur)) : lastRes.chains;
  box.innerHTML = fixGlyphs(order.map((c) => chainHtml(c, c === cur)).join(""));
  box.querySelectorAll(".stg").forEach((d) => d.addEventListener("click", () => gotoLine(+d.dataset.line)));
  box.querySelectorAll("[data-golinks]").forEach((b) => b.addEventListener("click", (e) => { e.stopPropagation(); showTabByName("links"); }));
}

function chainHtml(c, isCur) {
  let h = `<h2 class="sec">${esc(c.name)}${isCur ? ` <span class="mute">(the cursor is here)</span>` : ""}</h2>`;
  if (c.bound) h += `<p class="mute">Checked over ${esc(c.bound)}, and every way the parameters can be equal or distinct.</p>`;
  if (!c.stages.length) h += `<p class="mute">${c.notes.map(esc).join("<br>")}</p>`;
  c.stages.forEach((s, i) => {
    if (i) h += `<div class="sqsub">⊑ ${s.refines === "strictly" ? "refines" : s.refines === "equivalent" ? "equivalent (refines, resolving nothing)" :
      s.refines === "no" ? "does not refine" : s.kind === "plan" ? "link" : "not checked"}</div>`;
    const badge = s.status === "ok" ? `<span class="b ok">ok</span>` : s.status === "bad" ? `<span class="b bad">problem</span>` :
      `<span class="b un">not checked</span>`;
    h += `<div class="stg" data-line="${s.line}"><div class="h"><span class="n">stage ${s.stage}</span>${badge}
      <span class="mute">line ${s.line}</span></div>`;
    if (s.kind === "plan") {
      h += `<div>link to the ZymePlan ${s.table ? "table" : "definition"} <b>${esc(s.plan)}</b>${s.file ? ` in <i>${esc(s.file)}</i>` : ""}:
        <button data-golinks="1">details in Links</button></div>`;
    } else if (s.admits) {
      h += `<ul>` + s.admits.map((a) => `<li>${esc(a.pair)}: ${a.n === 1 ? "one outcome" : `${a.n} outcomes`}: ` +
        a.show.map((x) => `<span class="sq">${esc(x.split(" → ")[1] || x)}</span>`).join(", ") + (a.n > a.show.length ? ", …" : "") + `</li>`).join("") + `</ul>`;
    }
    if (s.why) h += `<div class="mute">${esc(s.why)}</div>`;
    if (s.structure) h += `<div class="mute">with strand structure: ${esc(s.structure)}</div>`;
    h += `</div>`;
  });
  const notes = c.notes.filter((n) => !/not checked/.test(n));
  if (notes.length) h += `<p class="mute">${notes.map(esc).join("<br>")}</p>`;
  return h;
}

// ---------------------------------------------------------------- links: ZymeSpec → ZymePlan → ZymeCode (IDE Step 5)
// Every chain that ends in a plan link, with the plan's specification read as reactions, and buttons to open the
// plan and its ZymeCode. In the IDE these go to its tabs; on its own, the editor opens the ZymePlan editor.
function links() {
  const box = $("tab-links");
  if (!lastRes) { box.innerHTML = `<p class="mute">The checker is loading.</p>`; return; }
  const rows = [];
  for (const c of lastRes.chains) for (const s of c.stages) if (s.kind === "plan") rows.push([c, s]);
  const none = lastRes.chains.length - new Set(rows.map(([c]) => c)).size;
  let h = `<p class="mute">ZymeSpec → ZymePlan → ZymeCode. A chain whose last stage is <code>⊑ plan …</code> links to a plan;
    the plan compiles to ZymeCode (strands A and B).${none ? ` ${none} chain${none === 1 ? " has" : "s have"} no link yet.` : ""}</p>`;
  if (!rows.length) h += `<p class="mute">No links in this spec.</p>`;
  for (const [c, s] of rows) {
    const badge = s.status === "ok" ? `<span class="b ok">ok</span>` : s.status === "bad" ? `<span class="b bad">problem</span>` : `<span class="b un">not checked</span>`;
    h += `<div class="stg" data-line="${s.line}"><div class="h"><span class="n">${esc(c.name)}</span> ⊑ <b>plan ${s.table ? "table " : ""}${esc(s.plan)}</b>${badge}
      <span class="mute">line ${s.line}</span></div>`;
    if (s.file) h += `<div>from <i>${esc(s.file)}</i></div>`;
    if (s.clash) h += `<div class="zbad">name clash: also defined, differently, in ${s.clash.map((x) => `<i>${esc(x)}</i>`).join(", ")}; rename your own plan so the name is unique</div>`;
    if (s.plan_lines) h += `<ul>${s.plan_lines.map((x) => `<li class="sq">${esc(x)}</li>`).join("")}</ul>`;
    if (s.note) h += `<div class="mute">${esc(s.note)}</div>`;
    if (s.also_note) h += `<div class="mute">${esc(s.also_note)}</div>`;
    if (s.why) h += `<div class="mute">${esc(s.why)}</div>`;
    if (s.file) h += `<div style="margin-top:4px"><button data-open="${esc(s.file)}" data-def="${esc(s.plan)}">open the plan (ZymePlan)</button>
      <button data-code="${esc(s.file)}" data-def="${esc(s.plan)}">open its ZymeCode</button></div>`;
    h += `</div>`;
  }
  box.innerHTML = fixGlyphs(h);
  box.querySelectorAll(".stg").forEach((d) => d.addEventListener("click", (e) => { if (!e.target.closest("button")) gotoLine(+d.dataset.line); }));
  box.querySelectorAll("[data-open]").forEach((b) => b.addEventListener("click", () => {
    if (zsEmbed.onOpenPlan) zsEmbed.onOpenPlan(b.dataset.open, b.dataset.def);
    else window.open("../zymeplan-editor/", "_blank");
  }));
  box.querySelectorAll("[data-code]").forEach((b) => b.addEventListener("click", () => {
    if (zsEmbed.onOpenCode) zsEmbed.onOpenCode(b.dataset.code, b.dataset.def);
    else window.open("../zymeplan-editor/#code", "_blank");
  }));
}

function showTabByName(name) {
  const b = document.querySelector(`.tabs button[data-tab="${name}"]`);
  if (b) b.click();
}

// ---------------------------------------------------------------- the palette
const SYMS = ["≜", "⊑", "⋗", "▶", "→", "⊥", "′", "¬", "∧", "∨", "⇒", "≡", "∈", "∉", "≠", "≤", "≥", "#", "\\"];

function palette() {
  const box = $("palbody");
  const own = [...ed.value.matchAll(/^([a-z][a-z0-9]*(?:-[a-z0-9]+)*)\(([^)]*)\)\s*≜/gm)].map((m) => ({ name: m[1], head: `${m[1]}(${m[2]})` }));
  const props = own.concat(LIBPROPS.filter((p) => !own.some((o) => o.name === p.name)));
  let h = `<div class="prow syms"><span class="lab">symbols</span>` + SYMS.map((s) => `<button data-ins="${esc(s)}">${s === "∉" ? fixGlyphs(s) : esc(s)}</button>`).join("") + `</div>`;
  h += `<div class="prow"><span class="lab">reaction</span><button data-ins="A ⋗ B → [A′, B′] + L">A ⋗ B → [A′, B′] + L</button>
    <button data-ins="A ⋗ B → [A, B, B]">A ⋗ B → [A, B, B]</button><button data-ins="A ▶ B">A ▶ B</button></div>`;
  h += `<div class="prow"><span class="lab">where</span><button data-ins=" where ">where</button>
    <button data-ins="#B in [A′, B′] + L = #B in [A, B] + 1">#B in [A′, B′] + L = #B in [A, B] + 1</button>
    <button data-ins="L \\ {A, B} ≠ [ ]">L \\ {A, B} ≠ [ ]</button></div>`;
  h += `<div class="prow"><span class="lab">property</span><select id="prop">${props.map((p) => `<option>${esc(p.head)}</option>`).join("")}</select>
    <button id="propGo">insert</button></div>`;
  h += `<div class="prow"><span class="lab">structure</span><button id="stageGo">new stage ⊑</button>
    <button data-ins="plan copyoff(A, B)">plan link</button><button data-ins="plan table parasite(P = PAR, R = P16)">table link</button></div>`;
  box.innerHTML = h;
  box.querySelectorAll("[data-ins]").forEach((b) => b.addEventListener("click", () => insertAt(b.dataset.ins)));
  $("propGo").onclick = () => insertAt($("prop").value);
  $("stageGo").onclick = () => newStage();
}

// IDE Step 8: the syntax-directed menu (right-click, Shift+F10 or Ctrl+.; Alt+↑/↓ to zoom), from zyme_struct.py
function applySel(t, a, b) {
  applyText(t);
  ed.focus();
  ed.setSelectionRange(a, b);
  fmtLine = caretLine();
  render(); scheduleRefine();
}
const SE = new StructEdit({
  ed, lang: "zs", py: () => S, ctx: () => ctxJson, apply: applySel, lineHeight: LH,
  inserts: () => StructEdit.paletteInserts($("palbody")), pane: () => $("here"),
  moved: () => { render(); scheduleRefine(); },
  // IDE Step 9: what each palette button would insert, so buttons that would give a syntax error are greyed out
  palette: () => $("palbody"),
  insertEdit: (b) => {
    const t = b.dataset.ins !== undefined ? b.dataset.ins : b.id === "propGo" ? $("prop").value : null;
    return t === null ? null : [[ed.selectionStart, ed.selectionEnd, t]];
  },
});

function insertAt(s) {
  ed.focus();
  if (!document.execCommand("insertText", false, s)) {
    ed.setRangeText(s, ed.selectionStart, ed.selectionEnd, "end");
  }
  localStorage.setItem("zsText", ed.value);
  render(); scheduleCheck();
}

function newStage() {
  const lines = ed.value.split("\n");
  let at = caretLine();
  while (at < lines.length && lines[at] && (/^\s/.test(lines[at]) && !/^\s*⊑/.test(lines[at]))) at++;
  lines.splice(at, 0, "⊑", "  ");
  applyText(lines.join("\n"), at + 2, 2);
}

// ---------------------------------------------------------------- typeset view
function tsLine(line) {
  const m = line.match(/^(.*?)(%--.*|--.*)?$/);
  let code = esc(m[1]), cm = m[2] ? ` <span class="cm">${esc(m[2])}</span>` : "";
  code = code.replace(/-&gt;/g, "→")
    .replace(/\b(where|plan|table|in)\b/g, '<span class="kw">$1</span>')
    .replace(/(^|[^A-Za-z0-9_-])([A-Z]+)(\d*)([′']*)(?![A-Za-z0-9])/g, (all, pre, b, d, pr) =>
      b === "XOR" ? all : `${pre}<i>${b}</i>${d ? `<sub>${d}</sub>` : ""}${pr.replace(/'/g, "′")}`);
  const ind = m[1].match(/^ */)[0].length;
  const st = /^\s*⊑\s*$/.test(m[1]) ? " st" : "";
  return `<div class="tl${st}" style="padding-left:${0.7 * ind}em">${code.replace(/^ +/, "")}${cm}</div>`;
}

function typeset() {
  const t = Z ? JSON.parse(Z.web_format(ed.value, null)).text : ed.value;
  $("tab-typeset").innerHTML = fixGlyphs(t.split("\n").map(tsLine).join(""));
}

// ---------------------------------------------------------------- layout as you go (format_spec in zymespec_ide4.py)
let fmtLine = 0, undoing = false;
const prettyOn = () => localStorage.getItem("zsPretty") !== "0";

function laid(t) {
  if (Z && prettyOn()) return JSON.parse(Z.web_format(t, null));
  return { text: t, where: t.split("\n").map((_, i) => i + 1) };
}

const lineStart = (lines, n) => lines.slice(0, n - 1).reduce((k, l) => k + l.length + 1, 0);

// Replace the text by t as ONE undoable edit, then put the caret at (line, col) (as the ZymePlan editor does).
function applyText(t, line, col) {
  const old = ed.value, st = ed.scrollTop;
  if (t !== old) {
    let a = 0, b = 0;
    while (a < old.length && a < t.length && old[a] === t[a]) a++;
    while (b < old.length - a && b < t.length - a && old[old.length - 1 - b] === t[t.length - 1 - b]) b++;
    ed.focus();
    ed.setSelectionRange(a, old.length - b);
    let ok = false;
    try { ok = document.execCommand("insertText", false, t.slice(a, t.length - b)); } catch (e) { ok = false; }
    if (!ok || ed.value !== t) ed.value = t;
    ed.scrollTop = st;
  }
  if (line) {
    const nl = t.split("\n"), L = Math.max(1, Math.min(line, nl.length));
    const pos = lineStart(nl, L) + Math.min(col === undefined ? 0 : col, nl[L - 1].length);
    ed.focus();
    ed.setSelectionRange(pos, pos);
  }
  fmtLine = caretLine();
  localStorage.setItem("zsText", ed.value);
  if (zsEmbed.onChange) zsEmbed.onChange();
  render(); scheduleCheck(); scheduleRefine();
}

function pretty(keep) {
  if (!Z || !prettyOn()) return;
  const r = JSON.parse(Z.web_format(ed.value, keep));
  if (r.text === ed.value) return;
  const lines = ed.value.split("\n"), cl = caretLine();
  const col = ed.selectionStart - lineStart(lines, cl);
  const nl = r.text.split("\n"), to = r.where[cl - 1];
  const c = keep ? col : Math.min(col + (nl[to - 1].length - lines[cl - 1].length), nl[to - 1].length);
  applyText(r.text, to, Math.max(0, c));
}

function caretMoved() {
  const l = caretLine();
  if (l !== fmtLine) { fmtLine = l; if (!undoing) pretty(l); }
}

function defAtCursor() {
  const c = chainAt(caretLine());
  if (c) return c.name;
  const m = ed.value.match(/^([a-z][a-z0-9]*(?:-[a-z0-9]+)*)\s*\(/m);
  return m ? m[1] : null;
}

function specName() { return (defAtCursor() || "spec").replace(/[^A-Za-z0-9_-]/g, "_"); }

function download(name, type, text) {
  const a = document.createElement("a");
  a.href = URL.createObjectURL(new Blob([text], { type }));
  a.download = name;
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}

// ---------------------------------------------------------------- wiring
function setText(t) {
  ed.value = laid(t).text;
  ed.setSelectionRange(0, 0);
  ed.scrollTop = 0;
  lastIssues = [];
  fmtLine = 1; undoing = false;
  render(); check(); palette();
}

function showLoaded(i) {
  $("spec").value = "";
  $("loaded").textContent = i >= 0 ? `loaded: ${SPECS[i].name}` : "";
}

async function init() {
  const man = await (await fetch("specs.json", { cache: "no-cache" })).json();
  SPECS = man.specs;
  $("ver").textContent = `${man.checker} (sha256 ${man.sha256.slice(0, 12)}…, built ${man.built})`;
  const groups = {};
  SPECS.forEach((p, i) => { (groups[p.group] = groups[p.group] || []).push([i, p]); });
  $("spec").innerHTML = `<option value="" disabled>Load a spec…</option>` + Object.entries(groups).map(([g, ps]) => `<optgroup label="${esc(g)}">` +
    ps.map(([i, p]) => `<option value="${i}">${esc(p.name)}</option>`).join("") + "</optgroup>").join("");
  if (!EMBED) {
    const lib = await (await fetch("zymespec_defs.txt", { cache: "no-cache" })).text();
    const plans = await (await fetch("../zymeplan-editor/plans.json", { cache: "no-cache" })).json();
    setContext({ lib: [lib], plans: plans.plans.filter((p) => p.group !== "Start" && !p.group.startsWith("With an error"))
      .map((p) => ({ name: p.name, text: p.text })) });
  }
  const saved = localStorage.getItem("zsText");
  setText(saved && location.hash === "#keep" ? saved : SPECS[0].text);
  showLoaded(EMBED ? -1 : 0);
  $("spec").onchange = () => {
    const i = +$("spec").value;
    applyText(laid(SPECS[i].text).text, 1, 0);
    ed.scrollTop = 0;
    check();
    showLoaded(i);
  };
  ed.addEventListener("input", (e) => {
    if (e.inputType) undoing = e.inputType.startsWith("history");
    localStorage.setItem("zsText", ed.value);
    if (zsEmbed.onChange) zsEmbed.onChange();
    render(); scheduleCheck();
  });
  ed.addEventListener("scroll", syncScroll);
  ["click", "keyup"].forEach((ev) => ed.addEventListener(ev, () => { caretMoved(); render(); scheduleRefine(); }));
  $("pretty").checked = prettyOn();
  $("pretty").onchange = () => { localStorage.setItem("zsPretty", $("pretty").checked ? "1" : "0"); pretty(null); };
  ed.addEventListener("keydown", (e) => {
    if (e.key === "Enter" && !e.shiftKey && Z && prettyOn()) {
      // a new line continues the item (indented 2), and the line left is laid out: one undoable edit
      e.preventDefault();
      undoing = false;
      const v = ed.value, cl = caretLine();
      const t = v.slice(0, ed.selectionStart) + "\n  " + v.slice(ed.selectionEnd);
      const r = JSON.parse(Z.web_format(t, cl + 1));
      applyText(r.text, r.where[cl], 2);
      return;
    }
    if (e.key === "Tab") {
      e.preventDefault();
      if (!document.execCommand("insertText", false, "  ")) {
        ed.setRangeText("  ", ed.selectionStart, ed.selectionEnd, "end");
        ed.dispatchEvent(new Event("input"));
      }
    }
  });
  document.querySelectorAll(".tabs button").forEach((b) => b.addEventListener("click", () => {
    document.querySelectorAll(".tabs button").forEach((x) => x.classList.toggle("on", x === b));
    document.querySelectorAll(".tab").forEach((t) => t.classList.toggle("on", t.id === "tab-" + b.dataset.tab));
  }));
  $("newdef").onclick = () => {
    const t = "\n\nnewspec(A ⋗ B) ≜\n  repl2(A ⋗ B)                -- the specification\n⊑\n  A ⋗ B → [A, B, B]           -- a refinement: the outcome named\n";
    const f = laid(ed.value.replace(/\s*$/, "") + t);
    const n = f.text.split("\n").findLastIndex((l) => l.includes("the outcome named"));
    applyText(f.text, n + 1, 2);
  };
  $("dltext").onclick = () => download(`zymespec.${specName()}.txt`, "text/plain", laid(ed.value).text);
  $("dltex").onclick = () => { if (Z) download(`zymespec.${specName()}.tex`, "application/x-tex", Z.web_latex(ed.value)); };
  zsEmbed.inited = true;
  loadChecker();
}

// The IDE (Stringmol IDE shell) embeds this editor in an iframe (?embed=1 hides the header) and talks to it here.
const EMBED = new URLSearchParams(location.search).has("embed");
const zsEmbed = window.zsEmbed = {
  inited: false,
  ready: () => !!Z,
  getText: () => ed.value,
  setText: (t) => { setText(t); showLoaded(-1); localStorage.setItem("zsText", ed.value); },
  setContext: (ctx) => setContext(ctx),
  issues: () => lastIssues,
  results: () => lastRes,
  definitionAtCursor: () => defAtCursor(),
  gotoLine: (n) => gotoLine(n),
  setTheme: (t) => { document.documentElement.style.colorScheme = t || ""; },
  onChange: null, onChecked: null, onOpenPlan: null, onOpenCode: null,
  showTab: (name) => showTabByName(name),
};
if (EMBED) { document.body.classList.add("embed"); $("palette").open = false; }   // the IDE is narrower: the palette starts closed
init();
