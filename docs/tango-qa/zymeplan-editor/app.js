// ZymePlan editor and interpreter (ZP Step 16, Susan Stepney, 28 Dec 2026; exploratory).
// The checker is analyses/zymeplan_zp15.py itself, run by Pyodide: web_check, web_state and web_lower are its web
// interface. This file is the editor: highlighting, the palette of steps that make sense at the cursor, and panels.
"use strict";
const $ = (id) => document.getElementById(id);
const ed = $("ed"), hl = $("hl"), gutter = $("gutter");
const LH = 19;
let Z = null, S = null, PLANS = [], lastIssues = [], stateTimer = null, checkTimer = null, curState = null;
let ZC = null, zcKey = "";               // the ZymeCode compiler (ZP Step 21) and what it last compiled

// ---------------------------------------------------------------- highlighting (display only)
const esc = (s) => s.replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");
const TOK = /(%--.*|--.*)|(\.(?:start|end|bind)\b)|([≜⊑⋗▶])|(\b(?:sem|req):)|(\b(?:toggle|copy|to|cleave|skip|table|on)\b)|(\b[RWF]\b(?![_^.]))|(\b[A-Z][A-Z0-9]*(?:_\d+)?(?:\^(?:\{[\d,]+\}|\d+))?)|(\b[a-z][a-z0-9]*(?:-[a-z0-9]+)*\b)|([^%\-≜⊑⋗▶A-Za-z]+|.)/g;

function hlLine(line) {
  let out = "";
  line.replace(TOK, (m, cm, pl, st, fk, kw, ptr, atom, dn, other) => {
    if (cm) out += `<span class="cm">${esc(cm)}</span>`;
    else if (pl) out += esc(pl);                          // places: plain (Susan, ZP Step 17)
    else if (st) out += `<span class="st">${esc(st)}</span>`;
    else if (fk) out += `<span class="kw">${esc(fk)}</span>`;
    else if (kw) out += `<span class="kw">${esc(kw)}</span>`;
    else if (ptr) out += `<span class="p${ptr}">${ptr}</span>`;
    else if (atom) out += `<span class="at">${esc(atom)}</span>`;
    else if (dn) out += `<span class="dn">${esc(dn)}</span>`;
    else out += esc(m);
    return m;
  });
  return out;
}

function render() {
  const lines = ed.value.split("\n");
  const bad = new Set(lastIssues.filter((e) => e.line).map((e) => e.line));
  hl.innerHTML = lines.map((l, i) => bad.has(i + 1) ? `<span class="errline">${hlLine(l) || " "}</span>` : hlLine(l))
    .join("\n") + "\n";
  const cur = caretLine();
  gutter.innerHTML = lines.map((_, i) => {
    const c = bad.has(i + 1) ? "bad" : (i + 1 === cur ? "cur" : "");
    return c ? `<span class="${c}">${i + 1}</span>` : String(i + 1);
  }).join("\n") + "\n";
  syncScroll();
}

function syncScroll() {
  hl.scrollTop = ed.scrollTop; hl.scrollLeft = ed.scrollLeft; gutter.scrollTop = ed.scrollTop;
}

function caretLine() {
  return ed.value.slice(0, ed.selectionStart).split("\n").length;
}

function gotoLine(n) {
  const lines = ed.value.split("\n");
  let pos = 0;
  for (let i = 0; i < n - 1 && i < lines.length; i++) pos += lines[i].length + 1;
  ed.focus();
  ed.setSelectionRange(pos, pos + (lines[n - 1] || "").length);
  ed.scrollTop = Math.max(0, (n - 4) * LH);
  render(); scheduleState();
}

// ---------------------------------------------------------------- the interpreter
async function loadInterpreter() {
  try {
    const py = await loadPyodide();
    const src = await (await fetch("zymeplan_zp15.py", { cache: "no-cache" })).text();
    py.FS.writeFile("zymeplan_zp15.py", src);
    py.runPython("import sys; sys.path.insert(0, '.')");
    Z = py.pyimport("zymeplan_zp15");
    const zsrc = await (await fetch("zymecode_zp21.py", { cache: "no-cache" })).text();   // ZP Step 21
    py.FS.writeFile("zymecode_zp21.py", zsrc);
    ZC = py.pyimport("zymecode_zp21");
    py.FS.writeFile("zyme_struct.py", await (await fetch("zyme_struct.py", { cache: "no-cache" })).text());   // IDE Step 8
    S = py.pyimport("zyme_struct");
    $("zver").textContent = ZC.VERSION;
    $("status").textContent = "Interpreter ready.";
    $("status").className = "status ok";
    ed.value = laid(ed.value).text; ed.setSelectionRange(0, 0); ed.scrollTop = 0; fmtLine = 1;
    render(); check(); state(); SE.refresh();
  } catch (e) {
    $("status").textContent = "Could not load the interpreter: " + e;
    $("status").className = "status bad";
  }
}

function check() {
  if (!Z) return;
  const r = JSON.parse(Z.web_check(ed.value));
  lastIssues = r.issues;
  const n = r.issues.length;
  $("pcount").textContent = n || "";
  $("pcount").className = "count" + (n ? " bad" : "");
  const box = $("tab-problems");
  if (!n) {
    box.innerHTML = `<p class="okmsg">No problems.</p><p>${r.chains.length} chain${r.chains.length === 1 ? "" : "s"} checked:
      every stage executes, meets its specification and keeps the earlier stage's lines, and every final stage is
      implementable.</p>` + derivedHtml(r.chains);
    $("status").textContent = `Checked: ${r.chains.length} chain${r.chains.length === 1 ? "" : "s"}, no problems.`;
    $("status").className = "status ok";
  } else {
    const kinds = Object.entries(r.summary).map(([k, v]) => `${v} ${k}`).join(", ");
    box.innerHTML = r.issues.map((e, i) => `<div class="prob ${e.kind}" data-line="${e.line || ""}">
        <span class="k">${e.kind}</span>${e.line ? `<span class="ln">line ${e.line}</span> ` : ""}${esc(e.msg)}
        ${e.fix ? `<span class="fix">suggestion: ${esc(e.fix)}</span>` : ""}</div>`).join("") + derivedHtml(r.chains);
    $("status").textContent = `Problems: ${kinds}.`;
    $("status").className = "status bad";
    box.querySelectorAll(".prob").forEach((d) => d.addEventListener("click", () => {
      if (d.dataset.line) gotoLine(+d.dataset.line);
    }));
  }
  render();
  typeset();
}

function derivedHtml(chains) {
  const d = chains.filter((c) => c.derived.length);
  if (!d.length) return "";
  return `<h2 class="sec">Length conditions the copies need</h2><ul>` +
    d.map((c) => `<li><b>${esc(c.name)}</b>: ${c.derived.map(esc).join("; ")}</li>`).join("") + "</ul>";
}

function scheduleCheck() { clearTimeout(checkTimer); checkTimer = setTimeout(check, 250); }
function scheduleState() { clearTimeout(stateTimer); stateTimer = setTimeout(state, 120); }

function state() {
  if (!Z) return;
  const line = caretLine();
  const s = JSON.parse(Z.web_state(ed.value, line));
  curState = s;
  showState(s, line);
  palette(s, line);
  if ($("tab-zymecode").classList.contains("on")) zymecode();
}

const ptrSpan = (X) => `<span class="ptr${X}">${X}</span>`;

function showState(s, line) {
  const box = $("tab-state");
  if (!s.ok) { box.innerHTML = `<p class="mute">Line ${line}: ${esc(s.error.msg)}</p>`; return; }
  let h = `<div class="kv"><span class="k">line</span><span>${line}</span>
    <span class="k">definition</span><span>${esc(s.definition)} (strands ${s.strands.join(", ")})</span>
    <span class="k">stage</span><span>${s.stage}</span>`;
  if (s.kind === "use") { box.innerHTML = h + `<span class="k">this stage</span><span>a use of ${esc(s.use)}</span></div>`; return; }
  if (s.before_initial) { box.innerHTML = h + `<span class="k">state</span><span>before the initial line</span></div>`; return; }
  h += `<span class="k">strands now</span><span class="sline">${s.line.html}</span>`;
  for (const X of ["R", "W", "F"]) {
    const p = s.pointers[X];
    h += `<span class="k">${ptrSpan(X)}</span><span>on ${p.on}, ${p.at ? "at " + esc(p.at) : "position unknown"}</span>`;
  }
  if (s.pending) h += `<span class="k">copy</span><span>waiting for its schema: ${s.pending.map((x) => `<span class="sline">${x.html}</span>`).join(" or ")}</span>`;
  if (s.ended) h += `<span class="k">reaction</span><span>ended (a cleave emptied a strand)</span>`;
  if (s.derived.length) h += `<span class="k">length conditions</span><span>${s.derived.map(esc).join("<br>")}</span>`;
  if (s.issues.length) h += `<span class="k">problem</span><span>${s.issues.map((e) => esc(e.msg)).join("<br>")}</span>`;
  box.innerHTML = h + "</div>";
}

// ---------------------------------------------------------------- the syntax-directed palette
function opt(list, sel) {
  return list.map((p) => `<option value="${esc(p.tex)}"${p.tex === sel ? " selected" : ""}>${esc(p.tex)}</option>`).join("");
}

function palette(s, line) {
  const box = $("palbody");
  const auto = `<label class="chk"><input type="checkbox" id="autofill" ${localStorage.getItem("zpAuto") === "0" ? "" : "checked"}>
    fill in the schema after a copy or cleave when there is only one possibility</label>`;
  if (!s.ok && !ed.value.trim()) {
    box.innerHTML = `<p class="mute">An empty plan: click <b>New definition</b> for a definition to start from, or type one
      (<code>name(X ⋗ Y) ≜</code> and its stages).</p>`; return;
  }
  if (!s.ok) { box.innerHTML = `<p class="mute">${esc(s.error.msg)}.</p>`; return; }
  if (s.kind === "use") { box.innerHTML = `<p class="mute">This stage is a use of ${esc(s.use)}.</p>`; return; }
  if (s.before_initial) {
    const init = `{ ${s.strands.join(" , ")} }`;
    box.innerHTML = `<div class="prow"><span class="lab">initial line</span><button data-ins="${esc(init)}">${esc(init)}</button></div>`;
    wire(box); return;
  }
  const places = s.places.filter((p) => !p.tex.endsWith(".bind"));
  const binds = s.places.filter((p) => p.tex.endsWith(".bind"));
  const onR = places.filter((p) => p.on === s.pointers.R.on);
  let h = "";
  if (s.pending) {
    h += `<div class="prow"><span class="lab">the copy's line</span>` +
      s.pending.map((x) => `<button class="need" data-ins="${esc(x.tex)}">${x.html}</button>`).join("") + `</div>`;
  } else {
    h += `<div class="prow"><span class="lab">schema</span><button data-ins="${esc(s.line.tex)}">${s.line.html}</button>
      <span class="mute">(the state here)</span></div>`;
  }
  h += `<div class="prow"><span class="lab">move</span><select id="mvX"><option>F</option><option>R</option><option>W</option></select>
    <span>-></span><select id="mvP">${opt(places.concat(binds))}</select><button id="mvGo">insert</button>
    <button data-ins="R -> F">R -> F</button><button data-ins="W -> F">W -> F</button></div>`;
  h += `<div class="prow"><span class="lab">toggle</span>` + ["R", "W", "F"].map((X) => `<button data-ins="toggle ${X}">toggle ${X}</button>`).join("") + `</div>`;
  h += `<div class="prow"><span class="lab">copy</span><select id="cpP">${opt(onR)}</select><button id="cpGo" ${onR.length ? "" : "disabled"}>copy to</button>
    <button data-ins="copy">copy (to the end)</button></div>`;
  h += `<div class="prow"><span class="lab">cut</span><button data-ins="cleave">cleave</button><button data-ins="skip">skip</button></div>`;
  const facts = [];
  for (const X of ["R", "W", "F"]) {
    const p = s.pointers[X];
    if (p.at) facts.push(`{ sem: ${X} @ ${p.at} }`);
    facts.push(`{ sem: ${X} on ${p.on} }`);
  }
  h += `<div class="prow"><span class="lab">sem: (true here)</span>` + facts.map((f) => `<button data-ins="${esc(f)}">${esc(f)}</button>`).join("") + `</div>`;
  h += `<div class="prow"><span class="lab">req:</span><select id="rqB">${opt(binds)}</select><span>=</span>
    <select id="rqP">${opt(places)}</select><button id="rqGo">insert</button></div>`;
  h += `<div class="prow"><span class="lab">structure</span><button data-stage="1">new stage ⊑ ${s.initial.html}</button></div>`;
  box.innerHTML = h + auto;
  wire(box);
  $("mvGo").onclick = () => insertSteps([`${$("mvX").value} -> ${$("mvP").value}`]);
  $("cpGo").onclick = () => insertSteps([`copy to ${$("cpP").value}`]);
  $("rqGo").onclick = () => insertSteps([`{ req: ${$("rqB").value} = ${$("rqP").value} }`]);
  box.querySelector("[data-stage]").onclick = () => insertSteps([`⊑ ${s.initial.tex}`], true);
  SE.refresh();                     // IDE Step 9: grey out the buttons that are not grammatical here
}

// IDE Step 8: the syntax-directed menu (right-click, Shift+F10 or Ctrl+.; Alt+↑/↓ to zoom), from zyme_struct.py.
// Its "insert" items are this palette's buttons, so the menu and the palette offer the same things.
function applySel(t, a, b) {
  applyText(t);
  ed.focus();
  ed.setSelectionRange(a, b);
  fmtLine = caretLine();
  render(); scheduleState();
}
const SE = new StructEdit({
  ed, lang: "zp", py: () => S, apply: applySel, lineHeight: LH,
  inserts: () => StructEdit.paletteInserts($("palbody")), pane: () => $("here"),
  moved: () => { render(); scheduleState(); },
  // IDE Step 9: what each palette button would insert (as insertSteps does: a line after the cursor's line), so
  // buttons that would give a syntax error are greyed out
  palette: () => $("palbody"),
  insertEdit: (b) => {
    let t = null, flush = false;
    if (b.dataset.ins !== undefined) t = b.dataset.ins;
    else if (b.id === "mvGo") t = `${$("mvX").value} -> ${$("mvP").value}`;
    else if (b.id === "cpGo") t = `copy to ${$("cpP").value}`;
    else if (b.id === "rqGo") t = `{ req: ${$("rqB").value} = ${$("rqP").value} }`;
    else if (b.dataset.stage && curState && curState.initial) { t = `⊑ ${curState.initial.tex}`; flush = true; }
    if (t === null) return null;
    const v = ed.value;
    let e = v.indexOf("\n", ed.selectionStart);
    if (e < 0) e = v.length;
    return [[e, e, "\n" + (flush || t.startsWith("⊑") ? t : "    " + t)]];
  },
});

function wire(box) {
  box.querySelectorAll("[data-ins]").forEach((b) => b.addEventListener("click", () => insertSteps([b.dataset.ins])));
  const a = $("autofill");
  if (a) a.onchange = () => localStorage.setItem("zpAuto", a.checked ? "1" : "0");
}

function insertSteps(steps, flush) {
  const lines = ed.value.split("\n");
  const at = caretLine();
  const ins = steps.map((s) => (flush || s.startsWith("⊑") ? s : "    " + s));
  lines.splice(at, 0, ...ins);
  const f = laid(lines.join("\n"));
  applyText(f.text, f.where[at + ins.length - 1], Infinity);    // one undoable edit, already laid out
  const last = steps[steps.length - 1];
  check();
  state();
  const auto = localStorage.getItem("zpAuto") !== "0";
  if (auto && curState && curState.ok && /^(copy|cleave)\b/.test(last)) {
    if (curState.pending && curState.pending.length === 1) insertSteps([curState.pending[0].tex]);
    else if (!curState.pending && last === "cleave" && !curState.issues.length) insertSteps([curState.line.tex]);
  }
}

// ---------------------------------------------------------------- typeset view (Susan's conventions)
function tsLine(line) {
  const m = line.match(/^(.*?)(%--.*|--.*)?$/);
  let code = esc(m[1]), cm = m[2] ? `<span class="cm">${esc(m[2])}</span>` : "";
  code = code.replace(/-&gt;/g, "→")
    .replace(/\b([A-Z][A-Z0-9]*)(?:_(\d+))?(?:\^(?:\{([\d,]+)\}|(\d+)))?(?![a-z])/g, (all, b, i, p1, p2) => {
      if (/^[RWF]$/.test(b) && !i && !p1 && !p2) return `<span class="tt p${b}">${b}</span>`;
      const p = p1 || p2;
      return `<i>${b}</i>` + (i ? `<sub>${i}</sub>` : "") + (p ? `<sup>${p}</sup>` : "");
    })
    .replace(/\b(sem|req):/g, '<span class="kw">$1:</span>')
    .replace(/\b(toggle|copy|to|cleave|skip|table|on)\b/g, '<span class="kw">$1</span>');
  const ind = m[1].match(/^ */)[0].length;
  const st = /^\s*⊑\s*$/.test(m[1]) ? " st" : "";
  return `<div class="tl${st}" style="padding-left:${0.7 * ind}em">${code.replace(/^ +/, "")}${cm}</div>`;
}

function typeset() {
  const t = Z ? JSON.parse(Z.web_format(ed.value, null)).text : ed.value;
  $("tab-typeset").innerHTML = t.split("\n").map(tsLine).join("");
}

// ---------------------------------------------------------------- pretty printing as you go (ZP Step 17)
// The layout rules are format_plan in zymeplan_zp15.py (shared with the stand-alone interpreter). The caret's own
// line is left alone while you type in it, and laid out when you leave it.
let fmtLine = 0;
const prettyOn = () => localStorage.getItem("zpPretty") !== "0";

let undoing = false;      // after an undo or redo, leave the layout alone until the next real edit

// The text laid out (if pretty-printing is on), with where each old line went.
function laid(t) {
  if (Z && prettyOn()) return JSON.parse(Z.web_format(t, null));
  return { text: t, where: t.split("\n").map((_, i) => i + 1) };
}

const lineStart = (lines, n) => lines.slice(0, n - 1).reduce((k, l) => k + l.length + 1, 0);

// Replace the editor's text by t as ONE undoable edit (only the part that differs is replaced), then put the caret
// at (line, col). Every change the editor makes goes through here, so Ctrl+Z undoes it in one step (ZP Step 18).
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
    if (!ok || ed.value !== t) ed.value = t;                  // a browser without it: no undo, but the right text
    ed.scrollTop = st;
  }
  if (line) {
    const nl = t.split("\n"), L = Math.max(1, Math.min(line, nl.length));
    const pos = lineStart(nl, L) + Math.min(col === undefined ? 0 : col, nl[L - 1].length);
    ed.focus();
    ed.setSelectionRange(pos, pos);
  }
  fmtLine = caretLine();
  localStorage.setItem("zpText", ed.value);
  render(); scheduleCheck(); scheduleState();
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

// The name in a downloaded file's name, zymeplan.<name>.txt or .tex (ZP Step 20): the definition the cursor is in,
// else the plan's first definition (or table), else "plan".
function planName() {
  const d = curState && curState.ok && curState.definition && !curState.definition.includes("⋗") ? curState.definition : null;
  const m = ed.value.match(/^(?:table\s+([a-z][a-z0-9-]*)|([a-z][a-z0-9-]*)\s*(?:\([^)]*\))?\s*≜)/m);
  return (d || (m && (m[1] || m[2])) || "plan").replace(/[^A-Za-z0-9_-]/g, "_");
}

function download(name, type, text) {
  const a = document.createElement("a");
  a.href = URL.createObjectURL(new Blob([text], { type }));
  a.download = name;
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}

// ---------------------------------------------------------------- ZymeCode (ZP Step 21)
// The definition or table the cursor is in (the nearest one starting above it), else the plan's first one.
function defAtCursor() {
  const lines = ed.value.split("\n");
  const re = /^(?:table\s+([a-z][a-z0-9-]*)|([a-z][a-z0-9-]*)\s*(?:\([^)]*\))?\s*≜)/;
  for (let i = caretLine() - 1; i >= 0; i--) {
    const m = (lines[i] || "").match(re);
    if (m) return m[1] || m[2];
  }
  const m = ed.value.match(new RegExp(re.source, "m"));
  return m ? (m[1] || m[2]) : null;
}

const PART = { bind: "binding site", bindc: "complementary binding site", code: "code", fill: "filler", tag: "tag" };

function strandHtml(atoms) {
  return atoms.map((a) => `<span class="zatom" title="${esc(a.atom)}">` +
    a.parts.map(([k, t]) => `<span class="z${k}" title="${esc(a.atom)}: ${PART[k]}">${esc(t)}</span>`).join("") +
    `</span>`).join("");
}

function zymecode(force) {
  const box = $("tab-zymecode");
  if (!ZC) { box.innerHTML = `<p class="mute">The compiler is loading.</p>`; return; }
  const name = defAtCursor();
  if (!name) { box.innerHTML = `<p class="mute">Put the cursor in a definition or a table.</p>`; return; }
  const key = name + "\u0000" + ed.value;
  if (key === zcKey && !force) return;
  zcKey = key;
  const r = JSON.parse(ZC.web_compile(ed.value, name));
  if (!r.ok) {
    box.innerHTML = `<h2 class="sec">ZymeCode for ${esc(name)}</h2><div class="prob dynamic"><span class="k">cannot compile</span>${esc(r.error)}</div>`;
    return;
  }
  let h = `<h2 class="sec">ZymeCode for ${esc(name)}</h2>`;
  const allOk = r.entries.every((e) => e.ok);
  h += `<p class="${allOk ? "okmsg" : "zbad"}">${allOk ? "Run in the Python copy of smol, the strands do what the final schema says" : "The strands do not do what the final schema says"}` +
    r.entries.map((e) => (r.entries.length > 1 ? ` (${esc(e.entry)}: ${e.ok ? "yes" : "no"})` : "")).join("") + `.</p>`;
  h += `<div class="zlegend"><span class="zbind">binding site</span> <span class="zbindc">its complement</span> <span class="zcode">code</span> <span class="zfill">filler</span> <span class="ztag">tag</span> <span class="mute">(a thin line between subunits; hover for names)</span></div>`;
  for (const [m, atoms] of Object.entries(r.parts)) {
    h += `<div class="zmol"><span class="lab">${esc(m)}</span><span class="zstr mono">${strandHtml(atoms)}</span><span class="mute">${r.molecules[m].length} symbols</span></div>`;
  }
  for (const [m, ops] of Object.entries(r.codes)) {
    h += `<h2 class="sec">${esc(m)}'s code</h2><table class="zops">` +
      ops.map((o) => `<tr><td class="mono">${esc(o.text)}</td><td>${esc(o.why)}</td></tr>`).join("") + `</table>`;
  }
  for (const e of r.entries) {
    const pr = e.prob >= 0.99995 ? "1" : e.prob.toFixed(4);
    h += `<h2 class="sec">${esc(e.entry)} <button data-react="${esc(e.entry)}">react in the applet</button></h2><ul class="zres">
      <li>binding P = ${e.bind.toFixed(3)}; ${e.entry.split(" ⋗ ")[0] === e.entry.split(" ⋗ ")[1] ? "either strand may be strand 1 (they are the same)" : e.active === "x" ? "the initiator is strand 1" : "<b>the partner is strand 1</b>"}; ${e.steps} steps; ${esc(e.end)}</li>
      <li>chance it gives exactly the planned result: ${pr}${e.branches ? ` (every branch of its ? tests followed: ${e.branches} states)` : ""}</li>
      <li>strands after: ${e.final.map((x) => `<span class="mono">${esc(x)}</span>`).join(" , ")}</li>
      <li>products: ${e.products.length ? e.products.map((x) => `<span class="mono">${esc(x)}</span>`).join(" , ") : "none"}</li>
      ${e.ok ? "" : `<li class="zbad">planned: ${e.want.final.map(esc).join(" , ")}; products ${e.want.products.map(esc).join(" , ") || "none"}</li>`}</ul>`;
  }
  if (r.notes.length) h += `<h2 class="sec">Notes</h2><ul>` + r.notes.map((n) => `<li>${esc(n)}</li>`).join("") + `</ul>`;
  h += `<h2 class="sec">smol-react pairs</h2><pre class="mono zpairs">${esc(r.pairs)}</pre>
    <button id="zdl">Download pairs file</button> <span class="mute">run: smol-react zymecode.${esc(name)}.txt 20000 --final</span>`;
  box.innerHTML = h;
  // IDE Step 5: ZymePlan → ZymeCode. Each reaction opens in the reaction applet: in the IDE as a tab (onReact), on
  // its own in a new window.
  box.querySelectorAll("[data-react]").forEach((b) => b.addEventListener("click", () => {
    const [x, y] = b.dataset.react.split(" ⋗ ").map((t) => t.trim());
    if (zpEmbed.onReact) { zpEmbed.onReact({ name, entry: b.dataset.react, a: r.molecules[x], b: r.molecules[y], molecules: r.molecules }); return; }
    const q = new URLSearchParams({ a: r.molecules[x], b: r.molecules[y], seed: 1, max: 5000, mut: 0, p: "2222" });
    window.open(`../../applet.html#${q}`, "_blank");
  }));
  $("zdl").onclick = () => download(`zymecode.${name.replace(/[^A-Za-z0-9_-]/g, "_")}.txt`, "text/plain", r.pairs);
}

// ---------------------------------------------------------------- wiring
// A newly loaded plan: laid out before it is shown, and a fresh start for undo.
function setText(t) {
  ed.value = laid(t).text;
  ed.setSelectionRange(0, 0);
  ed.scrollTop = 0;
  lastIssues = [];
  fmtLine = 1; undoing = false;
  render(); check(); state();
}

function showLoaded(i) {
  $("plan").value = "";
  $("loaded").textContent = i >= 0 ? `loaded: ${PLANS[i].name}` : "";
}

async function init() {
  const man = await (await fetch("plans.json", { cache: "no-cache" })).json();
  PLANS = man.plans;
  $("ver").textContent = `${man.interpreter} (sha256 ${man.sha256.slice(0, 12)}…, built ${man.built})`;
  const groups = {};
  PLANS.forEach((p, i) => { (groups[p.group] = groups[p.group] || []).push([i, p]); });
  $("plan").innerHTML = `<option value="" disabled>Load a plan…</option>` + Object.entries(groups).map(([g, ps]) => `<optgroup label="${esc(g)}">` +
    ps.map(([i, p]) => `<option value="${i}">${esc(p.name)}</option>`).join("") + "</optgroup>").join("");
  const saved = localStorage.getItem("zpText");
  const first = PLANS.findIndex((p) => p.group !== "Start");      // open on copyoff; "new plan" is at the top
  setText(saved && location.hash === "#keep" ? saved : PLANS[first].text);
  showLoaded(first);
  // Choosing a plan always replaces the whole editor, even the plan already loaded (ZP Step 19, item 13): the menu
  // goes back to "Load a plan…" after each load, so choosing the same plan again is a change. The replacement is
  // one undoable edit, so Ctrl+Z brings back what was there.
  $("plan").onchange = () => {
    const i = +$("plan").value;
    applyText(laid(PLANS[i].text).text, 1, 0);
    ed.scrollTop = 0;
    lastIssues = [];
    check(); state();
    showLoaded(i);
  };
  ed.addEventListener("input", (e) => {
    if (e.inputType) undoing = e.inputType.startsWith("history");
    localStorage.setItem("zpText", ed.value); render(); scheduleCheck(); scheduleState(); });
  ed.addEventListener("scroll", syncScroll);
  ["click", "keyup"].forEach((ev) => ed.addEventListener(ev, () => { caretMoved(); render(); scheduleState(); }));
  $("pretty").checked = prettyOn();
  $("pretty").onchange = () => { localStorage.setItem("zpPretty", $("pretty").checked ? "1" : "0"); pretty(null); };
  ed.addEventListener("keydown", (e) => {
    if (e.key === "Enter" && !e.shiftKey && Z && prettyOn()) {
      // a new line starts as an action line, and the line left is laid out: one undoable edit
      e.preventDefault();
      undoing = false;
      const v = ed.value, cl = caretLine();
      const t = v.slice(0, ed.selectionStart) + "\n    " + v.slice(ed.selectionEnd);
      const r = JSON.parse(Z.web_format(t, cl + 1));
      applyText(r.text, r.where[cl], 4);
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
    if (b.dataset.tab === "zymecode") zymecode();
  }));
  $("zcode").onclick = () => document.querySelector('.tabs button[data-tab="zymecode"]').click();
  $("lower").onclick = () => {
    if (!Z || !curState || !curState.ok) return;
    const name = curState.definition.includes("⋗") ? null : curState.definition;
    const r = JSON.parse(Z.web_lower(ed.value, name));
    if (!r.ok) { $("status").textContent = "Cannot lower: " + r.error.msg; return; }
    if (!r.changed.length) { $("status").textContent = "Nothing to lower: the final stage has no magic moves."; return; }
    const f = laid(r.text);
    applyText(f.text, f.where[caretLine() - 1], Infinity);
    $("status").textContent = `Added a lowered stage to ${r.changed.join(", ")}.`;
  };
  $("newdef").onclick = () => {
    const t = "\n\nnewplan(X ⋗ Y) ≜\n  { X , Y }                %-- the specification: initial and final lines\n  { X , Y , Y^1 }\n" +
      "⊑ { X , Y }\n  %-- actions here: use the palette\n  { X , Y , Y^1 }\n";
    const f = laid(ed.value.replace(/\s*$/, "") + t);
    const n = f.text.split("\n").findLastIndex((l) => l.includes("actions here: use the palette"));
    applyText(f.text, n + 1, Infinity);
  };
  // plain text (laid out; pastes back into the editor) or LaTeX (latex_plan in zymeplan_zp15.py)
  $("dltext").onclick = () => download(`zymeplan.${planName()}.txt`, "text/plain", laid(ed.value).text);
  $("dltex").onclick = () => {
    if (!Z) return;
    download(`zymeplan.${planName()}.tex`, "application/x-tex", Z.web_latex(ed.value));
  };
  zpEmbed.inited = true;
  if (location.hash === "#code") setTimeout(() => $("zcode").click(), 0);
  loadInterpreter();
}

// IDE Step 3: a small API for the Stringmol IDE shell, which embeds this editor in an iframe (?embed=1 hides the
// page header). The shell loads and saves files through it; the standalone editor does not use it.
const zpEmbed = window.zpEmbed = {
  inited: false,
  ready: () => !!Z,
  compilerReady: () => !!ZC,
  getText: () => ed.value,
  setText: (t) => { setText(t); showLoaded(-1); localStorage.setItem("zpText", ed.value); },
  issues: () => lastIssues,
  definitionAtCursor: () => defAtCursor(),
  gotoLine: (n) => gotoLine(n),
  showTab: (t) => { const b = document.querySelector(`.tabs button[data-tab="${t}"]`); if (b) b.click(); },
  definitions: () => [...ed.value.matchAll(/^(?:table\s+([a-z][a-z0-9-]*)|([a-z][a-z0-9-]*)\s*(?:\([^)]*\))?\s*≜)/gm)].map((m) => m[1] || m[2]),
  onReact: null,
  compile: (name) => (ZC && (name || defAtCursor())) ? JSON.parse(ZC.web_compile(ed.value, name || defAtCursor())) : null,
  setTheme: (t) => { document.documentElement.style.colorScheme = t || ""; },
  onChange: null,
};
if (new URLSearchParams(location.search).has("embed")) document.body.classList.add("embed");
$("ed").addEventListener("input", () => { if (zpEmbed.onChange) zpEmbed.onChange(); });
init();
