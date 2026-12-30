// Stringmol IDE shell (IDE Steps 3 to 5, Susan Stepney, 30 Dec 2026; design work, not a result).
// IDE Step 5 adds the trail bar (ZymeSpec ▸ ZymePlan ▸ ZymeCode for the item at the cursor, with links both ways),
// and splits each project in the Explorer into specs, plans and code folders that open their component.
// IDE Step 4 adds the ZymeSpec editor (../zymespec-editor/): .zspec files open in it, with the project's spec
// libraries and plans as its context, so refinement chains can use library properties and link to plans.
// The shell: projects and libraries, an explorer, tabs, panels, a command palette and light/dark themes. Three
// components are live, each in an iframe on the same site: the ZymePlan editor (with its checker and the ZymeCode
// compiler, run by Pyodide), the reaction applet and Stringmol live (both smol compiled to WebAssembly). The other
// parts of the IDE Step 2 design are illustrative mockups (mockups.js), marked as such wherever they appear.
"use strict";
const $ = (id) => document.getElementById(id);
const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
const PATHS = { editor: "../zymeplan-editor/?embed=1", spec: "../zymespec-editor/?embed=1", applet: "../../applet.html", live: "../../live.html" };
const LIVE_DEF = { p: "2222", f: 5, seq: "", lay: "box", blk: 11, rs: 18018, up: 1, mu: 0.0002, de: 0.0005 };
const KEY = "smolide.v1";
const today = () => new Date().toISOString().slice(0, 10);
const ICON = { zspec: "≜", zplan: "✎", zmol: "⧉", zrx: "⚗", zexp: "▦", zproj: "ⓘ", mock: "◇", lib: "▣" };

let WS = null;                                   // the workspace: workspace.json plus the local changes in `store`
let FILES = new Map();                           // uid -> file
let store = { saved: {}, created: [], imports: {}, tabs: [], active: null, theme: "system", act: "explorer",
              open: {}, project: null, side: true, panel: true, ptab: "output", pins: {}, last: {} };
const tabs = [];                                 // open tabs: {id, uid, kind, mock, title}
let activeTab = null;
const log = [];

function saveStore() {
  store.tabs = tabs.map((t) => ({ id: t.id, uid: t.uid, kind: t.kind, mock: t.mock, title: t.title }));
  store.active = activeTab;
  try { localStorage.setItem(KEY, JSON.stringify(store)); } catch (e) { /* storage full or off: keep going */ }
}

// ---------- the workspace model
function ownerOf(uid) { return uid.startsWith("lib:") ? "lib" : "proj"; }
function indexFiles() {
  FILES = new Map();
  for (const lib of WS.libraries) for (const f of lib.files) FILES.set(f.uid = `lib:${lib.id}/${f.path}`, Object.assign(f, { lib: lib.id }));
  for (const p of WS.projects) {
    p.files = p.files.filter((f) => !f.local);
    for (const c of store.created.filter((c) => c.pid === p.id)) p.files.push(Object.assign({}, c.file, { local: true }));
    p.files.forEach((f) => FILES.set(f.uid = `proj:${p.id}/${f.path}`, Object.assign(f, { pid: p.id })));
    const z = { path: "project.zproj", kind: "zproj", uid: `proj:${p.id}/project.zproj`, pid: p.id };
    FILES.set(z.uid, z);
    if (store.imports[p.id]) p.imports = store.imports[p.id];
  }
  for (const lib of WS.libraries) FILES.set(`lib:${lib.id}`, { uid: `lib:${lib.id}`, kind: "lib", path: lib.title, lib: lib.id });
}
const proj = (id) => WS.projects.find((p) => p.id === id);
const lib = (id) => WS.libraries.find((l) => l.id === id);
function fileText(f) { return store.saved[f.uid] !== undefined ? store.saved[f.uid] : f.text || ""; }
function curProject() { return proj(store.project) || WS.projects[0]; }
function addLocal(pid, file) {
  store.created = store.created.filter((c) => !(c.pid === pid && c.file.path === file.path));
  store.created.push({ pid, file });
  indexFiles(); saveStore(); renderSide();
  return `proj:${pid}/${file.path}`;
}
function uniquePath(pid, base, ext) {
  const p = proj(pid); let n = 1, path = `${base}.${ext}`;
  while (p.files.some((f) => f.path === path)) path = `${base}-${++n}.${ext}`;
  return path;
}
function title(f) {
  if (f.kind === "zproj") return `${proj(f.pid).title} · project`;
  if (f.kind === "lib") return `${f.path} · library`;
  return f.path;
}

// ---------- output panel
function say(html, cls) {
  log.unshift({ t: new Date().toTimeString().slice(0, 8), html, cls });
  if (log.length > 200) log.pop();
  if (store.ptab === "output") renderPanel();
}

// ---------- iframes: theme, hiding the component's own page header, keys
function themeFor(doc) {
  const m = store.theme;
  doc.documentElement.style.colorScheme = m === "system" ? "" : m;
  if (m === "system") doc.documentElement.removeAttribute("data-theme"); else doc.documentElement.setAttribute("data-theme", m);
}
function frameLoaded(fr, css) {
  try {
    const d = fr.contentDocument;
    if (css && !d.getElementById("ide-css")) { const s = d.createElement("style"); s.id = "ide-css"; s.textContent = css; d.head.appendChild(s); }
    themeFor(d);
    fr.contentWindow.addEventListener("keydown", keys, true);
  } catch (e) { say(`Could not reach the embedded page (${esc(e.message)}). It must be on the same site as the shell.`, "bad"); }
}
function allFrames() { return [...document.querySelectorAll(".view iframe")]; }
function applyTheme() {
  const m = store.theme;
  if (m === "system") document.documentElement.removeAttribute("data-theme"); else document.documentElement.setAttribute("data-theme", m);
  $("themebtn").textContent = { system: "◐", light: "☀", dark: "☾" }[m];
  $("themebtn").title = `Theme: ${m} (click to change)`;
  for (const fr of allFrames()) { try { themeFor(fr.contentDocument); } catch (e) { /* not loaded yet */ } }
  for (const t of tabs) if (t.kind === "mock" && t.id === activeTab) showTab(t.id);   // redraw canvases in the new colours
  renderStatus();
}

// ---------- the two editors: one iframe each, shared by all the tabs of its kind (so Pyodide loads once per editor)
function mkEditor(kind, src, apiName, label) { return { kind, src, apiName, label, frame: null, view: null, cur: null, buf: {}, base: {}, pending: null }; }
const ED = mkEditor("zplan", PATHS.editor, "zpEmbed", "ZymePlan editor");
const SE = mkEditor("zspec", PATHS.spec, "zsEmbed", "ZymeSpec editor");
const EDS = { zplan: ED, zspec: SE };
function apiOf(E) { try { const w = E.frame && E.frame.contentWindow; return w && w[E.apiName] && w[E.apiName].inited ? w[E.apiName] : null; } catch (e) { return null; } }
function edApi() { return apiOf(ED); }
function ensureEd(E) {
  if (E.frame) return;
  E.view = document.createElement("div"); E.view.className = "view frame"; E.view.id = "view-editor-" + E.kind;
  E.frame = document.createElement("iframe"); E.frame.title = E.label; E.frame.src = E.src;
  E.frame.addEventListener("load", () => { frameLoaded(E.frame, ""); waitEd(E); });
  E.view.appendChild(E.frame); $("views").appendChild(E.view);
  say(E === ED ? "Loading the ZymePlan editor (Pyodide, the ZP15 checker and the ZymeCode compiler; the first load takes a while)."
    : "Loading the ZymeSpec editor (Pyodide and the IDE Step 4 refinement checker, with the ZymePlan interpreter for plan links).");
}
function waitEd(E) {
  const api = apiOf(E);
  if (!api) { setTimeout(() => waitEd(E), 200); return; }
  api.onChange = () => edChanged(E);
  if (E === SE) { api.onOpenPlan = openPlanFromSpec; api.onOpenCode = (name, def) => goCode(PLANFILES[name], def);
    api.onChecked = () => { renderPanel(); renderStatus(); }; }
  if (E === ED) api.onReact = (o) => {
    const f = FILES.get(ED.cur);
    openReaction({ a: o.a, b: o.b, name: `${o.name} ${o.entry}`, from: f ? f.path : "plan", plan_uid: ED.cur, def: o.name });
  };
  if (E.pending) { const u = E.pending; E.pending = null; loadInto(E, u); }
  const tick = () => { if (api.ready()) { say(`${E.label.replace(" editor", "")} checker ready.`); renderStatus(); renderPanel(); } else setTimeout(tick, 500); };
  tick();
}
function loadInto(E, uid) {
  const api = apiOf(E);
  if (!api) { E.pending = uid; return; }
  if (E.cur && E.cur !== uid && FILES.has(E.cur)) E.buf[E.cur] = api.getText();
  const f = FILES.get(uid);
  if (E === SE) api.setContext(specContext(f));         // the project's spec libraries and plans, as they are now
  if (E.cur === uid) return;
  api.setText(E.buf[uid] !== undefined ? E.buf[uid] : fileText(f));
  if (E.base[uid] === undefined) E.base[uid] = api.getText();
  E.cur = uid;
  markDirty();
  setTimeout(renderPanel, 400);
}
function edChanged(E) {
  const api = apiOf(E); if (!api || !E.cur) return;
  E.buf[E.cur] = api.getText();
  markDirty();
  clearTimeout(E.t); E.t = setTimeout(() => { renderPanel(); renderStatus(); }, 500);
}
function isDirty(uid) { return Object.values(EDS).some((E) => E.buf[uid] !== undefined && E.base[uid] !== undefined && E.buf[uid] !== E.base[uid]); }
function markDirty() { for (const el of document.querySelectorAll(".tab")) el.classList.toggle("dirty", isDirty(el.dataset.id)); }
function savePlan() {
  const t = tabs.find((x) => x.id === activeTab), E = t && EDS[t.kind];
  if (!E) { say("Save: only plans and specs can be edited in this build."); return; }
  const api = apiOf(E); if (!api) return;
  const text = api.getText(), f = FILES.get(t.uid);
  if (f.lib) {
    // a library file is read-only: saving makes a local definition in the current project (it shadows the import)
    const p = curProject(), path = uniquePath(p.id, f.path.replace(/\.z(plan|spec)$/, "").split("/").pop() + "-local", t.kind);
    const uid = addLocal(p.id, { path, kind: t.kind, text, from: f.uid, created: today() });
    E.buf[uid] = text; E.base[uid] = text; delete E.buf[f.uid];
    closeTab(t.id, true); openFile(uid);
    say(`<b>${esc(f.path)}</b> is in the library <b>${esc(lib(f.lib).title)}</b>, which is read-only, so it was saved as a local definition <b>${esc(path)}</b> in ${esc(p.title)}.`);
    return;
  }
  store.saved[t.uid] = text; E.base[t.uid] = text; E.buf[t.uid] = text;
  if (f.local) { const c = store.created.find((c) => `proj:${c.pid}/${c.file.path}` === t.uid); if (c) c.file.text = text; }
  saveStore(); markDirty();
  say(`Saved ${esc(f.path)} (in this browser).`);
}

// ---------- the ZymeSpec editor's context: what a spec in this project can use and link to (IDE Step 4)
// lib: the .zspec files of the libraries the project imports, and the project's other .zspec files;
// plans: the project's own .zplan files first, then those of its imports (the first definition with a name wins).
let PLANFILES = {};
function specContext(f) {
  const p = f && f.pid ? proj(f.pid) : curProject();
  const imported = p.imports.map(lib).filter(Boolean);
  const text = (g) => (EDS[g.kind] && EDS[g.kind].buf[g.uid] !== undefined ? EDS[g.kind].buf[g.uid] : fileText(g));
  const libs = imported.flatMap((l) => l.files.filter((g) => g.kind === "zspec")).concat(p.files.filter((g) => g.kind === "zspec" && (!f || g.uid !== f.uid)));
  // the library's deliberately broken examples ("with an error") are not link targets (IDE Step 5)
  const plans = p.files.filter((g) => g.kind === "zplan").concat(imported.flatMap((l) => l.files.filter((g) => g.kind === "zplan" && g.group !== "with an error")));
  PLANFILES = {};
  const named = plans.map((g) => { const name = g.lib ? `${lib(g.lib).title}/${g.path}` : g.path; PLANFILES[name] = g.uid; return { name, text: text(g) }; });
  return { lib: libs.map(text), plans: named };
}
function openPlanFromSpec(name, def) {
  const uid = PLANFILES[name];
  if (!uid) { say(`The plan file ${esc(name)} is not in this project or its imports.`, "warn"); return; }
  goPlan(uid, def);
}
// Open a plan file at a definition (and, for goCode, show its ZymeCode tab), once the editor has the file.
function goPlan(uid, def, then) {
  if (!uid || !FILES.has(uid)) { say(`No such plan file.`, "warn"); return; }
  openFile(uid);
  const go = (k) => {
    const api = edApi();
    if (!api || !api.ready() || ED.cur !== uid) { if (k < 150) setTimeout(() => go(k + 1), 200); return; }
    if (def) {
      const lines = api.getText().split("\n");
      const re = new RegExp(`^(?:table\\s+)?${def.replace(/[-]/g, "\\-")}\\b`);
      const n = lines.findIndex((l) => re.test(l));
      if (n >= 0) api.gotoLine(n + 1);
    }
    if (then) then(api);
  };
  go(0);
}
function goCode(uid, def) {
  if (!uid) { say("The plan this links to is not in this project or its imports.", "warn"); return; }
  goPlan(uid, def, (api) => { api.showTab("zymecode"); say(`ZymeCode of <b>${esc(def)}</b>: the ZymePlan editor's ZymeCode tab. Its <i>react in the applet</i> buttons open each reaction.`); });
}
function goSpec(uid, line) {
  openFile(uid);
  const go = (k) => {
    const api = apiOf(SE);
    if (!api || !api.ready() || SE.cur !== uid) { if (k < 150) setTimeout(() => go(k + 1), 200); return; }
    if (line) api.gotoLine(line);
  };
  go(0);
}

// ---------- IDE Step 5: the trail bar. For the item at the cursor (a spec's chain, a plan's definition, a reaction),
// the specs that link to it, its plan and its code, each a chip that opens it. The layers are ZymeSpec (what),
// ZymePlan (how) and ZymeCode (the strands, and the reactions and arenas run from them).
const LAYER = { zspec: "spec", zplan: "plan", zmol: "code", zrx: "code", zexp: "code" };
function filesInScope(p, kind) {
  return p.files.filter((g) => g.kind === kind).concat(p.imports.map(lib).filter(Boolean).flatMap((l) => l.files.filter((g) => g.kind === kind)));
}
function bufText(g) { return EDS[g.kind] && EDS[g.kind].buf[g.uid] !== undefined ? EDS[g.kind].buf[g.uid] : fileText(g); }
// specs whose chains end in "⊑ plan def(…)" or "⊑ plan table def(…)": [{uid, path, chain, line}]
function specsLinking(p, def) {
  if (!def) return [];
  const out = [], re = new RegExp(`\\bplan\\s+(?:table\\s+)?${def.replace(/[-]/g, "\\-")}\\b`);
  for (const g of filesInScope(p, "zspec")) {
    const lines = bufText(g).split("\n");
    let chain = null, cline = 0;
    lines.forEach((l, i) => {
      const m = l.match(/^([a-z][a-z0-9]*(?:-[a-z0-9]+)*)\s*\([^)]*\)\s*≜/);
      if (m) { chain = m[1]; cline = i + 1; }
      if (re.test(l.replace(/--.*$/, "")) && chain && !out.some((o) => o.uid === g.uid && o.chain === chain)) out.push({ uid: g.uid, path: g.path, chain, line: cline, lib: g.lib });
    });
  }
  return out;
}
function reactionsOf(p, planUid, def) { return p.files.filter((g) => (g.kind === "zrx" || g.kind === "zexp") && g.plan_uid === planUid && (!def || g.def === def)); }
function trailModel(t) {
  const f = t.uid ? FILES.get(t.uid) : null, p = f && f.pid ? proj(f.pid) : curProject(), layer = LAYER[t.kind];
  const m = { here: layer, spec: [], plan: null, code: [], hint: {} };
  const short = (g) => g.lib ? `${lib(g.lib).title}/${g.path}` : g.path;
  if (t.kind === "zspec") {
    const api = apiOf(SE), def = api && api.ready() ? api.definitionAtCursor() : null, res = api && api.ready() ? api.results() : null;
    m.spec.push({ label: def ? `${def} · ${f.path}` : f.path, cur: true });
    const ch = res && res.chains ? res.chains.find((c) => c.name === def) : null, link = ch ? ch.stages.find((s) => s.kind === "plan") : null;
    if (link && link.file && PLANFILES[link.file]) {
      m.plan = { label: `${link.plan} · ${link.file}`, uid: PLANFILES[link.file], def: link.plan };
      m.code.push({ label: `ZymeCode of ${link.plan}`, code: m.plan.uid, def: link.plan });
      for (const r of reactionsOf(p, m.plan.uid, link.plan)) m.code.push({ label: r.path, uid: r.uid });
    } else m.hint.plan = def ? (link ? `link to ${link.plan}: not found` : "no link yet: end the chain with ⊑ plan name(…)") : "put the cursor in a chain";
  } else if (t.kind === "zplan") {
    const api = edApi(), def = api && api.ready() ? api.definitionAtCursor() : null;
    for (const sp of specsLinking(p, def)) m.spec.push({ label: `${sp.chain} · ${sp.lib ? lib(sp.lib).title + "/" : ""}${sp.path}`, spec: sp.uid, line: sp.line });
    if (!m.spec.length) m.hint.spec = def ? `no spec links to ${def}` : "";
    m.plan = { label: def ? `${def} · ${short(f)}` : short(f), cur: true };
    if (def) m.code.push({ label: `ZymeCode of ${def}`, code: t.uid, def });
    for (const r of reactionsOf(p, t.uid, def)) m.code.push({ label: r.path, uid: r.uid });
  } else if (layer === "code") {
    if (f.plan_uid && FILES.has(f.plan_uid)) {
      const pf = FILES.get(f.plan_uid);
      m.plan = { label: `${f.def} · ${short(pf)}`, uid: f.plan_uid, def: f.def };
      for (const sp of specsLinking(p, f.def)) m.spec.push({ label: `${sp.chain} · ${sp.path}`, spec: sp.uid, line: sp.line });
      m.code.push({ label: `ZymeCode of ${f.def}`, code: f.plan_uid, def: f.def });
    } else m.hint.plan = f.kind === "zmol" ? "a molecule set (strands): no single plan" : "not made from a plan";
    if (!m.spec.length) m.hint.spec = m.plan ? `no spec links to ${f.def}` : "";
    m.code.push({ label: f.path, cur: true });
  }
  return m;
}
let trailHtml = "";
function renderTrail() {
  const t = tabs.find((x) => x.id === activeTab), bar = $("trail");
  if (!t || !LAYER[t.kind]) { bar.hidden = true; trailHtml = ""; return; }
  const m = trailModel(t);
  const chip = (c) => `<span class="chip${c.cur ? " cur" : ""}"` + (c.uid ? ` data-go="${esc(c.uid)}"` : "") + (c.def ? ` data-def="${esc(c.def)}"` : "") +
    (c.code ? ` data-code="${esc(c.code)}"` : "") + (c.spec ? ` data-spec="${esc(c.spec)}" data-line="${c.line || ""}"` : "") + `>${esc(c.label)}</span>`;
  const seg = (key, name, icon, list, hint) => `<span class="seg${m.here === key ? " here" : ""}"><span class="lay">${icon} ${name}</span>` +
    (list.length ? list.map(chip).join("") : `<span class="none">${esc(hint || "—")}</span>`) + `</span>`;
  const h = seg("spec", "ZymeSpec", ICON.zspec, m.spec, m.hint.spec) + `<span class="sep">▸</span>` +
    seg("plan", "ZymePlan", ICON.zplan, m.plan ? [m.plan] : [], m.hint.plan) + `<span class="sep">▸</span>` +
    seg("code", "ZymeCode", ICON.zrx, m.code, "compile the plan (its ZymeCode tab)");
  bar.hidden = false;
  if (h !== trailHtml) { bar.innerHTML = h; trailHtml = h; }
}
function trailClick(e) {
  const c = e.target.closest(".chip"); if (!c || c.classList.contains("cur")) return;
  if (c.dataset.code) goCode(c.dataset.code, c.dataset.def);
  else if (c.dataset.spec) goSpec(c.dataset.spec, +c.dataset.line);
  else if (c.dataset.go && c.dataset.def && FILES.get(c.dataset.go).kind === "zplan") goPlan(c.dataset.go, c.dataset.def);
  else if (c.dataset.go) openFile(c.dataset.go);
}

// ---------- IDE Step 5: the Explorer's folders. Clicking a folder opens its component on the file last used there
// (or the first one, or a new spec or plan).
const FOLDERS = [
  { id: "spec", name: "specs", comp: "ZymeSpec editor", ic: ICON.zspec, kinds: ["zspec"] },
  { id: "plan", name: "plans", comp: "ZymePlan editor", ic: ICON.zplan, kinds: ["zplan"] },
  { id: "code", name: "code", comp: "ZymeCode: strands (⧉), reactions in vitro (⚗) and arenas in vivo (▦)", ic: ICON.zrx, kinds: ["zmol", "zrx", "zexp"] },
  { id: "mock", name: "mockups", comp: "illustrative mockups", ic: ICON.mock, kinds: ["mock"] },
];
function openLayer(pid, layer) {
  const p = proj(pid), F = FOLDERS.find((x) => x.id === layer);
  store.project = pid;
  const last = store.last[`${pid}:${layer}`];
  if (last && FILES.has(last)) { openFile(last); return; }
  const files = p.files.filter((g) => F.kinds.includes(g.kind)).sort((a, b) => F.kinds.indexOf(a.kind) - F.kinds.indexOf(b.kind));
  if (files.length) { openFile(files[0].uid); return; }
  if (layer === "spec") newSpec(); else if (layer === "plan") newPlan();
  else say(`${esc(p.title)} has no ${esc(F.name)} yet.`, "warn");
}

// ---------- compiling from the editor: the plan → strands → applet / live loop
function compileHere() {
  const api = edApi();
  if (!api || !api.compilerReady()) { say("The ZymeCode compiler is still loading.", "warn"); return; }
  const r = api.compile();
  if (!r) { say("Compile: put the cursor in a definition or a table.", "warn"); return; }
  if (!r.ok) { say(`Cannot compile: ${esc(r.error)}`, "bad"); return; }
  const mols = r.molecules, src = FILES.get(ED.cur);
  compileHere.last = { mols, from: src ? src.path : "plan", name: api.definitionAtCursor(), plan_uid: ED.cur };
  let h = `<b>Compiled ${esc(compileHere.last.name)}</b>: ` + Object.entries(mols).map(([m, s]) => `${esc(m)} = <span class="sq">${esc(s)}</span>`).join(" · ");
  h += `<div class="cmp">` + r.entries.map((e, i) => `<button class="btn" data-cmp="react" data-i="${i}">React ${esc(e.entry)} in the applet</button>`).join("") +
    Object.keys(mols).map((m) => `<button class="btn" data-cmp="live" data-m="${esc(m)}">Seed an arena with ${esc(m)}</button>`).join("") +
    `<button class="btn" data-cmp="save">Save the strands to compiled.zmol</button></div>`;
  compileHere.entries = r.entries;
  store.ptab = "output"; showPanel(true);
  say(h);
}
function compiledAction(b) {
  const L = compileHere.last; if (!L) return;
  if (b.dataset.cmp === "react") {
    const [x, y] = compileHere.entries[+b.dataset.i].entry.split(" ⋗ ").map((s) => s.trim());
    openReaction({ a: L.mols[x], b: L.mols[y], name: `${L.name} ${x} ⋗ ${y}`, from: L.from, plan_uid: L.plan_uid, def: L.name });
  } else if (b.dataset.cmp === "live") {
    openArena({ seq: L.mols[b.dataset.m], name: `${L.name}-${b.dataset.m}`, from: L.from, plan_uid: L.plan_uid, def: L.name });
  } else {
    const p = curProject(), path = "compiled.zmol", uid = `proj:${p.id}/${path}`;
    const old = FILES.get(uid), strands = old ? old.strands.slice() : [];
    for (const [m, s] of Object.entries(L.mols)) {
      const k = strands.findIndex((x) => x.name === m);
      const row = { name: m, seq: s, kind: "designed", date: today(), origin: `compiled from ${L.from} : ${L.name}` };
      if (k >= 0) strands[k] = row; else strands.push(row);
    }
    addLocal(p.id, { path, kind: "zmol", strands, created: today() });
    say(`Saved ${Object.keys(L.mols).length} strand(s) to <b>${esc(path)}</b> in ${esc(p.title)}, with their history (designed, ${today()}, compiled from ${esc(L.from)}).`);
    openFile(uid);
  }
}

// ---------- the applet and Stringmol live: one iframe per tab, set up through the URL hash they already read
let frameNo = 0;
function appletUrl(f) {
  const q = new URLSearchParams({ a: f.a, b: f.b || f.a, seed: f.seed || 1, max: f.max || 5000, mut: f.mut || 0, p: f.p || "2222" });
  return `${PATHS.applet}?v=${++frameNo}#${q}`;
}
function liveUrl(f) {
  const s = Object.assign({}, LIVE_DEF, f.live || {});
  if (f.seq) { s.seq = f.seq; s.f = 5; }
  return `${PATHS.live}?v=${++frameNo}#${new URLSearchParams(Object.entries(s).map(([k, v]) => [k, String(v)]))}`;
}
function frameView(id, src, css, label) {
  const v = document.createElement("div"); v.className = "view frame"; v.id = "view-" + id;
  const fr = document.createElement("iframe"); fr.title = label; fr.src = src;
  fr.addEventListener("load", () => frameLoaded(fr, css));
  v.appendChild(fr); $("views").appendChild(v);
  return v;
}
const APPLET_CSS = ".band.top>h1,.band.top>.sub{display:none}";
const LIVE_CSS = "body>header{display:none}";
function openReaction(o) {
  const p = curProject(), path = uniquePath(p.id, o.name.replace(/[^\w⋗ -]+/g, "").replace(/\s*⋗\s*/g, "⋗").replace(/\s+/g, "-") || "reaction", "zrx");
  const uid = addLocal(p.id, { path, kind: "zrx", name: o.name, a: o.a, b: o.b, p: o.p || "2222", seed: 1, created: today(), from: o.from,
    plan_uid: o.plan_uid, def: o.def });
  openFile(uid);
}
function openArena(o) {
  const p = curProject(), path = uniquePath(p.id, (o.name || "arena") + "-arena", "zexp");
  const uid = addLocal(p.id, { path, kind: "zexp", name: o.name, live: Object.assign({}, LIVE_DEF, { seq: o.seq, f: 5 }), created: today(), from: o.from,
    plan_uid: o.plan_uid, def: o.def });
  openFile(uid);
}

// ---------- tabs and views
function openFile(uid, mockName) {
  const f = uid ? FILES.get(uid) : null;
  if (uid && !f) { say(`No such file: ${esc(uid)}`, "bad"); return; }
  if (f && f.pid) store.project = f.pid;
  const kind = f ? (f.kind === "mock" ? "mock" : f.kind) : "mock";
  const mock = f ? f.mock : mockName;
  const id = uid || "mock:" + mockName;
  if (!tabs.find((t) => t.id === id)) {
    const ttl = f ? title(f) : (MOCKS[mockName] ? MOCKS[mockName].title : mockName);
    tabs.push({ id, uid, kind, mock, title: ttl });
  }
  showTab(id);
}
function viewFor(t) {
  if (EDS[t.kind]) { ensureEd(EDS[t.kind]); return EDS[t.kind].view; }
  let v = document.getElementById("view-" + t.id);
  if (v) return v;
  const f = t.uid ? FILES.get(t.uid) : null;
  if (t.kind === "zrx") return frameView(t.id, appletUrl(f), APPLET_CSS, "Reaction applet");
  if (t.kind === "zexp") return frameView(t.id, liveUrl(f), LIVE_CSS, "Stringmol live");
  v = document.createElement("div"); v.className = "view"; v.id = "view-" + t.id; $("views").appendChild(v);
  return v;
}
function showTab(id) {
  const t = tabs.find((x) => x.id === id); if (!t) return;
  activeTab = id;
  const v = viewFor(t);
  for (const el of document.querySelectorAll(".view")) el.classList.toggle("on", el === v);
  const f = t.uid ? FILES.get(t.uid) : null;
  if (f && f.pid && LAYER[t.kind]) store.last[`${f.pid}:${LAYER[t.kind]}`] = t.uid;
  if (EDS[t.kind]) loadInto(EDS[t.kind], t.uid);
  else if (t.kind === "zmol") renderZmol(v, f);
  else if (t.kind === "zproj") renderProject(v, proj(f.pid));
  else if (t.kind === "lib") renderLib(v, lib(f.lib));
  else if (t.kind === "welcome") renderWelcome(v);
  else if (t.kind === "mock") renderMock(v, t.mock, f);
  renderTabs(); renderStatus(); renderPanel(); renderSide(); saveStore();
  trailHtml = ""; renderTrail();
}
function closeTab(id, quiet) {
  const i = tabs.findIndex((t) => t.id === id); if (i < 0) return;
  const t = tabs[i];
  if (!quiet && EDS[t.kind] && isDirty(t.uid) && !confirm(`${t.title} has unsaved changes. Close it anyway?`)) return;
  tabs.splice(i, 1);
  if (EDS[t.kind]) { const E = EDS[t.kind]; if (E.cur === t.uid) E.cur = null; delete E.buf[t.uid]; delete E.base[t.uid]; }
  else { const v = document.getElementById("view-" + t.id); if (v) v.remove(); }
  if (activeTab === id) { const n = tabs[Math.min(i, tabs.length - 1)]; if (n) showTab(n.id); else { activeTab = null; for (const el of document.querySelectorAll(".view")) el.classList.remove("on"); renderTabs(); renderStatus(); } }
  else renderTabs();
  saveStore();
}
function renderTabs() {
  $("tabbar").innerHTML = tabs.map((t) => {
    const mk = t.kind === "mock" ? `<span class="mk" title="illustrative mockup">◇</span>` : "";
    return `<div class="tab${t.id === activeTab ? " on" : ""}${EDS[t.kind] && isDirty(t.uid) ? " dirty" : ""}" data-id="${esc(t.id)}" role="tab" title="${esc(t.uid || t.title)}">` +
      `${mk}<span class="nm">${esc(t.title)}</span><button class="x" title="Close (Alt+W)">✕</button></div>`;
  }).join("");
}

// ---------- side bar
function treeItem(o) {
  return `<div class="ti${o.cls ? " " + o.cls : ""}${o.uid && o.uid === activeTab ? " sel" : ""}" style="padding-left:${0.3 + (o.depth || 0) * 0.95}rem"` +
    (o.uid ? ` data-uid="${esc(o.uid)}"` : "") + (o.tog ? ` data-tog="${esc(o.tog)}"` : "") + (o.mock ? ` data-mock="${esc(o.mock)}"` : "") +
    (o.folder ? ` data-folder="${esc(o.folder)}"` : "") +
    ` title="${esc(o.tip || o.name)}"><span class="tw">${o.tog ? (store.open[o.tog] ? "▾" : "▸") : ""}</span>` +
    `<span class="ic">${o.ic || ""}</span><span class="nm">${esc(o.name)}</span>${o.tag ? `<span class="tag">${esc(o.tag)}</span>` : ""}</div>`;
}
function fileItems(files, depth, ro) {
  const order = { zproj: 0, zspec: 1, zplan: 2, zmol: 3, zrx: 4, zexp: 5, mock: 6 };
  return files.slice().sort((a, b) => (order[a.kind] ?? 9) - (order[b.kind] ?? 9) || a.path.localeCompare(b.path)).map((f) =>
    treeItem({ uid: f.uid, name: f.path, depth, ic: ICON[f.kind], cls: (ro ? "ro " : "") + (f.kind === "mock" ? "mockf" : ""),
      tag: f.local ? "local" : f.kind === "mock" ? "mockup" : "", tip: f.kind === "mock" ? `${f.path}: illustrative mockup, not built yet` : f.uid })).join("");
}
function libItems(l, depth, key, pin) {
  let h = treeItem({ name: `${l.title}`, tog: key, depth, ic: ICON.lib, tag: pin ? `pinned ${pin}` : l.version, uid: `lib:${l.id}`, tip: l.desc });
  if (store.open[key]) {
    const groups = {};
    for (const f of l.files) (groups[f.group || ""] = groups[f.group || ""] || []).push(f);
    for (const [g, fs] of Object.entries(groups)) {
      if (g) { const gk = key + "/" + g; h += treeItem({ name: g, tog: gk, depth: depth + 1, cls: "grp" }); if (store.open[gk]) h += fileItems(fs, depth + 2, true); }
      else h += fileItems(fs, depth + 1, true);
    }
  }
  return h;
}
function renderSide() {
  const a = store.act;
  document.querySelectorAll(".activity button").forEach((b) => b.classList.toggle("on", b.dataset.act === a));
  let h = "";
  if (a === "explorer") {
    h += `<h5>Projects <span class="act"><button class="btn" data-cmd="new-spec" title="New spec in the current project">+ spec</button> <button class="btn" data-cmd="new-plan" title="New plan in the current project">+ plan</button></span></h5><div class="tree">`;
    for (const p of WS.projects) {
      const key = "p:" + p.id;
      h += treeItem({ name: p.title, tog: key, cls: "proj" + (p.id === curProject().id ? " cur" : ""), ic: "◆", tip: p.meta.purpose });
      if (store.open[key]) {
        h += treeItem({ uid: `proj:${p.id}/project.zproj`, name: "project.zproj", depth: 1, ic: ICON.zproj, tip: "the project's metadata, imports and exports" });
        const ik = key + ":imports";
        h += treeItem({ name: `imports (${p.imports.length})`, tog: ik, depth: 1, ic: "⇲", tip: "libraries this project imports: read-only" });
        if (store.open[ik]) for (const id of p.imports) { const l = lib(id); if (l) h += libItems(l, 2, ik + ":" + id, (store.pins[p.id] || {})[id]); }
        // IDE Step 5: specs, plans and code as folders; clicking a folder's name opens its component
        for (const F of FOLDERS) {
          const fs = p.files.filter((g) => F.kinds.includes(g.kind)), fk = `${key}:${F.id}`;
          if (F.id === "mock" && !fs.length) continue;
          if (store.open[fk] === undefined) store.open[fk] = F.id !== "mock";
          h += treeItem({ name: F.name, tog: fk, depth: 1, ic: F.ic, cls: "folder", folder: `${p.id}|${F.id}`, tag: String(fs.length),
            tip: `${F.name}: click to open the ${F.comp}; the arrow shows or hides the files` });
          if (store.open[fk]) h += fileItems(fs, 2, false);
        }
        const rest = p.files.filter((g) => !FOLDERS.some((F) => F.kinds.includes(g.kind)));
        if (rest.length) h += fileItems(rest, 1, false);
      }
    }
    h += `</div><h5>Libraries</h5><div class="tree">`;
    for (const l of WS.libraries) h += libItems(l, 0, "l:" + l.id);
    h += `</div><p>Projects import libraries (read-only) and keep their own local definitions. Saving an imported file makes a local copy.</p>`;
  } else if (a === "molecules") {
    h += `<h5>Molecule sets</h5><div class="tree">`;
    for (const p of WS.projects) {
      const own = p.files.filter((f) => f.kind === "zmol"), imp = p.imports.flatMap((id) => (lib(id) ? lib(id).files.filter((f) => f.kind === "zmol") : []));
      h += treeItem({ name: p.title, cls: "proj", ic: "◆" }) + fileItems(own, 1, false) + fileItems(imp, 1, true);
    }
    h += `</div><p>Select strands in a set to react them in the applet or to seed an arena in Stringmol live.</p>`;
  } else if (a === "run") {
    const p = curProject();
    h += `<h5>${esc(p.title)} <span class="act"><button class="btn" data-cmd="new-reaction">+ reaction</button> <button class="btn" data-cmd="new-arena">+ arena</button></span></h5><div class="tree">`;
    h += `<div class="ti dim" style="cursor:default"><span class="tw"></span><span class="nm">In vitro (reaction applet)</span></div>` + fileItems(p.files.filter((f) => f.kind === "zrx"), 1, false);
    h += `<div class="ti dim" style="cursor:default"><span class="tw"></span><span class="nm">In vivo (Stringmol live)</span></div>` + fileItems(p.files.filter((f) => f.kind === "zexp"), 1, false);
    h += `<div class="ti dim" style="cursor:default"><span class="tw"></span><span class="nm">Debugger</span></div>` + treeItem({ name: "FND ⋗ FND (plan + ZymeTrack)", mock: "debugger", depth: 1, ic: ICON.mock, cls: "mockf", tag: "mockup" });
    h += `</div>`;
  } else if (a === "tests") {
    h += `<h5>Tests <span class="illus">mockup</span></h5><div class="tree">` +
      treeItem({ name: "Test explorer", mock: "tests", ic: ICON.mock, cls: "mockf", tag: "mockup" }) +
      treeItem({ name: "Pair matrix: mix.zmol", mock: "pairs", ic: ICON.mock, cls: "mockf", tag: "mockup" }) + `</div>
      <p>Until the test runner is built, the plan checks run live in the editor (Problems), and compiled strands can be reacted in the applet from the Output panel.</p>`;
  } else if (a === "data") {
    h += `<h5>Charts <span class="illus">mockup</span></h5><div class="tree">` +
      treeItem({ name: "S&H 2024 figure set", mock: "charts", ic: ICON.mock, cls: "mockf", tag: "mockup" }) +
      treeItem({ name: "Mechanism census", mock: "census", ic: ICON.mock, cls: "mockf", tag: "mockup" }) + `</div>
      <h5>Data sources</h5><div class="tree">` + treeItem({ name: "aida runs", mock: "aida", ic: "⏸", tag: "parked" }) + `</div>`;
  } else if (a === "search") {
    h += `<h5>Search</h5><input id="sq" class="searchin" type="text" placeholder="file names and plan text" value="${esc(store.q || "")}" style="width:100%;margin:0 0 0.4rem;padding:3px 6px;background:var(--bg);color:var(--fg);border:1px solid var(--line);border-radius:4px"><div class="tree" id="sres">${searchResults(store.q || "")}</div>`;
  } else if (a === "settings") {
    h += `<h5>Theme</h5><div class="tree">` + ["system", "light", "dark"].map((m) =>
      `<div class="ti" data-theme="${m}"><span class="tw">${store.theme === m ? "●" : "○"}</span><span class="nm">${m}</span></div>`).join("") + `</div>
      <h5>Workspace</h5><p><button class="btn" data-cmd="export-ws">Download workspace (JSON)</button></p>
      <p><button class="btn" data-cmd="reset">Reset local changes</button></p>
      <p>Local changes (saved plans, new reactions, arenas and molecule sets) are kept in this browser only.</p>
      <h5>Components</h5><p><a href="../zymespec-editor/" target="_blank">ZymeSpec editor</a> · <a href="../zymeplan-editor/" target="_blank">ZymePlan editor</a> · <a href="../../applet.html" target="_blank">reaction applet</a> · <a href="../../live.html" target="_blank">Stringmol live</a> (each also works on its own)</p>
      <p>Built ${esc(WS.built)}.</p>`;
  }
  $("side").innerHTML = h;
  const sq = $("sq");
  if (sq) { sq.oninput = () => { store.q = sq.value; $("sres").innerHTML = searchResults(sq.value); }; if (store.focusSearch) { sq.focus(); store.focusSearch = false; } }
}
function searchResults(q) {
  q = q.trim().toLowerCase(); if (q.length < 2) return `<p>Type two or more characters.</p>`;
  const hits = [];
  for (const f of FILES.values()) {
    if (!f.path || f.kind === "lib") continue;
    const hay = (f.path + " " + (f.kind === "zplan" || f.kind === "zspec" ? fileText(f) : "") + " " + (f.strands ? f.strands.map((s) => s.name + " " + s.seq).join(" ") : "")).toLowerCase();
    if (hay.includes(q)) hits.push(f);
  }
  return hits.length ? hits.slice(0, 80).map((f) => treeItem({ uid: f.uid, name: f.path, ic: ICON[f.kind], tag: f.lib ? lib(f.lib).title : proj(f.pid).title })).join("") : `<p>No matches.</p>`;
}

// ---------- views of the shell's own files (real, not mockups)
function renderWelcome(v) {
  v.innerHTML = `<div class="page"><h1>Stringmol IDE: the shell</h1>
  <p>IDE Step 3 (Susan Stepney, 30 Dec 2026) built the shell: projects, which import libraries and keep local
  definitions, with three live components. IDE Step 4 adds a fourth, the ZymeSpec editor, where a specification is a
  chain of refinements that can end in a link to a ZymePlan plan. The rest of the IDE Step 2 design is shown as
  illustrative mockups, marked <span class="mk warn">◇</span> and with a yellow banner.</p>
  <p>IDE Step 5 links the three layers. The <b>trail bar</b> above each spec, plan or reaction shows
  <b>≜ ZymeSpec ▸ ✎ ZymePlan ▸ ⚗ ZymeCode</b> for the item at the cursor: the specs that link to it, its plan, and its
  code (the plan's ZymeCode tab, and the reactions run from it). Each chip opens it. In the Explorer, each project has
  <b>specs</b>, <b>plans</b> and <b>code</b> folders: clicking a folder's name opens its component on the file you
  last used there.</p>
  <h2>Live components</h2><div class="cards">
   <div class="card" data-uid="proj:novel-networks/replicator.zspec"><b>≜ ZymeSpec editor</b><br><span class="dim">Specs open in it: refinement chains (⊑), checked by bounded model checking, using the project's spec libraries; a chain can end <i>⊑ plan name(…)</i>, checked against the project's plans.</span></div>
   <div class="card" data-uid="lib:zymeplan-examples/plans/founder.zplan"><b>✎ ZymePlan editor</b><br><span class="dim">Plans open in it; the checker feeds the Problems panel; <i>Compile</i> (Ctrl+Shift+B) sends strands to the applet or an arena.</span></div>
   <div class="card" data-uid="proj:novel-networks/FND-self.zrx"><b>⚗ Reaction applet</b><br><span class="dim">A .zrx file is one reaction, A ⋗ B, stepped in vitro.</span></div>
   <div class="card" data-uid="proj:novel-networks/fnd-arena.zexp"><b>▦ Stringmol live</b><br><span class="dim">A .zexp file is an arena of founders in vivo.</span></div>
   <div class="card" data-uid="lib:founders/founders.zmol"><b>⧉ Molecule sets</b><br><span class="dim">Strands with their history (designed, evolved or imported; date; origin). Select some to react or seed.</span></div>
  </div>
  <h2>Mockups (not built yet)</h2><div class="cards">` +
    Object.entries(MOCKS).map(([k, m]) => `<div class="card" data-mock="${k}"><b>◇ ${esc(m.title)}</b><br><span class="dim">${esc(m.blurb)}</span></div>`).join("") +
  `</div><h2>Keys</h2><p><kbd>Ctrl+Shift+P</kbd> commands · <kbd>Ctrl+P</kbd> files · <kbd>Ctrl+S</kbd> save ·
  <kbd>Ctrl+Shift+B</kbd> compile the plan at the cursor (in a plan tab) · <kbd>Ctrl+B</kbd> side bar · <kbd>Ctrl+J</kbd> panel · <kbd>Alt+W</kbd> close tab</p>
  <p class="dim">Design work for the Two to Tango project, not a result. Local changes stay in this browser.</p></div>`;
}
function renderProject(v, p) {
  const libs = WS.libraries;
  v.innerHTML = `<div class="page"><h1>${esc(p.title)}</h1><div class="form">` +
    Object.entries(p.meta).map(([k, x]) => `<div><span>${esc(k)}</span><span>${esc(x)}</span></div>`).join("") + `</div>
    <h2>Imports</h2><p class="dim">Libraries are read-only modules of well-defined strands, plans and specs. A project imports them, and its own local definitions can shadow them. An import follows the library's latest version unless it is pinned to one (IDE Step 4). Each library has one version so far, so a pin is recorded but changes nothing yet.</p>
    <div class="tree">` + libs.map((l) => { const pin = (store.pins[p.id] || {})[l.id];
      return `<div class="ti improw"><label><input type="checkbox" data-imp="${esc(l.id)}" ${p.imports.includes(l.id) ? "checked" : ""}> <span class="nm">${esc(l.title)} <span class="dim">${l.files.length} file${l.files.length === 1 ? "" : "s"}</span></span></label>
      <select data-pin="${esc(l.id)}" title="Follow the library's latest version, or pin this project to one version" ${p.imports.includes(l.id) ? "" : "disabled"}><option value="">latest (now ${esc(l.version)})</option><option value="${esc(l.version)}" ${pin ? "selected" : ""}>pin to ${esc(l.version)}</option></select></div>`; }).join("") + `</div>
    <h2>Local definitions</h2><table class="t"><tr><th>file</th><th>kind</th><th>made</th><th>from</th></tr>` +
    p.files.map((f) => `<tr><td><a href="#" data-uid="${esc(f.uid)}">${esc(f.path)}</a></td><td>${esc(f.kind === "mock" ? "mockup" : f.kind)}</td><td>${esc(f.created || "")}</td><td class="dim">${esc(f.from || "")}</td></tr>`).join("") + `</table>
    <h2>Export</h2><div class="banner"><b>◇ Mockup.</b> “Export to library…” would write chosen local definitions into a new library
    (or a new version of one), with a version number and a list of what changed; other projects could then import it.</div>
    <button class="btn" disabled>Export to library…</button></div>`;
  v.querySelectorAll("[data-pin]").forEach((c) => c.addEventListener("change", () => {
    store.pins[p.id] = store.pins[p.id] || {};
    if (c.value) store.pins[p.id][c.dataset.pin] = c.value; else delete store.pins[p.id][c.dataset.pin];
    saveStore(); renderSide(); say(`${esc(p.title)}: ${esc(lib(c.dataset.pin).title)} ${c.value ? "pinned to " + esc(c.value) : "follows its latest version"}.`);
  }));
  v.querySelectorAll("[data-imp]").forEach((c) => c.addEventListener("change", () => {
    const set = new Set(p.imports); if (c.checked) set.add(c.dataset.imp); else set.delete(c.dataset.imp);
    p.imports = store.imports[p.id] = libs.map((l) => l.id).filter((id) => set.has(id));
    saveStore(); renderSide(); say(`${esc(p.title)} now imports ${p.imports.map((id) => esc(lib(id).title)).join(", ") || "nothing"}.`);
  }));
}
function renderLib(v, l) {
  const users = WS.projects.filter((p) => p.imports.includes(l.id)).map((p) => p.title);
  v.innerHTML = `<div class="page"><h1>${esc(l.title)} <span class="dim">${esc(l.version)}</span></h1><p>${esc(l.desc)}</p>
    <p class="dim">Read-only library. Imported by: ${users.map(esc).join(", ") || "no project"}.</p>
    <table class="t"><tr><th>file</th><th>kind</th><th>group</th></tr>` +
    l.files.map((f) => `<tr><td><a href="#" data-uid="${esc(f.uid)}">${esc(f.path)}</a></td><td>${esc(f.kind)}</td><td class="dim">${esc(f.group || "")}</td></tr>`).join("") + `</table></div>`;
}
function renderZmol(v, f) {
  const sel = v._sel || (v._sel = new Set());
  const hist = v._hist || false;
  const rows = f.strands.map((s, i) => `<tr class="${sel.has(i) ? "sel" : ""}"><td><input type="checkbox" data-i="${i}" ${sel.has(i) ? "checked" : ""}></td>
    <td>${esc(s.name)}</td><td><span class="tagk ${esc(s.kind)}">${esc(s.kind)}</span></td><td>${esc(s.date || "—")}</td><td>${s.seq.length}</td>
    <td class="sq">${esc(s.seq)}</td>${hist ? `<td class="dim">${esc(s.origin || "")}</td>` : ""}</tr>`).join("");
  const n = sel.size;
  v.innerHTML = `<div class="page" style="max-width:none"><h1>${esc(f.path)} <span class="dim">${f.lib ? "library " + esc(lib(f.lib).title) + " (read-only)" : esc(proj(f.pid).title)}</span></h1>
    <div class="toolbar"><button class="btn pri" data-z="react" ${n === 1 || n === 2 ? "" : "disabled"}>${n === 1 ? "React with itself in the applet" : "React A ⋗ B in the applet"}</button>
      <button class="btn" data-z="arena" ${n === 1 ? "" : "disabled"}>Seed an arena in Stringmol live</button>
      <button class="btn" data-z="pairs">Pair matrix ◇</button>
      <label class="dim"><input type="checkbox" data-z="hist" ${hist ? "checked" : ""}> show history</label>
      <span class="dim">${n ? n + " selected (in order: the first is A)" : "select one strand, or two for A ⋗ B"}</span></div>
    <table class="t"><tr><th></th><th>name</th><th>kind</th><th>date</th><th>len</th><th>sequence</th>${hist ? "<th>origin</th>" : ""}</tr>${rows}</table></div>`;
  v._order = v._order || [];
  v.querySelectorAll("input[data-i]").forEach((c) => c.addEventListener("change", () => {
    const i = +c.dataset.i;
    if (c.checked) { sel.add(i); v._order.push(i); } else { sel.delete(i); v._order = v._order.filter((x) => x !== i); }
    renderZmol(v, f);
  }));
  v.querySelector('[data-z="hist"]').onchange = (e) => { v._hist = e.target.checked; renderZmol(v, f); };
  v.querySelector('[data-z="pairs"]').onclick = () => openFile(null, "pairs");
  v.querySelector('[data-z="react"]').onclick = () => {
    const o = v._order.filter((i) => sel.has(i)), A = f.strands[o[0]], B = f.strands[o[1] !== undefined ? o[1] : o[0]];
    openReaction({ a: A.seq, b: B.seq, name: `${A.name} ⋗ ${B.name}`, from: f.path });
  };
  v.querySelector('[data-z="arena"]').onclick = () => { const s = f.strands[[...sel][0]]; openArena({ seq: s.seq, name: s.name.replace(/\s+/g, "_"), from: f.path }); };
}
function renderMock(v, name, f) {
  const m = MOCKS[name];
  if (!m) { v.innerHTML = `<div class="page">No mockup called ${esc(name)}.</div>`; return; }
  v.innerHTML = `<div class="banner"><b>◇ Illustrative mockup</b>: ${esc(m.title)} is not built yet. It shows the IDE Step 2 design
    (with Step 3's changes); the numbers in it are made up unless marked otherwise.</div><div class="mockbody"></div>`;
  m.render(v.querySelector(".mockbody"), { say, openFile });
}

// ---------- panel and status
function showPanel(on) { store.panel = on; $("app").classList.toggle("nopanel", !on); saveStore(); if (on) renderPanel(); }
function renderPanel() {
  document.querySelectorAll("#ptabs button[data-p]").forEach((b) => b.classList.toggle("on", b.dataset.p === store.ptab));
  const t = tabs.find((x) => x.id === activeTab), E = t && EDS[t.kind], api = E ? apiOf(E) : null;
  const iss = E && api && api.ready() ? api.issues() : null;
  $("pcount").textContent = iss && iss.length ? iss.length : ""; $("pcount").className = "count" + (iss && iss.length ? " bad" : "");
  if (!store.panel) return;
  let h = "";
  if (store.ptab === "problems") {
    if (!E) h = `<span class="dim">Problems come from the ZymePlan or ZymeSpec checker for the plan or spec in the active tab.</span>`;
    else if (!api || !api.ready()) h = `<span class="dim">The checker is loading.</span>`;
    else if (!iss.length) h = `<span class="ok">✓ No problems</span> <span class="dim">in ${esc(t.title)} (${E === ED ? "ZP15 checker" : "ZymeSpec IDE Step 4 checker; see its Refinement tab"}).</span>`;
    else h = iss.map((e) => `<div class="logline" data-line="${e.line || ""}" style="cursor:pointer"><b class="${e.kind === "warning" ? "warn" : "bad"}">${esc(e.kind)}</b> ${e.line ? `<span class="dim">line ${e.line}</span> ` : ""}${esc(e.msg)}</div>`).join("");
  } else if (store.ptab === "output") {
    h = log.map((l) => `<div class="logline ${l.cls || ""}"><span class="t">${l.t}</span>${l.html}</div>`).join("") || `<span class="dim">Nothing yet.</span>`;
  } else if (store.ptab === "trace") {
    h = `<div class="banner" style="margin:0"><b>◇ Mockup.</b> The instruction trace of the reaction in the debugger will appear here. For now the applet shows its own trace.</div>`;
  } else {
    h = `<div class="banner" style="margin:0"><b>◇ Mockup.</b> A Python console with the checker, compiler and decompiler loaded (Pyodide) will appear here.</div>`;
  }
  $("pbody").innerHTML = h;
  $("pbody").querySelectorAll("[data-line]").forEach((d) => d.addEventListener("click", () => { if (d.dataset.line && api) api.gotoLine(+d.dataset.line); }));
}
function renderStatus() {
  renderTrail();
  const t = tabs.find((x) => x.id === activeTab), f = t && t.uid ? FILES.get(t.uid) : null, p = curProject();
  $("projname").textContent = p ? p.title : "";
  const what = !t ? "" : t.kind === "mock" ? `<span class="mockst">◇ mockup: ${esc(t.title)}</span>` :
    t.kind === "zplan" ? "ZymePlan editor" : t.kind === "zspec" ? "ZymeSpec editor" : t.kind === "zrx" ? "reaction applet" : t.kind === "zexp" ? "Stringmol live" : t.kind === "zmol" ? "molecule set" : "";
  const ptr = f && (f.p || (f.live && f.live.p)) ? f.p || f.live.p : "2222";
  const api = edApi(), sapi = apiOf(SE);
  const ed = !ED.frame ? "not loaded" : !api ? "loading" : api.ready() ? (api.compilerReady() ? "ready" : "checker ready, compiler loading") : "loading Pyodide";
  const se = !SE.frame ? "not loaded" : !sapi ? "loading" : sapi.ready() ? "ready" : "loading Pyodide";
  const E = t && EDS[t.kind], ea = E ? apiOf(E) : null;
  const iss = ea && ea.ready() ? ea.issues().length : null;
  $("status").innerHTML = `<span>◆ ${esc(p ? p.title : "")}</span>${what ? `<span>${what}</span>` : ""}` +
    (iss !== null ? `<button data-cmd="problems">${iss ? "⚠ " + iss + " problem" + (iss === 1 ? "" : "s") : "✓ 0 problems"}</button>` : "") +
    `<span>chemistry: classic · POINTERS ${esc(ptr)}</span><span class="r">plan editor: ${ed} · spec editor: ${se} · theme: ${store.theme}</span>`;
}

// ---------- commands and the palette
const COMMANDS = [
  ["Show Explorer", () => act("explorer"), "Ctrl+Shift+E"], ["Show molecule sets", () => act("molecules")], ["Show Run", () => act("run")],
  ["Show Tests (mockup)", () => act("tests")], ["Show Data and charts (mockup)", () => act("data")], ["Search", () => { store.focusSearch = true; act("search"); }, "Ctrl+Shift+F"],
  ["Toggle side bar", () => { store.side = !store.side; $("app").classList.toggle("noside", !store.side); saveStore(); }, "Ctrl+B"],
  ["Toggle panel", () => showPanel(!store.panel), "Ctrl+J"],
  ["Theme: system", () => setTheme("system")], ["Theme: light", () => setTheme("light")], ["Theme: dark", () => setTheme("dark")],
  ["Save", savePlan, "Ctrl+S"], ["Close tab", () => activeTab && closeTab(activeTab), "Alt+W"],
  ["ZymePlan: compile the definition at the cursor", compileHere, "Ctrl+Shift+B"],
  ["ZymePlan: show problems", () => { store.ptab = "problems"; showPanel(true); }],
  ["New plan in the current project", newPlan], ["New spec in the current project", newSpec], ["New reaction (applet)", newReaction], ["New arena (Stringmol live)", newArena],
  ["Open the welcome page", () => openWelcome()],
  ["Download the workspace (JSON)", exportWs], ["Reset local changes", resetWs],
  ...Object.entries(MOCKS).map(([k, m]) => [`Open mockup: ${m.title}`, () => openFile(null, k)]),
];
function act(a) { store.act = a; if (!store.side) { store.side = true; $("app").classList.remove("noside"); } renderSide(); saveStore(); }
function setTheme(m) { store.theme = m; saveStore(); applyTheme(); renderSide(); }
function newPlan() {
  const p = curProject(), path = uniquePath(p.id, "newplan", "zplan");
  const text = "newplan(X ⋗ Y) ≜\n  { X , Y }\n  { X , Y , Y^1 }\n⊑ { X , Y }\n  %-- actions here: use the palette\n  { X , Y , Y^1 }\n";
  openFile(addLocal(p.id, { path, kind: "zplan", text, created: today() }));
}
function newSpec() {
  const p = curProject(), path = uniquePath(p.id, "newspec", "zspec");
  const text = "newspec(A ⋗ B) ≜\n  repl2(A ⋗ B)                -- the specification\n⊑\n  A ⋗ B → [A, B, B]           -- a refinement: the outcome named\n";
  openFile(addLocal(p.id, { path, kind: "zspec", text, created: today() }));
}
function newReaction() {
  const a = prompt("Molecule A (initiates):", "EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLGHI"); if (!a) return;
  const b = prompt("Molecule B:", a); if (!b) return;
  openReaction({ a: a.trim(), b: b.trim(), name: "A ⋗ B", from: "typed" });
}
function newArena() {
  const s = prompt("Founder sequence:", "EEEEEERRRRRR^B$TUV>C$=?>A$TUV%}LMLGHI"); if (!s) return;
  openArena({ seq: s.trim(), name: "custom", from: "typed" });
}
function openWelcome() { if (!tabs.find((t) => t.id === "welcome")) tabs.unshift({ id: "welcome", kind: "welcome", title: "Welcome" }); showTab("welcome"); }
function exportWs() {
  const blob = new Blob([JSON.stringify({ workspace: WS.projects.map((p) => ({ id: p.id, imports: p.imports })), local: store.created, saved: store.saved }, null, 1)], { type: "application/json" });
  const a = document.createElement("a"); a.href = URL.createObjectURL(blob); a.download = "stringmol-ide-workspace.json"; a.click();
}
function resetWs() {
  if (!confirm("Forget all local changes (saved plans, new files, imports) in this browser?")) return;
  localStorage.removeItem(KEY); location.reload();
}
let palItems = [], palSel = 0;
function openPalette(mode) {
  $("palette").hidden = false; $("palin").value = mode === "files" ? "" : ">"; palFilter(); $("palin").focus();
}
function palFilter() {
  const q = $("palin").value, cmd = q.startsWith(">"), s = (cmd ? q.slice(1) : q).trim().toLowerCase();
  const cmds = COMMANDS.map(([n, f, k]) => ({ grp: "command", name: n, run: f, k: k || "" }));
  const files = [...FILES.values()].filter((f) => f.path && f.kind !== "lib").map((f) => ({ grp: f.kind === "mock" ? "mockup" : f.kind, name: f.path,
    k: f.lib ? lib(f.lib).title : proj(f.pid).title, run: () => openFile(f.uid) }));
  const pool = cmd ? cmds : files.concat(cmds);
  palItems = pool.filter((x) => !s || (x.name + " " + x.k).toLowerCase().includes(s)).slice(0, 60);
  palSel = 0; palDraw();
}
function palDraw() {
  $("pallist").innerHTML = palItems.map((x, i) => `<div class="pi${i === palSel ? " on" : ""}" data-i="${i}"><span class="grp">${esc(x.grp)}</span><span>${esc(x.name)}</span><span class="k">${esc(x.k)}</span></div>`).join("") || `<div class="pi dim">No match</div>`;
  const on = $("pallist").querySelector(".on"); if (on) on.scrollIntoView({ block: "nearest" });
}
function palRun(i) { const x = palItems[i]; $("palette").hidden = true; if (x) x.run(); }

// ---------- keys (also caught inside the embedded pages)
function keys(e) {
  const k = e.key.toLowerCase(), c = e.ctrlKey || e.metaKey;
  let hit = true;
  if (c && e.shiftKey && k === "p" || e.key === "F1") openPalette("cmds");
  else if (c && !e.shiftKey && k === "p") openPalette("files");
  else if (c && !e.shiftKey && k === "s") savePlan();
  else if (c && e.shiftKey && k === "b") compileHere();
  else if (c && !e.shiftKey && k === "b") COMMANDS.find((x) => x[0] === "Toggle side bar")[1]();
  else if (c && !e.shiftKey && k === "j") showPanel(!store.panel);
  else if (c && e.shiftKey && k === "e") act("explorer");
  else if (c && e.shiftKey && k === "f") { store.focusSearch = true; act("search"); }
  else if (e.altKey && k === "w") { if (activeTab) closeTab(activeTab); }
  else if (e.key === "Escape" && !$("palette").hidden) $("palette").hidden = true;
  else hit = false;
  if (hit) { e.preventDefault(); e.stopPropagation(); }
}

// ---------- events
function wire() {
  document.addEventListener("keydown", keys, true);
  $("cmdbox").onclick = () => openPalette("files");
  $("themebtn").onclick = () => setTheme({ system: "light", light: "dark", dark: "system" }[store.theme]);
  $("activity").addEventListener("click", (e) => { const b = e.target.closest("button[data-act]"); if (b) act(b.dataset.act); });
  $("tabbar").addEventListener("click", (e) => {
    const tab = e.target.closest(".tab"); if (!tab) return;
    if (e.target.closest(".x")) closeTab(tab.dataset.id); else showTab(tab.dataset.id);
  });
  $("tabbar").addEventListener("auxclick", (e) => { const tab = e.target.closest(".tab"); if (tab && e.button === 1) closeTab(tab.dataset.id); });
  document.body.addEventListener("click", (e) => {
    const cmd = e.target.closest("[data-cmd]");
    if (cmd) { e.preventDefault(); ({ "new-plan": newPlan, "new-spec": newSpec, "new-reaction": newReaction, "new-arena": newArena, "export-ws": exportWs, reset: resetWs,
      problems: () => { store.ptab = "problems"; showPanel(true); } })[cmd.dataset.cmd](); return; }
    const cb = e.target.closest("[data-cmp]"); if (cb) { compiledAction(cb); return; }
    const th = e.target.closest("[data-theme]"); if (th && th.closest("#side")) { setTheme(th.dataset.theme); return; }
    const fo = e.target.closest("[data-folder]");
    if (fo && !e.target.closest(".tw")) { const [pid, layer] = fo.dataset.folder.split("|"); openLayer(pid, layer); return; }
    const tog = e.target.closest("[data-tog]");
    if (tog && (e.target.closest(".tw") || !tog.dataset.uid)) { store.open[tog.dataset.tog] = !store.open[tog.dataset.tog]; saveStore(); renderSide(); return; }
    const u = e.target.closest("[data-uid]"); if (u) { e.preventDefault(); openFile(u.dataset.uid); return; }
    const m = e.target.closest("[data-mock]"); if (m && !e.target.closest(".mockbody")) { openFile(null, m.dataset.mock); return; }
  });
  $("trail").addEventListener("click", trailClick);
  $("ptabs").addEventListener("click", (e) => { const b = e.target.closest("button[data-p]"); if (b) { store.ptab = b.dataset.p; saveStore(); renderPanel(); } });
  $("panelclose").onclick = () => showPanel(false);
  $("palin").addEventListener("input", palFilter);
  $("palin").addEventListener("keydown", (e) => {
    if (e.key === "ArrowDown") { palSel = Math.min(palItems.length - 1, palSel + 1); palDraw(); e.preventDefault(); }
    else if (e.key === "ArrowUp") { palSel = Math.max(0, palSel - 1); palDraw(); e.preventDefault(); }
    else if (e.key === "Enter") { palRun(palSel); e.preventDefault(); }
    else if (e.key === "Escape") $("palette").hidden = true;
  });
  $("pallist").addEventListener("click", (e) => { const p = e.target.closest(".pi[data-i]"); if (p) palRun(+p.dataset.i); });
  $("palette").addEventListener("click", (e) => { if (e.target === $("palette")) $("palette").hidden = true; });
  window.matchMedia("(prefers-color-scheme: dark)").addEventListener("change", () => { if (store.theme === "system") applyTheme(); });
  setInterval(() => { renderStatus(); if (store.ptab === "problems") renderPanel(); }, 2000);
}

async function main() {
  try { Object.assign(store, JSON.parse(localStorage.getItem(KEY) || "{}")); } catch (e) { /* start clean */ }
  WS = await (await fetch("workspace.json", { cache: "no-cache" })).json();
  indexFiles();
  if (!store.project) store.project = WS.projects[0].id;
  if (!Object.keys(store.open).length) store.open = { "p:novel-networks": true };
  $("app").classList.toggle("noside", !store.side); $("app").classList.toggle("nopanel", !store.panel);
  wire(); applyTheme();
  const saved = store.tabs || [];
  for (const t of saved) if (t.kind === "welcome" || t.kind === "mock" && !t.uid || t.uid && FILES.has(t.uid)) tabs.push(t);
  if (!tabs.length) openWelcome(); else showTab(tabs.find((t) => t.id === store.active) ? store.active : tabs[0].id);
  renderSide(); renderPanel();
  say(`Workspace loaded: ${WS.projects.length} projects, ${WS.libraries.length} libraries (built ${esc(WS.built)}).`);
}
main();
