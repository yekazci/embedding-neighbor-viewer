/* Headless UI harness for the nearest-neighbour hover viewer pages.

   Loads a BUILT page (HTML), takes the page's own <script> blocks (error handler, core, UI) exactly as shipped, and runs
   them in node's vm with a stubbed DOM and a recording canvas. It then drives the page the way a user does (type a cell id
   and press Go, hover, change k, tick the neighbour-panels box, press the summary button) and checks what the code did:
     * what it DREW: neighbour dots per panel, black rings, the diamond, mapped back to cell indices by an independent
       re-implementation of the pixel projection;
     * the numbers in the readout lines;
     * (annotation pages) the group table of the summary button.
   Expected neighbours come from outside the page code: either an expected-neighbours CSV taken from the OLD KnnSleepwalk
   pages (--expected), or an independent brute force written in this file (--brute).

   Limits (stated, not hidden): this is a stub, not a browser. It does not check how anything looks on screen (colours as
   rendered, overlaps, layout), only the drawing calls the page makes. Run with the documented node by absolute path:
     NODE=/path/to/reporting_env/bin/node
     $NODE tests/js_ui_harness/run_viewer_ui_harness.js <page.html> [--expected expected_neighbours.csv --embedding umap]
                                  [--k 10] [--cells all|N|id,id,...] [--brute] [--summary] [--k2 20]
   Exit code 0 = all checks passed, 1 = a check failed, 2 = bad arguments / page could not be loaded. */
"use strict";
const fs = require("fs");
const vm = require("vm");

// ---------------------------------------------------------------- arguments
const argv = process.argv.slice(2);
if (argv.length === 0 || argv[0].startsWith("--")) {
  console.error("usage: run_viewer_ui_harness.js <page.html> [--expected csv --embedding umap|tsne] [--k 10] [--cells all|N|id,id] [--brute] [--summary] [--k2 20]");
  process.exit(2);
}
const pagePath = argv[0];
const opt = { k: 10, cells: "all", brute: false, summary: false, expected: null, embedding: null, k2: null, summaryCsv: null, summaryKey: null };
for (let i = 1; i < argv.length; i++) {
  const a = argv[i];
  if (a === "--brute") opt.brute = true;
  else if (a === "--summary") opt.summary = true;
  else if (a === "--expected") opt.expected = argv[++i];
  else if (a === "--embedding") opt.embedding = argv[++i];
  else if (a === "--k") opt.k = parseInt(argv[++i], 10);
  else if (a === "--k2") opt.k2 = parseInt(argv[++i], 10);
  else if (a === "--summary-csv") opt.summaryCsv = argv[++i];
  else if (a === "--summary-key") opt.summaryKey = argv[++i];
  else if (a === "--cells") opt.cells = argv[++i];
  else if (a === "--cells-file") opt.cellsFile = argv[++i];      // one cell id per line (overrides --cells)
  else if (a === "--ks") opt.ks = argv[++i];                     // comma list of k for --emit-tsv / --export-out
  else if (a === "--emit-tsv") opt.emitTsv = argv[++i];          // write what the page DREW for every cell and k
  else if (a === "--export-out") opt.exportOut = argv[++i];      // drive the Export panel and save its text
  else { console.error("unknown argument " + a); process.exit(2); }
}
if (opt.expected && !opt.embedding) { console.error("--expected needs --embedding"); process.exit(2); }

// ---------------------------------------------------------------- fake DOM
function makeCtx(isBase) {
  const ctx = { fillStyle: "", strokeStyle: "", lineWidth: 1, log: [], baseArcs: [], _last: null, _path: [] };
  ctx.beginPath = () => { ctx._last = null; ctx._path = []; };
  ctx.moveTo = (x, y) => { ctx._path = [[x, y]]; };
  ctx.lineTo = (x, y) => { ctx._path.push([x, y]); };
  ctx.closePath = () => {};
  ctx.arc = (x, y, r) => { ctx._last = { x, y, r }; };
  ctx.fill = () => {
    if (isBase) { if (ctx._last) ctx.baseArcs.push({ x: ctx._last.x, y: ctx._last.y, r: ctx._last.r, style: ctx.fillStyle }); return; }
    if (ctx._last) ctx.log.push({ kind: "fill", ...ctx._last, style: ctx.fillStyle });
    else ctx.log.push({ kind: "fill-path", path: ctx._path.slice(), style: ctx.fillStyle });
  };
  ctx.stroke = () => {
    if (isBase) return;
    if (ctx._last) ctx.log.push({ kind: "stroke", ...ctx._last, style: ctx.strokeStyle, lw: ctx.lineWidth });
    else ctx.log.push({ kind: "stroke-path", path: ctx._path.slice(), style: ctx.strokeStyle });
  };
  ctx.clearRect = () => { if (isBase) ctx.baseArcs = []; };
  ctx.setTransform = () => {};
  ctx.drawImage = () => { ctx.log.push({ kind: "drawImage" }); };
  return ctx;
}

function makeElement(tag, id) {
  const el = { tagName: tag, id: id || "", style: {}, className: "", value: "", checked: false, min: "", max: "", step: "",
               children: [], _listeners: {}, _text: "", _holder: null };
  Object.defineProperty(el, "textContent", {
    get() { return el._text; },
    set(v) { el._text = String(v); el.children = []; }
  });
  el.addEventListener = (type, fn) => { (el._listeners[type] = el._listeners[type] || []).push(fn); };
  el.dispatch = (type, ev) => { (el._listeners[type] || []).forEach((fn) => fn(ev || {})); };
  el.appendChild = (c) => { el.children.push(c); return c; };
  el.getBoundingClientRect = () => ({ left: 0, top: 0, width: 800, height: 800 });
  el.querySelector = (sel) => {
    if (sel === "h2") { el._h2 = el._h2 || makeElement("h2"); return el._h2; }
    if (sel === "canvas") { el._canvas = el._canvas || makeCanvas(false); return el._canvas; }
    return null;
  };
  return el;
}
function makeCanvas(isBase) {
  const c = makeElement("canvas");
  c.width = 0; c.height = 0;
  c._ctx = makeCtx(isBase);
  c.getContext = () => c._ctx;
  return c;
}

// ---------------------------------------------------------------- load the page
let html;
try { html = fs.readFileSync(pagePath, "utf8"); } catch (e) { console.error("cannot read page: " + e.message); process.exit(2); }
const scripts = [...html.matchAll(/<script([^>]*)>([\s\S]*?)<\/script>/g)].map((m) => ({ attrs: m[1], code: m[2] }));
const dataScript = scripts.find((s) => /id="viewer-data"/.test(s.attrs));
const codeScripts = scripts.filter((s) => !/type="application\/json"/.test(s.attrs));
if (!dataScript || codeScripts.length < 3) { console.error("page does not look like a hover-viewer page"); process.exit(2); }
const payload = JSON.parse(dataScript.code);

const elements = {};
for (const m of html.matchAll(/\sid="([^"]+)"/g)) elements[m[1]] = makeElement("el", m[1]);
elements["viewer-data"].textContent = dataScript.code;
const baseCanvases = [];
const timers = [];
const windowStub = {
  innerWidth: 1400, devicePixelRatio: 1, _listeners: {},
  addEventListener(type, fn) { (windowStub._listeners[type] = windowStub._listeners[type] || []).push(fn); },
  requestAnimationFrame(fn) { fn(); },
  setTimeout(fn) { timers.push(fn); return timers.length; }
};
const documentStub = {
  getElementById(id) { return elements[id] || null; },
  createElement(tag) {
    if (tag === "canvas") { const c = makeCanvas(true); baseCanvases.push(c); return c; }
    return makeElement(tag);
  },
  createTextNode(t) { const n = makeElement("#text"); n.textContent = t; return n; }
};
const sandbox = { window: windowStub, document: documentStub, self: windowStub, console, atob: globalThis.atob, TextEncoder: globalThis.TextEncoder };
windowStub.window = windowStub;
vm.createContext(sandbox);
let loadError = null;
windowStub.addEventListener("error", (e) => { loadError = e.message; });
try { codeScripts.forEach((s, i) => vm.runInContext(s.code, sandbox, { filename: "page-script-" + i })); }
catch (e) { console.error("the page's scripts failed to run: " + e.message); process.exit(1); }
function flushTimers() { let guard = 0; while (timers.length && guard++ < 1e6) timers.shift()(); }

// ---------------------------------------------------------------- independent helpers
const n = payload.n, dRef = payload.dRef, ids = payload.ids;
const Core = windowStub.KnnViewerCore;
const emb = Core.decodeFloat64(payload.emb_b64, n, 2);       // decoding only; all neighbour logic below is this file's own
const ref = Core.decodeFloat64(payload.ref_b64, n, dRef);
const idIndex = new Map(ids.map((x, i) => [x, i]));
const pad = 14;
let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity;
for (let i = 0; i < n; i++) {
  minX = Math.min(minX, emb[2 * i]); maxX = Math.max(maxX, emb[2 * i]);
  minY = Math.min(minY, emb[2 * i + 1]); maxY = Math.max(maxY, emb[2 * i + 1]);
}
function project(sz) {                                         // independent re-implementation of the page's projection
  const xs = new Float64Array(n), ys = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    xs[i] = pad + (emb[2 * i] - minX) / ((maxX - minX) || 1) * (sz - 2 * pad);
    ys[i] = pad + (maxY - emb[2 * i + 1]) / ((maxY - minY) || 1) * (sz - 2 * pad);
  }
  return { xs, ys };
}
const keyOf = (x, y) => x.toFixed(6) + "," + y.toFixed(6);
function indexMap(sz) { const p = project(sz); const m = new Map(); for (let i = 0; i < n; i++) m.set(keyOf(p.xs[i], p.ys[i]), i); return { m, p }; }
function bruteSet(X, d, i, k) {                                // all cells with squared distance <= the k-th smallest (self counted), self removed
  const dist = new Float64Array(n);
  for (let j = 0; j < n; j++) { let s = 0; for (let c = 0; c < d; c++) { const t = X[j * d + c] - X[i * d + c]; s += t * t; } dist[j] = s; }
  const thr = Float64Array.from(dist).sort()[k - 1];
  const out = []; for (let j = 0; j < n; j++) if (j !== i && dist[j] <= thr) out.push(j);
  return out;
}
let expectedCsv = null;
if (opt.expected) {
  expectedCsv = new Map();
  const lines = fs.readFileSync(opt.expected, "utf8").split(/\r?\n/).filter(Boolean);
  const head = lines[0].split(",");
  const col = (name) => head.indexOf(name);
  for (const line of lines.slice(1)) {
    const f = line.split(",");                                  // ids contain no commas; neighbour lists use ';'
    if (f[col("embedding")] !== opt.embedding || parseInt(f[col("k")], 10) !== opt.k) continue;
    const key = f[col("cell_id")] + "|" + f[col("space")];
    expectedCsv.set(key, (f[col("neighbour_ids")] || "").split(";").filter(Boolean));
  }
}
function expectedSets(i, k) {
  if (expectedCsv && k === opt.k) {
    const get = (space) => (expectedCsv.get(ids[i] + "|" + space) || null);
    const pic = get("picture"), rf = get("reference");
    if (pic && rf) return { pic: pic.map((x) => idIndex.get(x)), ref: rf.map((x) => idIndex.get(x)), source: "old KnnSleepwalk page" };
  }
  if (opt.brute || !expectedCsv) return { pic: bruteSet(emb, 2, i, k), ref: bruteSet(ref, dRef, i, k), source: "harness brute force" };
  return null;
}
const sorted = (a) => Array.from(a).sort((x, y) => x - y);
const sameSet = (a, b) => { const x = sorted(a), y = sorted(b); return x.length === y.length && x.every((v, t) => v === y[t]); };
const diffText = (a, b) => { const A = new Set(a), B = new Set(b); return "only drawn: " + sorted(a.filter((x) => !B.has(x))).slice(0, 8).join(",") + " | only expected: " + sorted(b.filter((x) => !A.has(x))).slice(0, 8).join(","); };

// ---------------------------------------------------------------- page handles
const el = (id) => elements[id];
const leftCanvas = el("panel-left").querySelector("canvas"), rightCanvas = el("panel-right").querySelector("canvas");
const annotCanvas = el("panel-annot") ? el("panel-annot").querySelector("canvas") : null;
const isAnnotated = !!annotCanvas && (payload.annotations || []).length > 0;
const centerView = !!(payload.options && payload.options.center_view);
const ringSwitch = !!(payload.options && payload.options.ring_toggle);
const sizeSmall = parseFloat(leftCanvas.style.width), sizeBig = isAnnotated ? parseFloat(annotCanvas.style.width) : sizeSmall;
const mapSmall = indexMap(sizeSmall), mapBig = sizeBig === sizeSmall ? mapSmall : indexMap(sizeBig);
const baseR = baseCanvases[0]._ctx.baseArcs.length ? baseCanvases[0]._ctx.baseArcs[0].r : NaN;
const hiR = baseR * 1.7 + 0.8, ringR = hiR + 1.4;
const COL = { emb: "#2a78d6", ref: "#eb6834", ink: "#0b0b0b" };
const near = (a, b) => Math.abs(a - b) < 1e-9;

let nPass = 0, nFail = 0; const failures = [];
function check(desc, ok, detail) {
  if (ok) nPass++; else { nFail++; failures.push(desc + (detail ? "  -> " + detail : "")); }
}
function clearLogs() { [leftCanvas, rightCanvas, annotCanvas].forEach((c) => { if (c) c._ctx.log = []; }); }
function drawn(canvas, idxMap) {                              // what the last repaint of a main canvas drew, as cell index sets
  const out = { fillBlue: [], fillOrange: [], ringInk: [], strokeInkHi: [], diamond: null, painted: false };
  for (const e of canvas._ctx.log) {
    if (e.kind === "drawImage") { out.painted = true; continue; }
    if (e.kind === "fill" && near(e.r, hiR)) {
      const i = idxMap.m.get(keyOf(e.x, e.y));
      if (e.style === COL.emb) out.fillBlue.push(i); else if (e.style === COL.ref) out.fillOrange.push(i);
    } else if (e.kind === "stroke" && e.style === COL.ink) {
      const i = idxMap.m.get(keyOf(e.x, e.y));
      if (near(e.r, ringR)) out.ringInk.push(i); else if (near(e.r, hiR)) out.strokeInkHi.push(i);
    } else if (e.kind === "fill-path" && e.path.length === 4) {
      const cx = e.path.reduce((s, p) => s + p[0], 0) / 4, cy = e.path.reduce((s, p) => s + p[1], 0) / 4;
      out.diamond = idxMap.m.get(keyOf(cx, cy));
    }
  }
  return out;
}
function parseReadout(text) {
  const m = /in the picture: (\d+), in reference space: (\d+)\s+\|\s+shared: (\d+) of (\d+)/.exec(text);
  return m ? { nPic: +m[1], nRef: +m[2], shared: +m[3], of: +m[4] } : null;
}
function sameLabelExpected(a, setIdx, i) {
  const codes = payload.annotations[a].codes; const own = codes[i]; if (own < 0) return null;
  return setIdx.filter((j) => codes[j] === own).length;
}

function verifyCurrent(i, k, what, panelsShown) {
  const exp = expectedSets(i, k);
  if (!exp) return;
  const L = drawn(leftCanvas, mapSmall), R = drawn(rightCanvas, mapSmall);
  const A = isAnnotated ? drawn(annotCanvas, mapBig) : null;
  const shared = exp.pic.filter((x) => exp.ref.includes(x));
  const tag = what + " cell " + ids[i] + " k=" + k;
  if (panelsShown) {
    check(tag + ": left panel drew exactly the expected picture neighbours (" + exp.source + ")", sameSet(L.fillBlue, exp.pic), diffText(L.fillBlue, exp.pic));
    check(tag + ": right panel drew exactly the expected reference neighbours", sameSet(R.fillOrange, exp.ref), diffText(R.fillOrange, exp.ref));
    check(tag + ": left panel rings (if switched on) mark exactly the shared neighbours",
          !showRingNow() ? L.ringInk.length === 0 : sameSet(L.ringInk, shared), diffText(L.ringInk, shared));
    check(tag + ": both panels mark the hovered cell with the diamond", L.diamond === i && R.diamond === i, "left " + L.diamond + ", right " + R.diamond + ", expected " + i);
  } else {
    check(tag + ": hidden neighbour panels were not painted", !L.painted && !R.painted, "left painted " + L.painted + ", right painted " + R.painted);
  }
  if (A) {
    check(tag + ": annotation picture rings mark exactly the reference-space neighbours", sameSet(A.strokeInkHi, exp.ref), diffText(A.strokeInkHi, exp.ref));
    check(tag + ": annotation picture marks the hovered cell with the diamond", A.diamond === i, "got " + A.diamond + ", expected " + i);
  }
  const r1 = parseReadout(el("readout").textContent);
  check(tag + ": readout numbers equal the expected set sizes and shared count",
        !!r1 && r1.nPic === exp.pic.length && r1.nRef === exp.ref.length && r1.shared === shared.length && r1.of === exp.ref.length,
        el("readout").textContent);
  if (isAnnotated) {
    const a = parseInt(el("annot-select").value, 10);
    const sp = sameLabelExpected(a, exp.pic, i), sr = sameLabelExpected(a, exp.ref, i);
    if (sp !== null) {
      const want = "in the picture " + sp + " of " + exp.pic.length + ", in reference space " + sr + " of " + exp.ref.length;
      check(tag + ": second readout line has the expected same-label counts", el("readout2").textContent.indexOf(want) >= 0, el("readout2").textContent.slice(0, 160));
    }
  }
}
const showRingNow = () => ringSwitch ? !!el("ring-toggle").checked : true;

// ---------------------------------------------------------------- drive the page
console.log("page: " + pagePath);
console.log("cells " + n + " | reference dims " + dRef + " | annotated " + isAnnotated + " | centre view " + centerView + " | ring switch " + ringSwitch +
            " | k default " + payload.k_default + " | canvas sizes " + sizeSmall + " / " + sizeBig);
check("page scripts ran without an error event", loadError === null, String(loadError));
check("status line says the cells were loaded", /Loaded \d+ cells/.test(el("status").textContent), el("status").textContent);
check("the neighbour-panels box matches the layout (hidden controls for the plain layout)", !centerView || el("panels-toggle").checked === false);
check("the ring box starts unticked on pages with the ring switch", !ringSwitch || el("ring-toggle").checked === false);
check("initial readout invites a hover", /Hover over a cell/.test(el("readout").textContent), el("readout").textContent);

let cellList;
if (opt.cellsFile) { const want = fs.readFileSync(opt.cellsFile, "utf8").split(/\r?\n/).filter(Boolean); cellList = want.map((x) => { if (!idIndex.has(x)) { console.error("unknown cell id " + x); process.exit(2); } return idIndex.get(x); }); }
else if (opt.cells === "all") cellList = Array.from({ length: n }, (_, i) => i);
else if (/^\d+$/.test(opt.cells)) { const N = parseInt(opt.cells, 10); cellList = Array.from({ length: Math.min(N, n) }, (_, t) => Math.floor(t * n / Math.min(N, n))); }
else cellList = opt.cells.split(",").map((x) => { if (!idIndex.has(x)) { console.error("unknown cell id " + x); process.exit(2); } return idIndex.get(x); });
if (expectedCsv && opt.cells === "all") cellList = cellList.filter((i) => expectedCsv.has(ids[i] + "|picture"));

function setK(k) { el("k-input").value = String(k); el("k-input").dispatch("change"); }
function jumpTo(i) { clearLogs(); el("jump-input").value = ids[i]; el("jump-button").dispatch("click"); }
const panelsShownNow = () => !centerView || el("panels-toggle").checked;

check("the k box starts at the page's default k", el("k-input").value === String(Math.min(payload.k_default, n)), "box " + el("k-input").value + ", payload k_default " + payload.k_default);
// 1. Go-to-cell path (pins the cell). In the centre view the neighbour panels start hidden: test hidden first, then shown.
setK(opt.k);
const firstTest = cellList[0];
jumpTo(firstTest);
verifyCurrent(firstTest, opt.k, "jump(initial state)", panelsShownNow());
if (centerView) { el("panels-toggle").checked = true; el("panels-toggle").dispatch("change"); check("ticking the box shows the neighbour panels", el("panels").style.display === "flex", String(el("panels").style.display)); }
if (ringSwitch) { el("ring-toggle").checked = true; el("ring-toggle").dispatch("change"); }
for (const i of cellList) { jumpTo(i); verifyCurrent(i, opt.k, "jump", true); }
if (ringSwitch) {
  el("ring-toggle").checked = false; el("ring-toggle").dispatch("change");
  jumpTo(cellList[0]); verifyCurrent(cellList[0], opt.k, "jump(ring off)", true);
  el("ring-toggle").checked = true; el("ring-toggle").dispatch("change");
}

// 2. Hover path: release the pin (a click on a canvas), then move the mouse onto the cell's dot in each canvas.
const hoverCells = cellList.slice(0, Math.min(cellList.length, 12));
for (const canvas of [leftCanvas, annotCanvas].filter(Boolean)) {
  const idxMap = canvas === annotCanvas ? mapBig : mapSmall;
  for (const i of hoverCells) {
    canvas.dispatch("click");                                    // unpin if pinned
    if (/PINNED/.test(el("readout").textContent)) canvas.dispatch("click");
    const alt = (i + 1) % n;                                     // the page does nothing when the mouse stays on the current cell, so move elsewhere first
    canvas.dispatch("mousemove", { clientX: idxMap.p.xs[alt], clientY: idxMap.p.ys[alt] });
    clearLogs();
    canvas.dispatch("mousemove", { clientX: idxMap.p.xs[i], clientY: idxMap.p.ys[i] });
    verifyCurrent(i, opt.k, "hover(" + (canvas === annotCanvas ? "annotation" : "left") + " canvas)", true);
  }
}

// 3. Change k
if (opt.k2) {
  setK(opt.k2);
  for (const i of cellList.slice(0, 20)) { jumpTo(i); verifyCurrent(i, opt.k2, "jump(k changed)", true); }
  setK(opt.k);
}

// 4. Unknown id message
el("jump-input").value = "NO-SUCH-CELL"; el("jump-button").dispatch("click");
check("an unknown cell id gives a message", /No cell with id/.test(el("readout").textContent), el("readout").textContent);

// 5. Summary button (annotation pages): compare with this file's own brute force
if (opt.summary && isAnnotated) {
  const a = parseInt(el("annot-select").value, 10), ann = payload.annotations[a], codes = ann.codes, nL = ann.levels.length;
  el("summary-button").dispatch("click"); flushTimers();
  const sum = el("summary");
  const table = sum.children.find((c) => c.tagName === "table");
  check("summary table was produced", !!table);
  if (table) {
    const rows = table.children.slice(1).map((tr) => tr.children.map((td) => td.textContent));
    const k = opt.k;
    const byGroup = new Map(); const add = (g, f, se, sr) => { const o = byGroup.get(g) || { n: 0, f: [], se: [], sr: [] }; o.n++; if (!isNaN(f)) o.f.push(f); if (!isNaN(se)) o.se.push(se); if (!isNaN(sr)) o.sr.push(sr); byGroup.set(g, o); };
    for (let i = 0; i < n; i++) {
      const E = bruteSet(emb, 2, i, k), Rr = bruteSet(ref, dRef, i, k);
      const sh = E.filter((x) => Rr.includes(x)).length;
      const f = Rr.length ? sh / Rr.length : NaN;
      const own = codes[i];
      const se = own < 0 || !E.length ? NaN : E.filter((j) => codes[j] === own).length / E.length;
      const sr = own < 0 || !Rr.length ? NaN : Rr.filter((j) => codes[j] === own).length / Rr.length;
      add("All cells", f, se, sr); add(own < 0 ? "(unlabelled)" : String(ann.levels[own]), f, se, sr);
    }
    const mean = (v) => (v.length ? v.reduce((s, x) => s + x, 0) / v.length : NaN);
    const pct = (x) => (isNaN(x) ? "n/a" : Math.round(100 * x) + "%");
    let rowsOk = 0, rowsBad = [];
    for (const r of rows) {
      const g = byGroup.get(r[0]); if (!g) { rowsBad.push(r[0] + " (unknown group)"); continue; }
      const want = [r[0], String(g.n), pct(mean(g.f)), pct(mean(g.se)), pct(mean(g.sr))];
      if (want.join("|") === r.join("|")) rowsOk++; else rowsBad.push(r.join(" / ") + "  vs expected  " + want.join(" / "));
    }
    check("summary table: every group row equals the harness brute force (" + rowsOk + " of " + rows.length + " rows)", rowsBad.length === 0 && rows.length === byGroup.size, rowsBad.slice(0, 3).join(" ;; "));
  }
}

// 6. Summary button against a table of expected values computed elsewhere (a CSV with page, column, k, group, cells, kept,
//    same_picture, same_reference); also times the page's own computation. Percent values must agree within 0.51 points
//    (the CSV holds 4 decimals, the page rounds to whole percent).
if (opt.summaryCsv && isAnnotated) {
  const lines = fs.readFileSync(opt.summaryCsv, "utf8").split(/\r?\n/).filter(Boolean);
  const head = lines[0].split(","); const col = (name) => head.indexOf(name);
  const a = parseInt(el("annot-select").value, 10), colName = payload.annotations[a].name;
  setK(opt.k);
  const want = new Map();
  for (const line of lines.slice(1)) {
    const f = line.split(",");
    if (f[col("page")] === opt.summaryKey && f[col("column")] === colName && parseInt(f[col("k")], 10) === opt.k)
      want.set(f[col("group")], { cells: +f[col("cells")], kept: +f[col("kept")], sp: +f[col("same_picture")], sr: +f[col("same_reference")] });
  }
  const t0 = process.hrtime.bigint();
  el("summary-button").dispatch("click"); flushTimers();
  const secs = Number(process.hrtime.bigint() - t0) / 1e9;
  const table = el("summary").children.find((c) => c.tagName === "table");
  check("summary (expected CSV): table produced", !!table);
  if (table) {
    const rows = table.children.slice(1).map((tr) => tr.children.map((td) => td.textContent));
    const num = (t) => (t === "n/a" ? NaN : parseFloat(t));
    const bad = [];
    for (const r of rows) {
      const w = want.get(r[0]);
      if (!w) { bad.push(r[0] + " (no expected row)"); continue; }
      const okRow = parseInt(r[1], 10) === w.cells && Math.abs(num(r[2]) - 100 * w.kept) <= 0.51 &&
                    (isNaN(num(r[3])) ? isNaN(w.sp) : Math.abs(num(r[3]) - 100 * w.sp) <= 0.51) &&
                    (isNaN(num(r[4])) ? isNaN(w.sr) : Math.abs(num(r[4]) - 100 * w.sr) <= 0.51);
      if (!okRow) bad.push(r.join(" / ") + "  vs expected  " + [w.cells, (100 * w.kept).toFixed(2), (100 * w.sp).toFixed(2), (100 * w.sr).toFixed(2)].join(" / "));
    }
    check("summary (expected CSV): all " + rows.length + " group rows agree with the independently computed values", bad.length === 0 && rows.length === want.size, bad.slice(0, 3).join(" ;; "));
    console.log("summary button for " + n + " cells, k=" + opt.k + ", annotation " + colName + ": " + secs.toFixed(1) + " s in node (stubbed DOM; a browser will differ)");
  }
}

// 7. Record what the page DREW (and printed) for every listed cell and k: a TSV for the neighbour-exactness verification (arm V1b).
if (opt.emitTsv) {
  const ksList = (opt.ks || String(opt.k)).split(",").map((x) => parseInt(x, 10));
  if (centerView && !el("panels-toggle").checked) { el("panels-toggle").checked = true; el("panels-toggle").dispatch("change"); }
  const out = ["barcode\tk\tspace\tneighbour_barcode\tn_picture\tn_reference\tn_shared"];
  let missingReadout = 0;
  for (const kk of ksList) {
    setK(kk);
    for (const i of cellList) {
      jumpTo(i);
      const L = drawn(leftCanvas, mapSmall), R = drawn(rightCanvas, mapSmall), r1 = parseReadout(el("readout").textContent);
      if (!r1) { missingReadout++; continue; }
      for (const j of L.fillBlue) out.push([ids[i], kk, "picture", ids[j], r1.nPic, r1.nRef, r1.shared].join("\t"));
      for (const j of R.fillOrange) out.push([ids[i], kk, "reference", ids[j], r1.nPic, r1.nRef, r1.shared].join("\t"));
    }
  }
  fs.writeFileSync(opt.emitTsv, out.join("\n") + "\n");
  check("emit-tsv: every readout could be parsed", missingReadout === 0, String(missingReadout) + " missing");
  console.log("wrote " + opt.emitTsv + " (" + (out.length - 1) + " neighbour rows)");
  setK(opt.k);
}

// 8. Drive the Export panel (pages built with the export option): save its text; check that the page state is restored.
if (opt.exportOut) {
  check("export panel is visible on this page", !!payload.options && payload.options.export_panel === true && el("export-panel").style.display === "", String(el("export-panel").style.display));
  const ksList = (opt.ks || String(opt.k)).split(",");
  const probeCell = cellList[0];
  jumpTo(probeCell);
  const readoutBefore = el("readout").textContent, kBefore = el("k-input").value;
  el("export-ids").value = cellList.map((i) => ids[i]).join("\n");
  el("export-ks").value = ksList.join(",");
  el("export-generate").dispatch("click");
  fs.writeFileSync(opt.exportOut, el("export-out").value);
  check("export: page state restored (same k box, same readout after generating)", el("k-input").value === kBefore && el("readout").textContent === readoutBefore, kBefore + " / " + el("k-input").value);
  console.log("wrote " + opt.exportOut + " (" + el("export-out").value.split("\n").length + " lines)");
}

// ---------------------------------------------------------------- report
console.log("checks: " + nPass + " passed, " + nFail + " failed" + (opt.expected ? " (expected neighbours: " + opt.expected + ", " + opt.embedding + ", k=" + opt.k + ")" : " (expected neighbours: harness brute force)"));
failures.slice(0, 15).forEach((f) => console.log("  FAIL: " + f));
if (failures.length > 15) console.log("  ... " + (failures.length - 15) + " more");
process.exit(nFail === 0 ? 0 : 1);
