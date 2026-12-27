/* viewer_ui_v2.js -- annotation version of the nearest-neighbour hover viewer.
   Needs window.KnnViewerCore (viewer_core.js) and the JSON payload held by the element with id viewer-data.

   Same two top panels as the first version (nearest cells in the picture / in the reference space), plus a third
   picture at the bottom: the same 2D coordinates coloured by an annotation (cell type, sample, ...), switchable,
   with a "focus" on a single group, the annotation make-up of the hovered cell's neighbours, and a button that
   summarises the distortion per group for the current k.
   Optional "centre view" (payload option center_view): the annotation picture is large, at the top and centred, and
   the two neighbour panels start hidden behind the checkbox "Show neighbour panels".
   k counts the cell itself (k = 10 means the cell plus 9 neighbours), as in the KnnSleepwalk pages. */
(function () {
  "use strict";

  var Core = window.KnnViewerCore;
  var D = JSON.parse(document.getElementById("viewer-data").textContent);
  var statusEl = document.getElementById("status");
  var readoutEl = document.getElementById("readout");
  var readout2El = document.getElementById("readout2");

  var COL_EMB = "#2a78d6";
  var COL_REF = "#eb6834";
  var COL_GREY = "#d6d5d0";
  var COL_INK = "#0b0b0b";
  var COL_SURFACE = "#fcfcfb";
  var COL_FOCUS = "#e34948";
  var PALETTE8 = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"];
  var TWO_PI = 6.283185307179586;

  var n = D.n;
  var dRef = D.dRef;
  var ids = D.ids;
  if (ids.length !== n) {
    throw new Error("payload has " + ids.length + " cell ids but n = " + n);
  }
  var emb = Core.decodeFloat64(D.emb_b64, n, 2);
  var ref = Core.decodeFloat64(D.ref_b64, n, dRef);

  /* ---- annotations: codes 0..L-1 index the levels (largest group first), -1 = unlabelled ---- */
  var annots = (D.annotations || []).map(function (a) {
    var nL = a.levels.length;
    if (a.codes.length !== n) {
      throw new Error("annotation '" + a.name + "' has " + a.codes.length + " codes but n = " + n);
    }
    var codes = new Int16Array(n);
    var counts = new Int32Array(nL + 1);
    var q;
    for (q = 0; q < n; q++) {
      codes[q] = a.codes[q];
      counts[codes[q] < 0 ? nL : codes[q]]++;
    }
    var byLevel = [];
    var fill = new Int32Array(nL + 1);
    for (q = 0; q <= nL; q++) {
      byLevel.push(new Int32Array(counts[q]));
    }
    for (q = 0; q < n; q++) {
      var slot = codes[q] < 0 ? nL : codes[q];
      byLevel[slot][fill[slot]++] = q;
    }
    return { name: a.name, levels: a.levels, nL: nL, codes: codes, counts: counts, byLevel: byLevel };
  });
  if (annots.length === 0) {
    throw new Error("this page version needs at least one annotation column in the payload");
  }
  statusEl.textContent = "Loaded " + n + " cells: picture = 2 dimensions, reference space = " + dRef +
    " dimensions; " + annots.length + " annotation column(s).";

  /* ---- geometry: map the embedding to canvas pixels (CSS pixels) ---- */
  var centerView = !!(D.options && D.options.center_view);
  var size = Math.max(280, Math.min(560, Math.floor((window.innerWidth - 90) / 2)));       /* the two neighbour panels */
  var sizeBig = centerView ? Math.max(420, Math.min(820, window.innerWidth - 400)) : size;  /* the annotation picture */
  var pad = 14;
  var dpr = window.devicePixelRatio || 1;
  var minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity;
  var j;
  for (j = 0; j < n; j++) {
    if (emb[2 * j] < minX) { minX = emb[2 * j]; }
    if (emb[2 * j] > maxX) { maxX = emb[2 * j]; }
    if (emb[2 * j + 1] < minY) { minY = emb[2 * j + 1]; }
    if (emb[2 * j + 1] > maxY) { maxY = emb[2 * j + 1]; }
  }
  var spanX = (maxX - minX) || 1;
  var spanY = (maxY - minY) || 1;
  function project(sz) {
    var xs = new Float64Array(n);
    var ys = new Float64Array(n);
    for (var t = 0; t < n; t++) {
      xs[t] = pad + (emb[2 * t] - minX) / spanX * (sz - 2 * pad);
      ys[t] = pad + (maxY - emb[2 * t + 1]) / spanY * (sz - 2 * pad);
    }
    return { xs: xs, ys: ys };
  }
  var projSmall = project(size);
  var projBig = centerView ? project(sizeBig) : projSmall;   /* identical arrays when both pictures have the same size */

  /* ---- panels ---- */
  function makePanel(containerId, title, colour, which, sz, proj) {
    var holder = document.getElementById(containerId);
    if (title !== null) {
      holder.querySelector("h2").textContent = title;
    }
    var canvas = holder.querySelector("canvas");
    canvas.width = Math.round(sz * dpr);
    canvas.height = Math.round(sz * dpr);
    canvas.style.width = sz + "px";
    canvas.style.height = sz + "px";
    var ctx = canvas.getContext("2d");
    var base = document.createElement("canvas");
    base.width = canvas.width;
    base.height = canvas.height;
    return { canvas: canvas, ctx: ctx, base: base, bctx: base.getContext("2d"), colour: colour, which: which,
             holder: holder, xs: proj.xs, ys: proj.ys };
  }

  /* radius (CSS pixels) of the data points; the highlight markers are scaled from it so that they fit the dots */
  var baseR = n > 20000 ? 0.9 : (n > 5000 ? 1.2 : 1.7);

  function clearBase(p) {
    p.bctx.setTransform(1, 0, 0, 1, 0, 0);
    p.bctx.clearRect(0, 0, p.base.width, p.base.height);
    p.bctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  }

  function drawBase(p) {
    clearBase(p);
    p.bctx.fillStyle = COL_GREY;
    for (var q = 0; q < n; q++) {
      p.bctx.beginPath();
      p.bctx.arc(p.xs[q], p.ys[q], baseR, 0, TWO_PI);
      p.bctx.fill();
    }
  }

  var panels = [
    makePanel("panel-left", D.titles[0], COL_EMB, 1, size, projSmall),
    makePanel("panel-right", D.titles[1], COL_REF, 2, size, projSmall)
  ];
  var apanel = makePanel("panel-annot", null, COL_INK, 2, sizeBig, projBig);
  panels.forEach(drawBase);

  /* ---- annotation picture: colours, legend, focus ---- */
  var annotToggle = document.getElementById("annot-toggle");
  var annotSelect = document.getElementById("annot-select");
  var focusSelect = document.getElementById("focus-select");
  var summaryButton = document.getElementById("summary-button");
  var annotWrap = document.getElementById("annot-wrap");
  var legendEl = document.getElementById("legend-annot");
  var summaryEl = document.getElementById("summary");
  var curAnnot = 0;
  var focusLevel = -1;       /* -1 = no focus, otherwise a level index (nL = the unlabelled cells) */

  function levelName(a, L) {
    return L >= a.nL ? "(unlabelled)" : String(a.levels[L]);
  }

  function levelColour(a, L) {
    if (focusLevel >= 0) {
      return L === focusLevel ? COL_FOCUS : COL_GREY;
    }
    return (L < a.nL && L < PALETTE8.length) ? PALETTE8[L] : COL_GREY;
  }

  function drawAnnotBase() {
    var a = annots[curAnnot];
    clearBase(apanel);
    var bctx = apanel.bctx;
    var pass, L, t, q;
    for (pass = 0; pass < 2; pass++) {      /* pass 0: grey groups first; pass 1: coloured groups on top */
      for (L = 0; L <= a.nL; L++) {
        var col = levelColour(a, L);
        if ((pass === 0) !== (col === COL_GREY)) { continue; }
        bctx.fillStyle = col;
        var list = a.byLevel[L];
        for (t = 0; t < list.length; t++) {
          q = list[t];
          bctx.beginPath();
          bctx.arc(apanel.xs[q], apanel.ys[q], baseR, 0, TWO_PI);
          bctx.fill();
        }
      }
    }
  }

  function rebuildLegend() {
    var a = annots[curAnnot];
    legendEl.textContent = "";
    for (var L = 0; L <= a.nL; L++) {
      if (L === a.nL && a.counts[L] === 0) { continue; }
      var item = document.createElement("div");
      item.className = "legend-item" + (L === focusLevel ? " active" : "");
      var sw = document.createElement("span");
      sw.className = "swatch";
      sw.style.background = (focusLevel >= 0) ? (L === focusLevel ? COL_FOCUS : COL_GREY) : levelColour(a, L);
      item.appendChild(sw);
      item.appendChild(document.createTextNode(levelName(a, L) + " (" + a.counts[L] + ")"));
      (function (level) {
        item.addEventListener("click", function () {
          setFocus(focusLevel === level ? -1 : level);
        });
      })(L);
      legendEl.appendChild(item);
    }
  }

  function rebuildFocusOptions() {
    var a = annots[curAnnot];
    focusSelect.textContent = "";
    var all = document.createElement("option");
    all.value = "-1";
    all.textContent = "(all groups)";
    focusSelect.appendChild(all);
    for (var L = 0; L <= a.nL; L++) {
      if (L === a.nL && a.counts[L] === 0) { continue; }
      var o = document.createElement("option");
      o.value = String(L);
      o.textContent = levelName(a, L) + " (" + a.counts[L] + ")";
      focusSelect.appendChild(o);
    }
    focusSelect.value = String(focusLevel);
  }

  function setFocus(level) {
    focusLevel = level;
    focusSelect.value = String(level);
    drawAnnotBase();
    rebuildLegend();
    redraw();
  }

  annots.forEach(function (a, idx) {
    var o = document.createElement("option");
    o.value = String(idx);
    o.textContent = a.name + " (" + a.nL + " groups)";
    annotSelect.appendChild(o);
  });
  annotSelect.value = "0";
  rebuildFocusOptions();
  rebuildLegend();
  drawAnnotBase();

  annotSelect.addEventListener("change", function () {
    curAnnot = parseInt(annotSelect.value, 10);
    focusLevel = -1;
    rebuildFocusOptions();
    rebuildLegend();
    drawAnnotBase();
    summaryEl.textContent = "";
    redraw();
  });
  focusSelect.addEventListener("change", function () {
    setFocus(parseInt(focusSelect.value, 10));
  });
  annotToggle.addEventListener("change", function () {
    annotWrap.style.display = annotToggle.checked ? "flex" : "none";
  });

  /* ---- state ---- */
  var kInput = document.getElementById("k-input");
  var jumpInput = document.getElementById("jump-input");
  var jumpButton = document.getElementById("jump-button");
  var sizeInput = document.getElementById("size-input");
  sizeInput.value = String(baseR);
  var kMax = Math.min(D.k_max, n);
  var k = Math.max(1, Math.min(D.k_default, kMax));
  kInput.min = "1";
  kInput.max = String(kMax);
  kInput.value = String(k);

  var distBuf = new Float64Array(n);
  var heapBuf = new Float64Array(kMax);
  var markBuf = new Uint8Array(n);
  var marks = new Uint8Array(n);   /* 1 = in the picture's set, 2 = in the reference set, 3 = both */
  var countBuf = new Int32Array(Math.max.apply(null, annots.map(function (a) { return a.nL + 1; })));
  var current = -1;
  var pinned = false;
  var showRing = true;
  var showPanels = true;           /* the two neighbour panels; hidden by default in the centre view */
  var summary = null;
  var curEmbSet = null;
  var curRefSet = null;
  var idToIndex = null;

  function compute(i) {
    curEmbSet = Core.kNearest(emb, n, 2, i, k, distBuf, heapBuf);
    curRefSet = Core.kNearest(ref, n, dRef, i, k, distBuf, heapBuf);
    summary = Core.summarise(curEmbSet, curRefSet, markBuf);
    marks.fill(0);
    var t;
    for (t = 1; t < curEmbSet.length; t++) { marks[curEmbSet[t]] |= 1; }
    for (t = 1; t < curRefSet.length; t++) { marks[curRefSet[t]] |= 2; }
    current = i;
  }

  function diamond(ctx, cx, cy, ds) {
    ctx.beginPath();
    ctx.moveTo(cx, cy - ds);
    ctx.lineTo(cx + ds, cy);
    ctx.lineTo(cx, cy + ds);
    ctx.lineTo(cx - ds, cy);
    ctx.closePath();
    ctx.fillStyle = COL_INK;
    ctx.fill();
    ctx.lineWidth = 1.2;
    ctx.strokeStyle = COL_SURFACE;
    ctx.stroke();
  }

  function drawHighlights(p) {
    var ctx = p.ctx;
    var q;
    var hiR = baseR * 1.7 + 0.8;      /* neighbour marker radius */
    var ringR = hiR + 1.4;            /* black ring: in both spaces */
    var ds = hiR + 2.2;               /* half-size of the diamond that marks the hovered cell */
    for (q = 0; q < n; q++) {
      var m = marks[q];
      if ((m & p.which) === 0) { continue; }
      ctx.beginPath();
      ctx.arc(p.xs[q], p.ys[q], hiR, 0, TWO_PI);
      ctx.fillStyle = p.colour;
      ctx.fill();
      ctx.lineWidth = 1;
      ctx.strokeStyle = COL_SURFACE;
      ctx.stroke();
      if (m === 3 && showRing) {
        ctx.beginPath();
        ctx.arc(p.xs[q], p.ys[q], ringR, 0, TWO_PI);
        ctx.lineWidth = 1.5;
        ctx.strokeStyle = COL_INK;
        ctx.stroke();
      }
    }
    diamond(ctx, p.xs[current], p.ys[current], ds);
  }

  /* annotation picture: black rings on the hovered cell's nearest cells in the REFERENCE space, plus the diamond */
  function drawAnnotHighlights() {
    var ctx = apanel.ctx;
    var hiR = baseR * 1.7 + 0.8;
    for (var q = 0; q < n; q++) {
      if ((marks[q] & 2) === 0) { continue; }
      ctx.beginPath();
      ctx.arc(apanel.xs[q], apanel.ys[q], hiR, 0, TWO_PI);
      ctx.lineWidth = 1.6;
      ctx.strokeStyle = COL_INK;
      ctx.stroke();
    }
    diamond(ctx, apanel.xs[current], apanel.ys[current], hiR + 2.2);
  }

  function paintPanel(p, withHighlights, highlightFn) {
    p.ctx.setTransform(1, 0, 0, 1, 0, 0);
    p.ctx.clearRect(0, 0, p.canvas.width, p.canvas.height);
    p.ctx.drawImage(p.base, 0, 0);
    p.ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    if (withHighlights) { highlightFn(p); }
  }

  /* "microglia 5, myeloid-derived cells 3, T cells 1": the biggest groups among the neighbours in set */
  function composition(a, set) {
    Core.labelCounts(set, a.codes, a.nL, countBuf);
    var parts = [];
    for (var L = 0; L <= a.nL; L++) {
      if (countBuf[L] > 0) { parts.push({ name: levelName(a, L), c: countBuf[L] }); }
    }
    parts.sort(function (x, y) { return y.c - x.c; });
    return parts.slice(0, 4).map(function (x) { return x.name + " " + x.c; }).join(", ") +
      (parts.length > 4 ? ", +" + (parts.length - 4) + " more" : "");
  }

  function redraw() {
    if (showPanels) {
      paintPanel(panels[0], current >= 0, drawHighlights);
      paintPanel(panels[1], current >= 0, drawHighlights);
    }
    paintPanel(apanel, current >= 0, drawAnnotHighlights);
    if (current < 0 || summary === null) {
      readoutEl.textContent = "Hover over a cell, or type a cell id and press Go.";
      readout2El.textContent = "";
      return;
    }
    var pct = isNaN(summary.fraction) ? "n/a" : Math.round(100 * summary.fraction) + "%";
    readoutEl.textContent = "Cell " + ids[current] + "  |  k = " + k + " (the cell + " + (k - 1) + " neighbours)  |  " +
      "in the picture: " + summary.nEmbedding + ", in reference space: " + summary.nReference + "  |  " +
      "shared: " + summary.nShared + " of " + summary.nReference + " (" + pct + ")" +
      ((summary.nEmbedding !== k - 1 || summary.nReference !== k - 1) ? "  |  distance ties: all tied cells are included" : "") +
      (pinned ? "  |  PINNED: click a panel to release" : "");
    var a = annots[curAnnot];
    var own = a.codes[current];
    var sameE = Core.sameLabelCount(curEmbSet, a.codes);
    var sameR = Core.sameLabelCount(curRefSet, a.codes);
    readout2El.textContent = a.name + ": this cell is " + (own < 0 ? "(unlabelled)" : levelName(a, own)) +
      (own < 0 ? "" : "  |  neighbours with the same label: in the picture " + sameE + " of " + (curEmbSet.length - 1) +
        ", in reference space " + sameR + " of " + (curRefSet.length - 1)) +
      "  |  reference-space neighbours: " + composition(a, curRefSet) +
      "  |  picture neighbours: " + composition(a, curEmbSet);
  }

  /* ---- events ---- */
  var pending = null;
  function onMove(p, ev) {
    if (pinned) { return; }
    var rect = p.canvas.getBoundingClientRect();
    var hadPending = pending !== null;
    pending = { x: ev.clientX - rect.left, y: ev.clientY - rect.top };
    if (!hadPending) {
      window.requestAnimationFrame(function () {
        var at = pending;
        pending = null;
        if (at === null) { return; }
        var hit = Core.pickNearest(p.xs, p.ys, n, at.x, at.y);
        if (hit === null || hit.dist2 > 30 * 30) { return; }
        if (hit.index !== current) {
          compute(hit.index);
          redraw();
        }
      });
    }
  }
  [panels[0], panels[1], apanel].forEach(function (p) {
    p.canvas.addEventListener("mousemove", function (ev) { onMove(p, ev); });
    p.canvas.addEventListener("click", function () {
      if (pinned) {
        pinned = false;
      } else if (current >= 0) {
        pinned = true;
      }
      redraw();
    });
  });

  kInput.addEventListener("change", function () {
    var v = parseInt(kInput.value, 10);
    if (isNaN(v)) { v = k; }
    k = Math.max(1, Math.min(v, kMax));
    kInput.value = String(k);
    if (current >= 0) { compute(current); }
    redraw();
  });

  sizeInput.addEventListener("input", function () {
    var v = parseFloat(sizeInput.value);
    if (isNaN(v) || v <= 0) { return; }
    baseR = v;
    panels.forEach(drawBase);
    drawAnnotBase();
    redraw();
  });

  function jump() {
    var wanted = jumpInput.value.trim();
    if (wanted === "") { return; }
    if (idToIndex === null) {
      idToIndex = new Map();
      for (var q = 0; q < n; q++) { idToIndex.set(ids[q], q); }
    }
    if (!idToIndex.has(wanted)) {
      readoutEl.textContent = "No cell with id \"" + wanted + "\" in this page.";
      return;
    }
    compute(idToIndex.get(wanted));
    pinned = true;
    redraw();
  }
  jumpButton.addEventListener("click", jump);
  jumpInput.addEventListener("keydown", function (ev) {
    if (ev.key === "Enter") { jump(); }
  });

  /* ---- distortion per group for the current k and annotation (computed in slices so the page stays responsive) ---- */
  var summaryToken = 0;
  function pctText(x) {
    return isNaN(x) ? "n/a" : Math.round(100 * x) + "%";
  }

  function renderSummary(a, kk, frac, sameE, sameR) {
    var fracAgg = Core.aggregateByLabel(frac, a.codes, a.nL);
    var eAgg = Core.aggregateByLabel(sameE, a.codes, a.nL);
    var rAgg = Core.aggregateByLabel(sameR, a.codes, a.nL);
    var rows = [{ name: "All cells", cells: n, f: fracAgg.allMean, e: eAgg.allMean, r: rAgg.allMean }];
    var order = [];
    for (var L = 0; L <= a.nL; L++) {
      if (a.counts[L] > 0) { order.push(L); }
    }
    order.sort(function (x, y) { return a.counts[y] - a.counts[x]; });
    order.forEach(function (L) {
      rows.push({ name: levelName(a, L), cells: a.counts[L], f: fracAgg.mean[L], e: eAgg.mean[L], r: rAgg.mean[L] });
    });
    summaryEl.textContent = "";
    var note = document.createElement("div");
    note.id = "summary-note";
    note.textContent = "Computed for k = " + kk + " (the cell + " + (kk - 1) + " neighbours), annotation " + a.name +
      ". 'Kept' = share of the real (reference-space) neighbours that are also neighbours in the picture; " +
      "'same group' = share of a cell's neighbours that carry its own label.";
    summaryEl.appendChild(note);
    var table = document.createElement("table");
    var head = document.createElement("tr");
    ["Group", "Cells", "Real neighbours kept in picture", "Same group: picture", "Same group: reference space"].forEach(function (h) {
      var th = document.createElement("th");
      th.textContent = h;
      head.appendChild(th);
    });
    table.appendChild(head);
    rows.forEach(function (row) {
      var tr = document.createElement("tr");
      [row.name, String(row.cells), pctText(row.f), pctText(row.e), pctText(row.r)].forEach(function (txt) {
        var td = document.createElement("td");
        td.textContent = txt;
        tr.appendChild(td);
      });
      table.appendChild(tr);
    });
    summaryEl.appendChild(table);
  }

  summaryButton.addEventListener("click", function () {
    var token = ++summaryToken;
    var a = annots[curAnnot];
    var kk = k;
    var frac = new Float64Array(n);
    var sameE = new Float64Array(n);
    var sameR = new Float64Array(n);
    var dist2 = new Float64Array(n);
    var heap2 = new Float64Array(kMax);
    var mark2 = new Uint8Array(n);
    var i = 0;
    summaryEl.textContent = "Computing ... 0%";
    function step() {
      if (token !== summaryToken) { return; }
      var stop = Math.min(n, i + 40);
      for (; i < stop; i++) {
        var e = Core.kNearest(emb, n, 2, i, kk, dist2, heap2);
        var r = Core.kNearest(ref, n, dRef, i, kk, dist2, heap2);
        frac[i] = Core.summarise(e, r, mark2).fraction;
        if (a.codes[i] < 0) {
          sameE[i] = NaN;
          sameR[i] = NaN;
        } else {
          sameE[i] = e.length > 1 ? Core.sameLabelCount(e, a.codes) / (e.length - 1) : NaN;
          sameR[i] = r.length > 1 ? Core.sameLabelCount(r, a.codes) / (r.length - 1) : NaN;
        }
      }
      if (i < n) {
        summaryEl.textContent = "Computing ... " + Math.round(100 * i / n) + "%";
        window.setTimeout(step, 0);
      } else {
        renderSummary(a, kk, frac, sameE, sameR);
      }
    }
    step();
  });

  /* optional switch (only on pages built with the ring-toggle option): hide or show the black ring that marks a
     neighbour shared by both spaces; the shared count in the readout is unaffected */
  var ringToggle = document.getElementById("ring-toggle");
  if (D.options && D.options.ring_toggle) {
    document.getElementById("ring-label").style.display = "";
    ringToggle.checked = false;      /* on pages with the switch the ring starts HIDDEN; tick the box to show it */
    showRing = false;
  }
  ringToggle.addEventListener("change", function () {
    showRing = ringToggle.checked;
    redraw();
  });

  /* optional centre view: the annotation picture is the centre of attention, the two neighbour panels are hidden until
     the box "Show neighbour panels" is ticked (they are not painted while hidden) */
  var panelsToggle = document.getElementById("panels-toggle");
  var panelsEl = document.getElementById("panels");
  if (centerView) {
    document.getElementById("app").className = "center-mode";
    document.getElementById("panels-label").style.display = "";
    panelsToggle.checked = false;
    panelsEl.style.display = "none";
    showPanels = false;
  }
  panelsToggle.addEventListener("change", function () {
    showPanels = panelsToggle.checked;
    panelsEl.style.display = showPanels ? "flex" : "none";
    redraw();
  });

  /* optional export panel (payload option export_panel; used by the neighbour-exactness verification): for pasted cell ids and
     a list of k values it runs the page's OWN compute() (the very code the hover uses), reads the resulting neighbour sets and
     the page's own counts, and writes them as a TSV. Neighbours are every cell the page marks, the cell itself excluded; the
     squared distance is recomputed here from the decoded coordinates (17 significant digits); the last line is a CRC-32 of all
     preceding text so that a truncated copy/paste is detectable. Changing nothing else: the page state (k, current cell) is restored. */
  if (D.options && D.options.export_panel) {
    document.getElementById("export-panel").style.display = "";
    var exIds = document.getElementById("export-ids");
    var exKs = document.getElementById("export-ks");
    var exOut = document.getElementById("export-out");
    var exStatus = document.getElementById("export-status");
    var crcTable = null;
    var crc32 = function (text) {
      if (crcTable === null) {
        crcTable = new Uint32Array(256);
        for (var a = 0; a < 256; a++) {
          var c = a;
          for (var b = 0; b < 8; b++) { c = (c & 1) ? (0xEDB88320 ^ (c >>> 1)) : (c >>> 1); }
          crcTable[a] = c >>> 0;
        }
      }
      var bytes = new TextEncoder().encode(text);
      var crc = 0xFFFFFFFF;
      for (var q = 0; q < bytes.length; q++) { crc = crcTable[(crc ^ bytes[q]) & 0xFF] ^ (crc >>> 8); }
      return ((crc ^ 0xFFFFFFFF) >>> 0).toString(16).padStart(8, "0");
    };
    var sqDist = function (arr, d, i, j) {
      var s = 0;
      for (var t = 0; t < d; t++) { var df = arr[d * i + t] - arr[d * j + t]; s += df * df; }
      return s;
    };
    var buildExport = function () {
      if (idToIndex === null) {
        idToIndex = new Map();
        for (var t = 0; t < n; t++) { idToIndex.set(ids[t], t); }
      }
      var wantedIds = exIds.value.split(/\r?\n/).map(function (s) { return s.trim(); }).filter(function (s) { return s.length > 0; });
      var wantedKs = exKs.value.split(",").map(function (s) { return parseInt(s.trim(), 10); }).filter(function (v) { return !isNaN(v); });
      var savedK = k;
      var savedCurrent = current;
      var lines = ["#knn_export_v1\tn_cells=" + n + "\tk_max=" + kMax, "barcode\tk\tspace\tneighbour_barcode\tsquared_distance"];
      wantedIds.forEach(function (id) {
        if (!idToIndex.has(id)) { lines.push("#error\t" + id + "\tnot_in_page"); return; }
        var i = idToIndex.get(id);
        wantedKs.forEach(function (kk) {
          if (kk < 1 || kk > kMax) { lines.push("#error\t" + id + "\tk_out_of_range_" + kk); return; }
          k = kk;
          compute(i);
          lines.push("#query\t" + id + "\t" + kk + "\tn_embedding=" + summary.nEmbedding + "\tn_reference=" + summary.nReference +
            "\tn_shared=" + summary.nShared);
          var t2;
          for (t2 = 1; t2 < curEmbSet.length; t2++) {
            lines.push([id, kk, "picture", ids[curEmbSet[t2]], sqDist(emb, 2, i, curEmbSet[t2]).toPrecision(17)].join("\t"));
          }
          for (t2 = 1; t2 < curRefSet.length; t2++) {
            lines.push([id, kk, "reference", ids[curRefSet[t2]], sqDist(ref, dRef, i, curRefSet[t2]).toPrecision(17)].join("\t"));
          }
        });
      });
      k = savedK;
      if (savedCurrent >= 0) { compute(savedCurrent); }
      var body = lines.join("\n") + "\n";
      return body + "#crc32\t" + crc32(body) + "\n";
    };
    var lastExport = "";
    document.getElementById("export-generate").addEventListener("click", function () {
      lastExport = buildExport();
      exOut.value = lastExport;
      exStatus.textContent = " " + (lastExport.split("\n").length - 1) + " lines; crc32 " + lastExport.trim().split("\t").pop();
      redraw();
    });
    document.getElementById("export-download").addEventListener("click", function () {
      if (lastExport === "") { lastExport = buildExport(); exOut.value = lastExport; }
      var blob = new Blob([lastExport], { type: "text/tab-separated-values" });
      var link = document.createElement("a");
      link.href = URL.createObjectURL(blob);
      link.download = "knn_export_" + n + "cells.tsv";
      document.body.appendChild(link);
      link.click();
      document.body.removeChild(link);
    });
  }

  redraw();
})();
