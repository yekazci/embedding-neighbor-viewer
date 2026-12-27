/* viewer_ui.js -- canvas drawing and events of the nearest-neighbour hover viewer.
   Needs window.KnnViewerCore (viewer_core.js) and the JSON payload held by the element with id viewer-data.

   Two panels draw the SAME 2D coordinates. Hover a cell (or click to pin it):
     left panel : its k nearest cells in the 2D picture (blue)
     right panel: its k nearest cells in the reference space, e.g. the first PCs (orange)
     black ring : the cell is a nearest cell in BOTH spaces; black diamond: the hovered cell itself.
   k counts the cell itself (k = 10 means the cell plus 9 neighbours), as in the KnnSleepwalk pages. */
(function () {
  "use strict";

  var Core = window.KnnViewerCore;
  var D = JSON.parse(document.getElementById("viewer-data").textContent);
  var statusEl = document.getElementById("status");
  var readoutEl = document.getElementById("readout");

  var COL_EMB = "#2a78d6";
  var COL_REF = "#eb6834";
  var COL_GREY = "#d6d5d0";
  var COL_INK = "#0b0b0b";
  var COL_SURFACE = "#fcfcfb";

  var n = D.n;
  var dRef = D.dRef;
  var ids = D.ids;
  if (ids.length !== n) {
    throw new Error("payload has " + ids.length + " cell ids but n = " + n);
  }
  var emb = Core.decodeFloat64(D.emb_b64, n, 2);
  var ref = Core.decodeFloat64(D.ref_b64, n, dRef);
  statusEl.textContent = "Loaded " + n + " cells: picture = 2 dimensions, reference space = " + dRef + " dimensions.";

  /* ---- geometry: map the embedding to canvas pixels (CSS pixels) ---- */
  var size = Math.max(280, Math.min(560, Math.floor((window.innerWidth - 90) / 2)));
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
  var px = new Float64Array(n);
  var py = new Float64Array(n);
  for (j = 0; j < n; j++) {
    px[j] = pad + (emb[2 * j] - minX) / spanX * (size - 2 * pad);
    py[j] = pad + (maxY - emb[2 * j + 1]) / spanY * (size - 2 * pad);
  }

  /* ---- panels ---- */
  function makePanel(containerId, title, colour, which) {
    var holder = document.getElementById(containerId);
    var heading = holder.querySelector("h2");
    heading.textContent = title;
    var canvas = holder.querySelector("canvas");
    canvas.width = Math.round(size * dpr);
    canvas.height = Math.round(size * dpr);
    canvas.style.width = size + "px";
    canvas.style.height = size + "px";
    var ctx = canvas.getContext("2d");
    var base = document.createElement("canvas");
    base.width = canvas.width;
    base.height = canvas.height;
    return { canvas: canvas, ctx: ctx, base: base, bctx: base.getContext("2d"), colour: colour, which: which };
  }

  /* radius (CSS pixels) of the grey data points; the highlight markers are scaled from it so that they fit the dots */
  var baseR = n > 20000 ? 0.9 : (n > 5000 ? 1.2 : 1.7);

  function drawBase(p) {
    var bctx = p.bctx;
    bctx.setTransform(1, 0, 0, 1, 0, 0);
    bctx.clearRect(0, 0, p.base.width, p.base.height);
    bctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    bctx.fillStyle = COL_GREY;
    for (var q = 0; q < n; q++) {
      bctx.beginPath();
      bctx.arc(px[q], py[q], baseR, 0, 6.283185307179586);
      bctx.fill();
    }
  }
  var panels = [
    makePanel("panel-left", D.titles[0], COL_EMB, 1),
    makePanel("panel-right", D.titles[1], COL_REF, 2)
  ];
  panels.forEach(drawBase);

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
  var current = -1;
  var pinned = false;
  var showRing = true;
  var summary = null;
  var idToIndex = null;

  function compute(i) {
    var embSet = Core.kNearest(emb, n, 2, i, k, distBuf, heapBuf);
    var refSet = Core.kNearest(ref, n, dRef, i, k, distBuf, heapBuf);
    summary = Core.summarise(embSet, refSet, markBuf);
    marks.fill(0);
    var t;
    for (t = 1; t < embSet.length; t++) { marks[embSet[t]] |= 1; }
    for (t = 1; t < refSet.length; t++) { marks[refSet[t]] |= 2; }
    current = i;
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
      ctx.arc(px[q], py[q], hiR, 0, 6.283185307179586);
      ctx.fillStyle = p.colour;
      ctx.fill();
      ctx.lineWidth = 1;
      ctx.strokeStyle = COL_SURFACE;
      ctx.stroke();
      if (m === 3 && showRing) {
        ctx.beginPath();
        ctx.arc(px[q], py[q], ringR, 0, 6.283185307179586);
        ctx.lineWidth = 1.5;
        ctx.strokeStyle = COL_INK;
        ctx.stroke();
      }
    }
    var cx = px[current];
    var cy = py[current];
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

  function redraw() {
    for (var pi = 0; pi < panels.length; pi++) {
      var p = panels[pi];
      p.ctx.setTransform(1, 0, 0, 1, 0, 0);
      p.ctx.clearRect(0, 0, p.canvas.width, p.canvas.height);
      p.ctx.drawImage(p.base, 0, 0);
      p.ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      if (current >= 0) { drawHighlights(p); }
    }
    if (current < 0 || summary === null) {
      readoutEl.textContent = "Hover over a cell, or type a cell id and press Go.";
      return;
    }
    var pct = isNaN(summary.fraction) ? "n/a" : Math.round(100 * summary.fraction) + "%";
    readoutEl.textContent = "Cell " + ids[current] + "  |  k = " + k + " (the cell + " + (k - 1) + " neighbours)  |  " +
      "in the picture: " + summary.nEmbedding + ", in reference space: " + summary.nReference + "  |  " +
      "shared: " + summary.nShared + " of " + summary.nReference + " (" + pct + ")" +
      ((summary.nEmbedding !== k - 1 || summary.nReference !== k - 1) ? "  |  distance ties: all tied cells are included" : "") +
      (pinned ? "  |  PINNED: click a panel to release" : "");
  }

  /* ---- events ---- */
  var pending = null;
  function onMove(canvas, ev) {
    if (pinned) { return; }
    var rect = canvas.getBoundingClientRect();
    var hadPending = pending !== null;
    pending = { x: ev.clientX - rect.left, y: ev.clientY - rect.top };
    if (!hadPending) {
      window.requestAnimationFrame(function () {
        var at = pending;
        pending = null;
        if (at === null) { return; }
        var hit = Core.pickNearest(px, py, n, at.x, at.y);
        if (hit === null || hit.dist2 > 30 * 30) { return; }
        if (hit.index !== current) {
          compute(hit.index);
          redraw();
        }
      });
    }
  }
  panels.forEach(function (p) {
    p.canvas.addEventListener("mousemove", function (ev) { onMove(p.canvas, ev); });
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

  redraw();
})();
