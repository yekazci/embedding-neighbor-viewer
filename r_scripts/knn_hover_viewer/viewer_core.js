/* viewer_core.js -- pure functions of the nearest-neighbour hover viewer (no DOM access).

   Loaded inside the page as window.KnnViewerCore, or require()-able from node without any change
   (kept that way on purpose so an automated equivalence test can be added later).

   Neighbour definition (the same as KnnSleepwalk's EXACT mode, which the old pages show):
     * Euclidean distance in the given coordinates;
     * the cell itself is ALWAYS in its own set; "k" counts the cell itself (k = 10: the cell + 9 neighbours);
     * the set is every cell whose distance is <= the k-th smallest distance among all cells (the cell itself, at
       distance 0, is one of them). With NO distance ties the set has exactly k cells; cells tied at the k-th
       distance are ALL included (the set can then hold more than k cells), so the result never depends on an
       arbitrary tie-break. (The approximate RANN search used for speed in the analysis CLI picks arbitrarily
       among tied cells, so its sets can differ from this rule only at exact ties.)
   Neighbours are computed from the full-precision doubles embedded in the page, never from rounded numbers.
*/
(function (root, factory) {
  var api = factory();
  if (typeof module === "object" && module.exports) {
    module.exports = api;
  } else {
    root.KnnViewerCore = api;
  }
})(typeof self !== "undefined" ? self : this, function () {
  "use strict";

  function base64ToBytes(b64) {
    if (typeof atob === "function") {
      var bin = atob(b64);
      var bytes = new Uint8Array(bin.length);
      for (var i = 0; i < bin.length; i++) {
        bytes[i] = bin.charCodeAt(i);
      }
      return bytes;
    }
    return new Uint8Array(Buffer.from(b64, "base64"));
  }

  /* Decode n rows x d columns of little-endian float64, row-major, from base64. */
  function decodeFloat64(b64, n, d) {
    var bytes = base64ToBytes(b64);
    if (bytes.length !== n * d * 8) {
      throw new Error("decoded " + bytes.length + " bytes but expected " + (n * d * 8) + " (" + n + " x " + d + " doubles)");
    }
    var view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
    var out = new Float64Array(n * d);
    for (var i = 0; i < out.length; i++) {
      out[i] = view.getFloat64(i * 8, true);
    }
    return out;
  }

  /* Squared Euclidean distance from row i to every row; written into out (Float64Array of length n). */
  function squaredDistances(coords, n, d, i, out) {
    var base = i * d;
    for (var j = 0; j < n; j++) {
      var s = 0;
      var o = j * d;
      for (var c = 0; c < d; c++) {
        var t = coords[o + c] - coords[base + c];
        s += t * t;
      }
      out[j] = s;
    }
    return out;
  }

  /* The nearest cells of cell i, INCLUDING i (always at position 0 of the result): every cell whose squared distance is
     <= the k-th smallest squared distance among all n cells (i itself counts, at distance 0).
     dist: scratch Float64Array(n); heapVals: scratch Float64Array with at least k entries.
     Returns an Int32Array of length >= k (longer only when cells are tied at the k-th distance); after position 0 the
     other cells are in ascending index order. */
  function kNearest(coords, n, d, i, k, dist, heapVals) {
    if (!(k >= 1 && k <= n)) {
      throw new Error("k must be between 1 and n (k = " + k + ", n = " + n + ")");
    }
    if (!(heapVals instanceof Float64Array) || heapVals.length < k) {
      throw new Error("heapVals must be a Float64Array with at least k entries");
    }
    squaredDistances(coords, n, d, i, dist);
    var size = 0;

    function swap(p, q) {
      var tmp = heapVals[p];
      heapVals[p] = heapVals[q];
      heapVals[q] = tmp;
    }
    function siftUp(pos) {
      while (pos > 0) {
        var parent = (pos - 1) >> 1;
        if (heapVals[pos] > heapVals[parent]) {
          swap(pos, parent);
          pos = parent;
        } else {
          return;
        }
      }
    }
    function siftDown(pos) {
      for (;;) {
        var left = 2 * pos + 1;
        var right = left + 1;
        var top = pos;
        if (left < size && heapVals[left] > heapVals[top]) {
          top = left;
        }
        if (right < size && heapVals[right] > heapVals[top]) {
          top = right;
        }
        if (top === pos) {
          return;
        }
        swap(pos, top);
        pos = top;
      }
    }

    /* max-heap holding the k smallest distances seen so far; its root is the k-th smallest */
    for (var j = 0; j < n; j++) {
      var v = dist[j];
      if (size < k) {
        heapVals[size] = v;
        siftUp(size);
        size++;
      } else if (v < heapVals[0]) {
        heapVals[0] = v;
        siftDown(0);
      }
    }
    var threshold = heapVals[0];

    var count = 0;
    for (j = 0; j < n; j++) {
      if (j !== i && dist[j] <= threshold) {
        count++;
      }
    }
    var result = new Int32Array(count + 1);
    result[0] = i;
    var at = 1;
    for (j = 0; j < n; j++) {
      if (j !== i && dist[j] <= threshold) {
        result[at] = j;
        at++;
      }
    }
    return result;
  }

  /* Number of cells present in both index lists. mark: scratch Uint8Array(n), all zero on entry and on exit. */
  function countShared(a, b, mark) {
    var i;
    var shared = 0;
    for (i = 0; i < a.length; i++) {
      mark[a[i]] = 1;
    }
    for (i = 0; i < b.length; i++) {
      if (mark[b[i]] === 1) {
        shared++;
      }
    }
    for (i = 0; i < a.length; i++) {
      mark[a[i]] = 0;
    }
    return shared;
  }

  /* The numbers reported by the analysis tables (n_embedding, n_reference, n_shared, frac_reference_preserved):
     the cell itself is removed from both sets and from the shared count. */
  function summarise(embSet, refSet, mark) {
    var nEmbedding = embSet.length - 1;
    var nReference = refSet.length - 1;
    var nShared = countShared(embSet, refSet, mark) - 1;
    return {
      nEmbedding: nEmbedding,
      nReference: nReference,
      nShared: nShared,
      fraction: nReference > 0 ? nShared / nReference : NaN
    };
  }

  /* Index of the point closest to (x, y) among n points with coordinates xs, ys; null if n is 0. */
  function pickNearest(xs, ys, n, x, y) {
    var best = -1;
    var bestD2 = Infinity;
    for (var j = 0; j < n; j++) {
      var dx = xs[j] - x;
      var dy = ys[j] - y;
      var d2 = dx * dx + dy * dy;
      if (d2 < bestD2) {
        bestD2 = d2;
        best = j;
      }
    }
    return best < 0 ? null : { index: best, dist2: bestD2 };
  }

  /* ---- annotation helpers (used by the annotation version of the viewer) ----
     labels: Int16Array/Int32Array of codes, one per cell: 0..nLevels-1 = a level, -1 = unlabelled. */

  /* Counts per label among the neighbours in set (position 0, the cell itself, is skipped).
     out: Int32Array(nLevels + 1); the last slot counts unlabelled neighbours. */
  function labelCounts(set, labels, nLevels, out) {
    var t;
    for (t = 0; t <= nLevels; t++) {
      out[t] = 0;
    }
    for (t = 1; t < set.length; t++) {
      var code = labels[set[t]];
      out[code < 0 ? nLevels : code]++;
    }
    return out;
  }

  /* How many neighbours (the cell itself excluded) carry the same label as the cell.
     An unlabelled cell has no "same label": 0. */
  function sameLabelCount(set, labels) {
    var own = labels[set[0]];
    if (own < 0) {
      return 0;
    }
    var c = 0;
    for (var t = 1; t < set.length; t++) {
      if (labels[set[t]] === own) {
        c++;
      }
    }
    return c;
  }

  /* Mean of values per label, ignoring NaN. Slot nLevels = unlabelled cells.
     Returns { mean: Float64Array(nLevels + 1), allMean, allCount }. */
  function aggregateByLabel(values, labels, nLevels) {
    var sum = new Float64Array(nLevels + 1);
    var cnt = new Int32Array(nLevels + 1);
    var allSum = 0;
    var allCnt = 0;
    var i;
    for (i = 0; i < values.length; i++) {
      var v = values[i];
      if (v !== v) {
        continue;
      }
      var slot = labels[i] < 0 ? nLevels : labels[i];
      sum[slot] += v;
      cnt[slot]++;
      allSum += v;
      allCnt++;
    }
    var mean = new Float64Array(nLevels + 1);
    for (i = 0; i <= nLevels; i++) {
      mean[i] = cnt[i] > 0 ? sum[i] / cnt[i] : NaN;
    }
    return { mean: mean, allMean: allCnt > 0 ? allSum / allCnt : NaN, allCount: allCnt };
  }

  return {
    version: "3",
    decodeFloat64: decodeFloat64,
    squaredDistances: squaredDistances,
    kNearest: kNearest,
    countShared: countShared,
    summarise: summarise,
    pickNearest: pickNearest,
    labelCounts: labelCounts,
    sameLabelCount: sameLabelCount,
    aggregateByLabel: aggregateByLabel
  };
});
