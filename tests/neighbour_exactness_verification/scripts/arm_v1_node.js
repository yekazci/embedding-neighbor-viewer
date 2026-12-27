// arm_v1_node.js -- arm V1: the neighbour code that is INSIDE A BUILT PAGE, run headlessly in node.
// The script blocks are extracted from the built HTML (nothing is read from r_scripts/knn_hover_viewer/): the JSON payload is decoded
// with the page's own Core.decodeFloat64 and every neighbour set is computed with the page's own Core.kNearest, exactly as the hover does
// (query counted in k; every cell at squared distance <= the k-th smallest is included; the query itself is dropped here).
//
// Outputs (raw TSV; ingest_viewer_exports.py turns the first one into the canonical arm table):
//   --queries-out  barcode k space neighbour_barcode squared_distance      (query cells only; squared distance recomputed from the decoded coordinates)
//   --digests-out  barcode k space n_neighbours digest                     (ALL cells; digest = first 16 hex of sha256 of the sorted neighbour barcodes joined by "\n")
//
//   $NODE tests/neighbour_exactness_verification/scripts/arm_v1_node.js <page.html> --queries <ids.txt> --ks 10,20,100 \
//         --queries-out <raw.tsv> --digests-out <digests.tsv>
"use strict";
const fs = require("fs");
const vm = require("vm");
const crypto = require("crypto");

const argv = process.argv.slice(2);
const pagePath = argv[0];
const opt = {};
for (let i = 1; i < argv.length; i += 2) opt[argv[i].replace(/^--/, "")] = argv[i + 1];
for (const need of ["queries", "ks", "queries-out", "digests-out"]) if (!opt[need]) { console.error("missing --" + need); process.exit(2); }

const html = fs.readFileSync(pagePath, "utf8");
const scripts = [...html.matchAll(/<script([^>]*)>([\s\S]*?)<\/script>/g)].map((m) => ({ attrs: m[1], code: m[2] }));
const dataScript = scripts.find((s) => /id="viewer-data"/.test(s.attrs));
const codes = scripts.filter((s) => !/type="application\/json"/.test(s.attrs));
const coreScript = codes.find((s) => /KnnViewerCore\s*=/.test(s.code) || /window\.KnnViewerCore/.test(s.code));
if (!dataScript || !coreScript) { console.error("page does not look like a hover-viewer page"); process.exit(2); }

const windowStub = {};
const sandbox = { window: windowStub, self: windowStub, console, atob: globalThis.atob };
vm.createContext(sandbox);
vm.runInContext(coreScript.code, sandbox, { filename: "page-core-script" });
const Core = windowStub.KnnViewerCore;
if (!Core || typeof Core.kNearest !== "function") { console.error("page core script did not define KnnViewerCore.kNearest"); process.exit(1); }

const D = JSON.parse(dataScript.code);
const n = D.n, dRef = D.dRef, ids = D.ids;
const emb = Core.decodeFloat64(D.emb_b64, n, 2);
const ref = Core.decodeFloat64(D.ref_b64, n, dRef);
const ks = opt.ks.split(",").map((x) => parseInt(x, 10));
const idIndex = new Map(ids.map((b, i) => [b, i]));
const queries = fs.readFileSync(opt.queries, "utf8").split(/\r?\n/).filter(Boolean).map((b) => { if (!idIndex.has(b)) { console.error("query not in page: " + b); process.exit(2); } return idIndex.get(b); });
const isQuery = new Set(queries);

const distBuf = vm.runInContext("new Float64Array(" + n + ")", sandbox);   // created INSIDE the page context (instanceof checks in the core)
const heapBuf = vm.runInContext("new Float64Array(" + Math.max(...ks, 1) + ")", sandbox);
const sq = (arr, d, i, j) => { let s = 0; for (let t = 0; t < d; t++) { const df = arr[d * i + t] - arr[d * j + t]; s += df * df; } return s; };

const qOut = ["barcode\tk\tspace\tneighbour_barcode\tsquared_distance"];
const dOut = ["barcode\tk\tspace\tn_neighbours\tdigest"];
const t0 = Date.now();
for (const kk of ks) {
  if (kk > Math.min(D.k_max, n)) { console.error("k " + kk + " exceeds the page's k_max"); process.exit(2); }
  for (const [space, arr, d] of [["picture", emb, 2], ["reference", ref, dRef]]) {
    for (let i = 0; i < n; i++) {
      const set = Core.kNearest(arr, n, d, i, kk, distBuf, heapBuf);       // set[0] is the cell itself
      const others = [];
      for (let t = 0; t < set.length; t++) if (set[t] !== i) others.push(set[t]);
      const names = others.map((j) => ids[j]).sort();
      dOut.push([ids[i], kk, space, names.length, crypto.createHash("sha256").update(names.join("\n")).digest("hex").slice(0, 16)].join("\t"));
      if (isQuery.has(i)) for (const j of others) qOut.push([ids[i], kk, space, ids[j], sq(arr, d, i, j).toPrecision(17)].join("\t"));
    }
    console.error("k=" + kk + " " + space + " done (" + ((Date.now() - t0) / 1000).toFixed(0) + " s)");
  }
}
for (const f of [opt["queries-out"], opt["digests-out"]]) if (fs.existsSync(f)) { console.error(f + " exists; never overwritten"); process.exit(2); }
fs.writeFileSync(opt["queries-out"], qOut.join("\n") + "\n");
fs.writeFileSync(opt["digests-out"], dOut.join("\n") + "\n");
console.log("V1 " + pagePath + ": " + n + " cells, ks " + ks.join(",") + ", wrote " + (qOut.length - 1) + " query rows and " + (dOut.length - 1) + " digests");
