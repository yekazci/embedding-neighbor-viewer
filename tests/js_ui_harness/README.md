# js_ui_harness: headless run of the viewer pages' real JavaScript

`run_viewer_ui_harness.js` loads a BUILT hover-viewer page, runs the page's own script blocks (error handler, core, UI) in node's
`vm` with a stubbed DOM and a recording canvas, drives it like a user (type a cell id + Go, hover, change k, tick the neighbour-panels
box, ring switch, summary button) and checks what the code DREW (neighbour dots, rings, the diamond, mapped back to cells by an independent
re-implementation of the pixel projection), the readout numbers and the summary table against expectations that do not come from the page code:
the neighbour lists of the OLD KnnSleepwalk pages (`--expected`), this file's own brute force (`--brute`), or a table computed elsewhere (`--summary-csv`).

    NODE=/path/to/reporting_env/bin/node
    $NODE tests/js_ui_harness/run_viewer_ui_harness.js <page.html> --expected temp/pbmc_small/expected_neighbours.csv --embedding umap --k 10 --k2 20 --summary
    $NODE tests/js_ui_harness/run_viewer_ui_harness.js <page.html> --brute --cells 12 --k 10 --k2 100
    $NODE tests/js_ui_harness/run_viewer_ui_harness.js <page.html> --brute --cells 3 --summary-csv temp/gbonilla_full/expected_group_summary.csv --summary-key gbonilla_full_umap_annot

Exit code 0 = all checks passed, 1 = a check failed, 2 = bad arguments. Limits: a stub, not a browser; how things LOOK on screen (CSS layout,
colours as rendered, overlaps) and real-browser speed are not checked. Negative controls (a mutated expected list; a page with a deliberately broken
line) are detected.
