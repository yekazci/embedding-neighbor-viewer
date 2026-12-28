# run_all_arms.sh -- the order in which the arms of run 2026-11-03_run01 were actually run (consolidated from the orchestration
# scripts that lived in temp/scratch/). A GUIDE for repeating the verification in a NEW run folder; it is not meant to be run blindly:
#   * every arm refuses to overwrite its output, so use a new RUN directory;
#   * steps marked APPROVAL need the researcher's explicit go-ahead (memory and time heavy);
#   * V2 (real browser exports) is manual: see runs/<run>/05_viewer_exports/INSTRUCTIONS.md.
# Run from the project root. Interpreters by absolute path, never activated. Temp files only in temp/scratch/.

PROJECT=/path/to/single-cell-embedding-neighbour-viewer
cd "$PROJECT"
T=tests/neighbour_exactness_verification
RUN=$T/runs/2026-11-03_run01            # CHANGE for a new run (the frozen protocol in 00_protocol/ is shared; a new run needs a new freeze check)
PY=/path/to/reporting_env/bin/python3
NODE=/path/to/reporting_env/bin/node
PYSC=/path/to/scanpy_env/bin/python3
RS=/path/to/r_env/bin/Rscript
DS=gbonilla_full,gbonilla10k,gbonilla2700,pbmc3k,pbmc_small
export TMPDIR=$PWD/temp/scratch NUMBA_CACHE_DIR=$PWD/temp/scratch/numba MPLCONFIGDIR=$PWD/temp/scratch/mpl
mkdir -p "$NUMBA_CACHE_DIR" "$MPLCONFIGDIR" "$RUN"/{02_inputs,03_arms/_logs,04_pages,05_viewer_exports,06_comparison,07_report}
unset R_LIBS_USER R_LIBS_SITE R_LIBS

# 0. FREEZE CHECK (protocol, scripts, viewer assets, harness must be unchanged)
$PY -I -B $T/scripts/freeze.py --run-dir "$RUN" --verify

# 1. raw float64 inputs (read-back checked inside the script)
$RS --vanilla $T/scripts/export_inputs.R --out-dir "$RUN/02_inputs"

# 2. test pages (annotation version, ring switch, centre view, EXPORT PANEL); command record: runs/2026-11-03_run01/04_pages/build_commands.sh
#    (one call per dataset x embedding; k default 100, pbmc_small 10; --k-max 500)

# 3. exact / reference arms, Python (reporting env)
$PY -I -B $T/scripts/arm_t1_numpy.py        --run-dir "$RUN"
$PY -I -B $T/scripts/arm_t2_page_numpy.py   --run-dir "$RUN"          # reads <run>/04_pages/<dataset>__<embedding>.html
$PY -I -B $T/scripts/arm_t1_digests.py      --run-dir "$RUN"          # per-cell digests, ALL cells

# 4. R arms, one at a time (T3 base R brute force; T4 RANN; T5 FNN; T6/T6b BiocNeighbors)
for A in T3 T4 T5 T6 T6b; do $RS --vanilla $T/scripts/arm_r_exact.R --run-dir "$RUN" --arm $A; done

# 5. scanpy_env arms (NOTE: numba wrote cache files next to pynndescent's sources inside scanpy_env in the first run)
$PYSC -I -B $T/scripts/arm_t7_sklearn.py --run-dir "$RUN" --datasets $DS
$PYSC -I -B $T/scripts/arm_s5_scanpy.py  --run-dir "$RUN" --datasets $DS
$PYSC -I -B $T/scripts/arm_s5_scanpy.py  --run-dir "$RUN" --arm-suffix _rep2 --datasets $DS

# 6. Seurat arms (S1/S2 exact rann; S3/S4 default annoy, plus repeat) and the ORIGINAL KnnSleepwalk (K1e exact, K1r rann) on the four smaller datasets
$RS --vanilla $T/scripts/arm_seurat.R --run-dir "$RUN" --arms S1,S2,S3,S4 --datasets $DS
$RS --vanilla $T/scripts/arm_seurat.R --run-dir "$RUN" --arms S3,S4 --arm-suffix _rep2 --datasets $DS
$RS --vanilla $T/scripts/arm_k1_knnsleepwalk.R --run-dir "$RUN" --datasets pbmc_small,gbonilla2700,pbmc3k,gbonilla10k

# 7. original old pages parsed (K2): existing pages only; the 1 GB 10k page and generating new 10k pages are APPROVAL steps (--include-10k, ~15 GB RAM)
$PY -I -B $T/scripts/arm_k2_oldpages.py --run-dir "$RUN" --datasets gbonilla2700,pbmc3k,pbmc_small

# 8. OUR PAGE's code: V1 (core in node, all cells) and V1b (UI harness) per page; then ingest into canonical tables
for ds in pbmc_small gbonilla2700 pbmc3k gbonilla10k gbonilla_full; do
  case $ds in pbmc_small) KS=10,20;; *) KS=10,20,100;; esac
  for e in umap tsne; do
    mkdir -p "$RUN/03_arms/V1_digests/${ds}__$e"
    $NODE $T/scripts/arm_v1_node.js "$RUN/04_pages/${ds}__$e.html" --queries $T/00_protocol/query_cells_$ds.txt --ks $KS \
          --queries-out "$RUN/03_arms/_logs/v1_raw_${ds}__$e.tsv" --digests-out "$RUN/03_arms/V1_digests/${ds}__$e/digests.tsv"
    $PY -I -B $T/scripts/ingest_viewer_exports.py --kind v1 --run-dir "$RUN" --dataset $ds --embedding $e --input "$RUN/03_arms/_logs/v1_raw_${ds}__$e.tsv"
    $NODE tests/js_ui_harness/run_viewer_ui_harness.js "$RUN/04_pages/${ds}__$e.html" --cells-file $T/00_protocol/query_cells_$ds.txt --k 10 --k2 20 --brute \
          --ks $KS --emit-tsv "$RUN/03_arms/_logs/v1b_raw_${ds}__$e.tsv"
    $PY -I -B $T/scripts/ingest_viewer_exports.py --kind v1b --run-dir "$RUN" --dataset $ds --embedding $e --input "$RUN/03_arms/_logs/v1b_raw_${ds}__$e.tsv"
  done
done

# 9. APPROVAL: the original KnnSleepwalk on the FULL 43,269 cells (45 min, peak 62 GB in the first run; cap 120 GB, one matrix at a time)
# ( ulimit -v 120000000; timeout 10800 $RS --vanilla $T/scripts/arm_k1_knnsleepwalk.R --run-dir "$RUN" --datasets gbonilla_full )

# 10. V2: MANUAL browser exports (outside JupyterLab); ingest each file:
#     $PY -I -B $T/scripts/ingest_viewer_exports.py --kind v2 --run-dir "$RUN" --dataset <dataset> --embedding <umap|tsne> --input "$RUN/05_viewer_exports/<dataset>__<embedding>.tsv"

# 11. compare: two independent comparators must agree; digests for ALL cells
$PY -I -B $T/scripts/compare.py --run-dir "$RUN"
$RS --vanilla $T/scripts/compare.R --run-dir "$RUN"
$PY -I -B $T/scripts/compare_agreement.py --py "$RUN/06_comparison/py/validity.tsv" --r "$RUN/06_comparison/r/verdicts_r.tsv" --out "$RUN/06_comparison/comparator_agreement.tsv"
$PY -I -B $T/scripts/compare_digests.py --run-dir "$RUN" --out "$RUN/06_comparison/digests.tsv"
