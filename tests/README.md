# tests/

Store reusable automated tests here when permanent tests are justified.

Examples include:

- unit tests for reusable functions;
- regression tests for previously fixed bugs;
- equivalence tests for important refactoring;
- tests for stable CLI behavior;
- small deterministic test fixtures.

Not every exploratory helper or one-off notebook experiment needs a permanent test.

Temporary validation scripts, synthetic test objects, comparison files, and disposable figures should normally go under:

```text
temp/
```

Promote a test into this directory when it provides ongoing value for stable project infrastructure.

Testing establishes computational behavior. It does not by itself establish scientific validity.

## Index of the tests currently here (2026-11-03)

* `test_knn_sleepwalk_distortion.R`, `test_knn_overlap_pandas_crosscheck.py`, `test_gbonilla_grouped_summary_pandas_crosscheck.py` -- the KnnSleepwalk overlap functions and their pandas cross-checks.
* `test_knn_hover_viewer.R` (87 checks incl. `node --check` of the JS and the export-panel option), `test_knn_hover_viewer_*.py` -- the hover-viewer builder, page payloads, demo pages, old-page and full-dataset equivalence.
* `js_ui_harness/` -- runs a built page's JavaScript in node with a stubbed DOM (README inside).
* `neighbour_exactness_verification/` -- the decisive neighbour-identity test (frozen protocol, many independent arms, browser exports); start with its README, order of arms in `scripts/run_all_arms.sh`.
