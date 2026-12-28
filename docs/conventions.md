# Conventions this code follows

Short note on two things a reader will otherwise have to reverse-engineer from the scripts:
how interpreters are invoked, and what the status words in the documentation mean.

## Interpreters are absolute paths, never activated

Every script, test and CLI in this repository calls its interpreter by full path and never
activates an environment. No `conda activate`, no `source`, no `module load`. The reason is
reproducibility under a job scheduler, where an activated shell is not guaranteed to survive
into the job and a silently different interpreter is hard to notice afterwards.

In this public copy those paths are placeholders. Substitute your own:

| placeholder | what it was |
|---|---|
| `/path/to/r_env/bin/Rscript` | R 4.5 with Seurat, RANN, FNN, BiocNeighbors, uwot, Rtsne, KnnSleepwalk |
| `/path/to/r_env_rlibs` | the matching R library tree, set through `.libPaths()` |
| `/path/to/r_env/lib/libopenblasp-r0.3.32.so` | the BLAS the R stack was built against |
| `/path/to/reporting_env/bin/python3` | Python with numpy, pandas, scipy, scikit-learn |
| `/path/to/reporting_env/bin/node` | node, for the JavaScript test arms and the UI harness |
| `/path/to/scanpy_env/bin/python3` | scanpy, used only as an independent comparison arm |
| `/path/to/single-cell-embedding-neighbour-viewer` | the project root |

R scripts are run with `--vanilla` after `unset R_LIBS_USER R_LIBS_SITE R_LIBS`, so a user
library cannot shadow the intended one. `config/Makevars_site_cxx14` records the one build
setting the R stack needed.

## Heavy table operations are recomputed in pandas

Any join on more than one key, any reshape, and any grouped aggregation whose result is
reported gets recomputed independently in pandas and compared. These failures are silent and
plausible: a non-unique key multiplies rows, a type mismatch matches only a subset, and both
return an object of the right shape with the right column names. The two
`*_pandas_crosscheck.py` files in `tests/` are that check.

The pandas version is written from the specification rather than translated from the R, since
a transliteration reproduces the original's mistakes.

## Four status words

Used throughout the documentation and meant literally:

**EXPERIMENTAL** new or unverified.
**TESTED** computational behaviour checked against tests, controlled inputs or an independent
implementation. This establishes software behaviour and nothing more.
**VALIDATED** a person has reviewed the behaviour against its scientific or visual purpose.
For figures this requires looking at them.
**TRUSTED** validated, then used repeatedly without incident.

The neighbour identities in this repository are **TESTED** (`docs/verification.md`). Exit code
zero is not evidence of scientific correctness, and reproducing a previous result establishes
equivalence rather than optimality.

## Built with coding agents

The structure follows from that: explicit input and output headers on each script, scientific
logic separated from the command-line wrappers, a session record at the end of every analysis
script, and a written test record for the central claim. The full agent rule set the project
used is not published here.
