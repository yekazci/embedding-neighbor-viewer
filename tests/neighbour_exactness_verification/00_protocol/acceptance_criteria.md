# Acceptance criteria (FROZEN)

A. Every exact arm passes the validity layer for every unit (tie-explained cases excepted).
B. For every unit all exact arms agree (PASS-EXACT); V1, V1b and V2 equal T1/T3/K1e (the tie-inclusive group) exactly; arbitrary-tie arms may
   differ only where recomputed distances prove an exact tie (PASS-TIE). Expected ties: zero in the four main datasets, present in pbmc_small.
C. V1 digests equal T1_digests for ALL cells of every page (43,269 cells on the full pages, k = 10/20/100, both spaces, both embeddings).
D. V1b/V2 readout numbers (n_shared, set sizes) equal those computed from the truth sets for the query cells.
E. The two comparators agree on every row; all negative controls are detected.
F. Seurat default (annoy) and scanpy arms: no pass/fail; recall reported per dataset/space/k (range over the two repeats); statement:
   "Seurat's EXACT search equals ours; the default annoy search is approximate and differs by X".
G. Any FAIL: identify the deviating arm from the validity layer, stop, root-cause before any code change, add a regression test, rerun in a NEW run folder.

Reporting vocabulary: executed successfully / TESTED / VALIDATED / TRUSTED as in docs/conventions.md. Passing this protocol establishes TESTED (software
behaviour, neighbour identity); VALIDATED needs the researcher's own review.
