# Reproduce Round 2 numerical analysis

Run in a fresh disposable output directory. Install requirements from `Supplementary_Data/Reproducibility/requirements.txt` in an isolated Python environment.

```sh
python Supplementary_Data/Reproducibility/run_round2.py reproduction_output
python Supplementary_Data/Reproducibility/plot_round2_statistics_portable.py figure_output
```

The first command decompresses the pinned Mondo ontology and verifies its SHA-256, reconstructs disease matrices from the byte-preserved historical inputs and as-run adjudication tables, and reruns both alternative and binary matrix correlations with archived permutations / random seeds. It does not rerun the entire literature retrieval or curation, nor overwrite the final author-confirmed source register. Use the archived confirmed screening figure and register as authoritative for retrieval; the original proposal ledger and scripts are preserved for provenance. The confirmed flow plot script is in S10 and writes to S2; run on a disposable copy. The second command redraws the new statistical figures using the archived current results. Unchanged sequence, phylogeny, entropy and TCGA workflows are retained in the previous release (linked from README); source-derived input tables and final outputs are included in S4–S7, S9 and S11. No claim of end-to-end recreation of third-party raw inputs or licensed artwork.

See Reproduction_QC.csv for archived numerical checks and current release verification.
