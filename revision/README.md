# Mature-Sequence Diversity and Literature-Curated Disease Associations of the Human miR-548 Family

Version 2.0.0 accompanies the revised manuscript (Biomolecules 4632895); the published release tag is `v2.0.0-revision`. The original release `v1.0.1-submission` (DOI 10.5281/zenodo.23048837) remains the original archival snapshot and must not be overwritten. The revised archive is available at [DOI 10.5281/zenodo.24759616](https://doi.org/10.5281/zenodo.24759616).

## Authoritative evidence
Use `data/evidence/` for the final source and interaction records: 165 retained references; 6 excluded; 27 qualified and 56 expanded clinical associations; 17 within-disease records; 178 source adjudications; 111 molecular records; 31 main Table 1 entries plus 7 historical-guide host-mRNA interactions. The current evidence CSVs are authoritative; earlier workflow inputs are frozen analytical snapshots, not current evidence ledgers. SIX1 was admitted; ROBO1 was restricted. Clinical evidence eligibility and molecular interaction eligibility are assessed separately.

## Analysis resources
- S4–S7: `workflows/phylogeny/` (MEGA inputs, model results, trees and QC tables); `workflows/figure4/` and `workflows/unique_alignment/` contain alignment visualization resources.
- S8: `workflows/figure5_v25/` and `workflows/mondo_v26/` contain frozen matrices and mappings. The latter uses the MONDO 2026-10-06 ontology. For local execution obtain the exact ontology release from its upstream source and copy it to `workflows/mondo_v26/miR548_MONDO_v26/inputs/mondo.obo`; run `build_mondo.py` with the absolute `inputs` path. Keep the exact original inputs; the final manuscript panels are included in `Figures/`.
- S9: `workflows/entropy_v27/` contains alignments, entropy values and `entropy.py`.
- S10: `workflows/sequence_disease_v28/` and `workflows/statistics_v30/` contain distance matrices, results, null-model draws and scripts.
- S11: `workflows/tcga/` includes 573 file-level cohort/expression records, recorded MD5 verification with file UUIDs and filenames, 59 matched PTC pairs, paired statistics and script. Raw GDC quantification files are not included; use the file UUIDs and filenames in MD5_verification.csv to locate the public files. The MD5 records were compared with the manifest, not rehashed against the raw files here.

Run the original scripts from their respective workflow locations; review their individual READMEs and source paths before execution. Dependencies include Python, NumPy, pandas, SciPy, matplotlib, Biopython, NetworkX, and MEGA/MUSCLE/Jalview for relevant source analyses. The phylogenetic consolidation script also imports artifact_tool; an independent replacement for its workbook export has not been prepared. Full end-to-end reruns and environment pinning are not yet complete. Some archived figure scripts generate pre-formatting versions rather than exact final manuscript images. See the [verification report](../QC_release_candidate.json).

## Release scope and outstanding checks
Final analytical Figures 4–8 are included; Figures 1–3, editable artwork, historical plot exports and direct third-party source downloads are omitted. Anatomical and alignment visualization workflows require locally supplied graphics where indicated. Editorial authorization for the cited corrected publications and final journal submission checks remain separate from this computational archive. The version-specific DOI is [10.5281/zenodo.24759616](https://doi.org/10.5281/zenodo.24759616). See the [licensing scope](../LICENSE-DATA.md).
