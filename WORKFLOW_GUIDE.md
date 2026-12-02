# Revision workflow map

Run in a disposable working copy: several scripts overwrite archived outputs. Do not edit the analytical input matrices or regenerate clinical eligibility from historical source tables. Original submission workflows remain in the original release.

| Supplement | Revision resources | Execution / status |
|---|---|---|
| S1–S3 | `revision/data/evidence/` | Current curated ledgers; publication-facing tables in Supplementary_Data; full source records retained |
| S4–S7 | `revision/workflows/phylogeny/` | MEGA inputs, tree files, model tables and existing QC; `consolidate.py` needs the original source inputs and artifact_tool for workbook export |
| Figure 4 | `revision/workflows/figure4/` and `unique_alignment/` | Supply the explicit input/output paths to the figure scripts; see checkpoint READMEs for input names |
| S8 / Figure 5 | `revision/workflows/figure5_v25/`, `mondo_v26/` | `plot_figure5_v25.py`; `build_mondo.py` requires the exact MONDO 2026-10-06 OBO and explicit inputs path; analytical matrices included |
| S9 / Figure 6 | `revision/workflows/entropy_v27/` | `python entropy.py` from its checkpoint directory |
| S10 / Figures 7–8 | `revision/workflows/sequence_disease_v28/` | `python analyze.py`, then `python verify_and_sensitivity.py` in its checkpoint directory |
| S10 / Fixed-margin null and bootstrap | `revision/workflows/statistics_v30/` | `python analyze.py` from its checkpoint directory |
| S11 / TCGA | `revision/workflows/tcga/` | `python miR548b3p_paired_analysis.py` reproduces paired statistics from processed inputs; raw GDC files not bundled |

The final manuscript Figure 5 panels are cropped to remove internal titles; archived plotting scripts can output the earlier title-bearing layouts. Anatomical figure scripts and count tables are included; anatomical artwork, Figure 1, historical plot exports and editable graphic assets are omitted. Final manuscript analytical Figures 4–8 (six PNGs) are included in `revision/Figures/`. Exact Figure 4/anatomical rendering requires locally supplied graphic inputs. For TCGA retrieval, use the UUIDs and filenames in the author-generated MD5_verification.csv report; the original manifest and sample sheet are not redistributed. No attempt has been made to recreate unavailable original raw inputs.

`environment.yml` records versions installed for this preparation, not a verified lock file or proof all scripts ran under that environment. MEGA, MUSCLE and Jalview must be obtained separately; the workbook export dependency artifact_tool has not been replaced. The archived workflows are preserved as provenance, not certified end-to-end executable pipelines.
