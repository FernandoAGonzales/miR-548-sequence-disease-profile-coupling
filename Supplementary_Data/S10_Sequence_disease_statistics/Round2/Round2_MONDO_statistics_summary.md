# Round 2 clinical matrix reconciliation and reviewer statistics
20 December 2026 | Biomolecules biomolecules-4632895

## Scope and status
The actual first-round submitted Word manuscript and marked PDF were verified earlier today. Their 27 qualified and 56 expanded sequence–phenotype records are the preserved analytical baseline. Group workflow assent was received to proceed, not a re-certification of every original or new assay. Candidate matrices are ready for final scientific lock, not independently authenticated or yet incorporated into the manuscript. The 81 deferred records are NOT scientifically excluded; no further routine sequential paper analyses were conducted in this step.

## Ontology and key reconciliation
Used the identical frozen MONDO OBO release (2026-10-06), SHA256 2631e8e165d41def1a46749adb1ce0a336c8aba7f6bc0978729592cee8fed60b, verified before processing. All 23 candidate phenotype labels are linked to active MONDO terms with root paths (19 exact and 4 broader). Existing NSCLC histology-hold and the additional NSCLC label share the same disease concept; normalized in updated scenarios only, while keeping the source-specific qualifier and the submitted matrices unchanged. Source title identifies malignant glioma; the broad generic glioma ID is used rather than assuming grade III/IV. Explicitly preserve primary Sjögren/dry eye, acute viral myocarditis and DSA-positive transplant BOS qualifiers. No duplicate sequence–normalized-phenotype key remained. Parent/subtype relations are NOT independent cohorts or automatically merged. Six proposed descriptive categories extend the original four only in updated expanded scenarios: neurological, cardiovascular/cerebrovascular, metabolic/endocrine, musculoskeletal, transplant/alloimmune, other neoplastic. These are practical manuscript grouping choices, not MONDO-inferred exclusive classes; adenoma is not classified as cancer.

| Scenario | Associations | Occupied sequences | Granular phenotypes | MONDO anchor IDs | Exact-only keys |
|---|---:|---:|---:|---:|---:|
| Qualified (submitted) | 27 | 18 | 21 | 21 | 24 |
| Expanded (submitted) | 56 | 29 | 36 | 34 | 42 |
| Updated expanded (higher-support new candidates) | 80 | 35 | 51 | 49 | 60 |
| Updated expanded (all conditional candidates) | 96 | 37 | 56 | 54 | 75 |

Counts are distinct sequence–phenotype keys, not studies, patients or independent cohorts. Higher-support increment adds 24 and broad increment adds 40; every new candidate remains conditional. This sensitivity is incremental, not a symmetric exclusion of all historical lower-support evidence. Molecular proposals remain 43 current-guide reported site-mutant host-mRNA candidates (31 inherited + 12) and separately one HLA-G regional deletion design. They remain pending the final source/author lock and are not certified binding.

## Reviewer concern about tied distances
All eight baseline matrices matched every submitted positive/negative cell across all 105 tips (two tiers × granular, broad, exact MONDO and MONDO anchor). The four submitted phenotype Spearman results for the two tiers with unrestricted and within-annotated-arm permutation were exactly reproduced, including p-values using the original seed 548 and 9,999 simultaneous label permutations. Primary normalized whole-mature sequence edit distance against qualified granular Jaccard gives Spearman rho=0.056123, p=0.6180 (submitted BH q=0.9019). There are 143/153 pairs with no shared recorded phenotype, 93.5%; the original 5 distinct disease-distance values are reproduced.

Alternative tests on these same observed sequence nodes:
- Kendall tau-b considers ties, but cannot restore missing phenotype information.
- Shared-phenotype rank separation: AUC is P(edit distance of a no-shared-phenotype pair exceeds that of a shared-phenotype pair), with half credit for ties. AUC=.5 denotes no rank separation; not diagnostic ROC or clinical predictive performance.
- Semantic distance: MONDO is_a ancestor sets include the term itself, exclude MONDO:0000001 and MONDO:0700096, and are compared using Jaccard similarity. Sequence profiles use symmetric best-match average (mean best matches in each direction, equally weighted); distance=1−similarity. Run using all anchor mappings and an exact-only sensitivity. This accounts for hierarchy but does not recover unobserved disease annotations, and its results depend on ontology modeling and granularity. It is exploratory.
- Each null simultaneously permutes rows and columns of the disease distance matrix, unrestricted or within annotated miRNA arm, 9,999 draws, seed 548, two-sided absolute deviation from the null target (0 for rank correlation, 0.5 for AUC), plus-one p-value. The 32 alternative tests across related scenarios share a deliberately conservative BH adjustment. Original-reproduction Spearman tests are separate; new expanded Spearman comparisons are descriptive sensitivity comparisons. Leave-one-sequence-out effect ranges are stability diagnostics, **not confidence intervals**.

| Qualified set, unrestricted | Effect | p | BH q (32 alternatives) |
|---|---:|---:|---:|
| Submitted Spearman (granular Jaccard) | 0.0561 | 0.6180 | original 0.9019 |
| Kendall tau-b | 0.0478 | 0.6120 | 0.8496 |
| Shared/no-shared phenotype rank AUC | 0.5692 | 0.5977 | 0.8496 |
| MONDO anchor semantic Spearman | −0.0249 | 0.8631 | 0.8909 |
| MONDO exact-only semantic Spearman (17 tips) | −0.0374 | 0.7926 | 0.8909 |

The primary semantic anchor analysis has 136 distinct distances across 153 pairs, no distance exactly 1, compared with 5 distinct Jaccard distances and 143 pairs at 1. This is because related disease terms have shared ancestors; it is not additional observed clinical evidence. Across all alternatives and both permutation schemes, no adjusted result is significant (minimum raw p=.0940, minimum BH q=.5492). For higher-support and broad new-expanded anchor semantic Spearman, rho=−.1109 (p=.1723) and −.0962 (p=.2307), respectively; neither indicates robust coupling. Avoid claims that sequence and disease are definitively independent. Ascertainment, shared cohorts, sampling heterogeneity and sparse literature remain limits.

## Next priority: search audit and revision
No more routine full-paper extraction. Reconcile fresh date-stamped PubMed and HMDD v4 retrievals, duplicates, 32 historically cited but not retrieved sources, 575 records, title/abstract screening/exclusion reasons, and the 81 deferred/not fully assessed records. No retrospective exclusions for convenience. A PRISMA-style flow must explicitly report incomplete coverage; check the editor's required scope before claiming a complete update. If a full assessment is required, seek agreement on focused update or extension rather than hide incompleteness. Freeze final author-approved evidence and then update figures, supplementary tables, response and actual submitted Word file, maintaining anatomical figures 2–3. Finally synchronize a new GitHub release/Zenodo version, preserving original DOI/version provenance.

## Reproducibility
The archive contains 32 binary matrices, two scope mappings, original input proposals, exact baseline QC, category and key inventories, 40 statistics rows, 40 permutation null arrays, semantic term similarities/profile distances, source/decision logs, and executable scripts. Full prior source assessments remain in original checkpoints. For re-run use:
- baseline supplementary archive miR548_Supplementary_Data_S1-S11.zip (Library libfile_4a3071e6a4848191b0a738aa7cd0e6d9; SHA256 5e03d959286b33c4d26fde6b394b44992349039369bae6014fb3b9b9273eb031);
- the exact mondo.obo (Library libfile_fd7a5f3ea8bc8191b4ca40caec810823, checksum above);
- run build_round2_matrices.py BASELINE.zip mondo.obo inputs OUTDIR, followed by test_robustness.py BASELINE.zip mondo.obo OUTDIR. Python packages numpy, pandas, scipy. Re-run statistics may take approximately one minute.
