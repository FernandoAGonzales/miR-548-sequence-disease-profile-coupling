# Mature-Sequence Diversity and Literature-Curated Disease Associations of the Human miR-548 Family

**Version 2.0.0 — research data and computational workflows accompanying the revised manuscript (Biomolecules 4632895).**

The published release is [v2.0.0-revision](https://github.com/FernandoAGonzales/miR-548-sequence-disease-profile-coupling/releases/tag/v2.0.0-revision), archived on December 2, 2026 at [DOI 10.5281/zenodo.24759616](https://doi.org/10.5281/zenodo.24759616). The original submission remains available at [v1.0.1-submission](https://github.com/FernandoAGonzales/miR-548-sequence-disease-profile-coupling/releases/tag/v1.0.1-submission), archived at [10.5281/zenodo.23048837](https://doi.org/10.5281/zenodo.23048837). That DOI identifies the original snapshot, not this revision. The version-specific DOI above identifies the exact archived revision.

## Start here

- [Supplementary Data S1–S11](Supplementary_Data/README.md): publication-facing tables and descriptions, with a file index linking each to its underlying record or computational output.

- [Revision guide](revision/README.md): authoritative evidence and analysis resources.
- [File manifest](MANIFEST.csv): size and SHA-256 for the revision files.
- [Verification report](QC_release_candidate.json): checks performed and remaining limitations.
- [Workflow guide](WORKFLOW_GUIDE.md): input locations, historical snapshots, and prerequisites.
- [Change log](CHANGELOG.md): internal-version provenance.
- [Release notes](RELEASE_NOTES_v2.0.0-revision.md): changes relative to the submitted version.

## Scientific evidence and analytical scope

The analysis uses 112 mature accession records collapsed into 105 distinct sequence entities, 27 qualified and 56 expanded clinical sequence–phenotype associations, 31 main Table 1 reporter-supported host-mRNA entries, and 7 historical-guide host-mRNA entries. The 165 retained references are bibliographic records, not 165 independently validated interactions. Six sources are excluded from scientific support. See `Supplementary_Data/` for publication-facing data and `revision/data/evidence/` for the full source records, including eligibility and exclusions. SIX1 is represented among the qualified reporter-level candidates; ROBO1 is excluded from the qualified reporter-level set. Clinical evidence eligibility is documented separately.

## Data organization and provenance

The original submission files remain in the original release tags; they must not be used as inputs for the revised analysis. The `revision/` directory contains the revision resources. Earlier-version folders inside it preserve the original computational checkpoints; their draft README text, file names and figure exports reflect the checkpoint at the time of creation. The current evidence ledger and manuscript-facing counts supersede such draft descriptions. Do not interpret differences in the archive's version labels as independent analyses.

## Availability and scope of the data/code release

This package includes the six final analytical panels for Figures 4, 5A, 5B, 6, 7 and 8 in `revision/Figures/`, verified against the approved manuscript. Figures 1–3, Canva artwork, editable graphic projects, historical rendered plots, third-party articles and supplementary publications, full MONDO and miRBase source downloads, and the original GDC manifest and sample sheet are excluded. The underlying author-curated evidence tables, derived sequence alignments and disease mappings, analysis scripts, computed outputs, TCGA processed cohort/expression/pair tables and author-generated MD5 verification records are retained. These factual research records reference upstream sources; the release does not grant a license to external material. The original GDC files can be located using the UUIDs and filenames in the retained MD5 verification report. Obtain original source inputs directly from their providers if needed.

Source resources: miRBase release 23.1 (https://www.mirbase.org/), MONDO release 2026-10-06 (https://mondo.monarchinitiative.org/), TCGA-THCA via the NCI GDC (https://portal.gdc.cancer.gov/). Cite the original providers and literature as appropriate. The scope of this release is computational data, code and final original analytical plots, not third-party publication artwork.

The paired TCGA statistical check was previously reproduced from processed inputs; raw files were not rehashed here. Some visualization workflows require local graphics or projects excluded from this package, and the complete pipeline has not been retested. The original release and its DOI remain unchanged. The published archive and its tag remain fixed; this branch includes post-deposit citation-documentation updates only.

## Licensing

Original software and associated software documentation: [MIT](LICENSE). Original author-created curated datasets, derived results and analytical figures: [CC BY 4.0](LICENSE-DATA.md), to the extent the authors hold the rights. Third-party materials remain subject to their original terms. See [licensing scope](LICENSE-DATA.md).
