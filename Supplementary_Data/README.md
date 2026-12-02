# Supplementary Data S1–S11

**Mature-Sequence Diversity and Literature-Curated Disease Associations of the Human miR-548 Family**

The following datasets accompany the article and Supplementary Methods and Results. CSV tables are UTF-8; sequence alignments use FASTA, trees use Newick, and compressed null simulations use NPZ. Source record and sequence-entity identifiers link related tables. Clinical and molecular evidence are interpreted independently.

## S1. Clinical evidence

Clinical associations are distinct mature-sequence–phenotype relationships. Qualified (1) and expanded (1) are binary membership flags; the expanded tier includes the qualified tier. Within-disease records are reported separately. Source-specific restrictions, shared cohort identifiers, sequence attribution and ontology mappings accompany the clinical evidence.

## S2. Source-level evidence

The source inventory and 178 source assessments document the evidence represented by the literature collection. The 165 retained references are numbered as in the article. Six excluded bibliography candidates and eight source-specific analytical restrictions are supplied for provenance only. A blank reference number indicates that a unique article-level link was not assigned in the consolidated crosswalk; consult the source citation and identifier. Source assessment descriptions report evidence as described in the underlying publications; consult S1 and S3 for quantitative eligibility.

## S3. Molecular interaction registry

The inventory contains 111 interaction records. Fifty-one candidates have reported site-dependent reporter evidence: 31 host-mRNA candidates in Table 1, seven historical-guide host-mRNA candidates, 12 other-RNA interactions and one allele-specific interaction. Reported molecular evidence is distinguished from eligibility, reference sequence identity and verification of the experimental reagent. Site-dependent reporter evidence does not alone establish endogenous binding.

## S4. Mature-sequence crosswalk

The miRBase 23.1 repertoire comprises 112 accession records representing 105 distinct mature sequences. Arm-specific and combined crosswalk entries are not additive. The canonical seed is nucleotides 2–8 of the ungapped mature RNA. The historical alignment and current reference mappings support the reference sensitivity analysis.

## S5. Model selection

Twenty-four nucleotide substitution models were evaluated under all-sites and 80% partial-deletion conditions for each of six alignment datasets (288 model entries). BIC and AICc are reported together with likelihood and parameter estimates.

## S6. Alignment and tree quality control

Alignment occupancy, gap distributions, informative sites, and tree and consensus quality-control summaries characterize the mature-sequence datasets.

## S7. Bootstrap support and topology

MEGA inference outputs and Newick trees accompany the split-level bootstrap and Robinson–Foulds comparisons. The original combined all-sites distinct-sequence T92 tree with 2,000 bootstrap replicates is the principal phylogeny.

## S8. Disease profiles and ontology mappings

Binary matrices contain qualified and expanded clinical evidence at broad-category, curated-phenotype, exact MONDO and broader-anchor resolutions. Zero denotes no eligible recorded evidence, not biological absence. MONDO mappings use release 2026-10-06; ancestor evidence was not propagated. See S1 for source-level clinical qualifications.

## S9. Shannon entropy

Entropy (bits) is reported by nucleotide position and by region, arm, sequence representation and occupancy threshold. Primary regional comparisons use ungapped seed positions 2–8 and non-seed positions 1 and 9–18.

## S10. Sequence–disease profile statistics

Normalized whole-sequence, seed and patristic distance matrices accompany Jaccard dissimilarities, matrix correlations, permutation tests, sensitivity analyses, fixed-margin null simulations, node-bootstrap intervals and approximate detectability benchmarks. The NPZ files contain computed null draws.

## S11. Targeted TCGA-THCA expression analysis

Processed miR-548b-3p isoform-level expression summaries, cohort data, 59 matched PTC tumor–normal pairs, paired statistics and recorded raw-file MD5 checksums. Raw GDC expression files and original GDC source downloads are not redistributed; file UUIDs in the verification record support retrieval from the GDC.

## Data organization and provenance

`FILE_INDEX.csv` maps each supplementary file to its original computational or evidence-register location. Analytical files are supplied without numerical modification. Publication-facing evidence tables select fields from the full source assessments and standardize terminology; the original registers and computational checkpoints remain available with the reproducibility workflows. Evidence restrictions, including publication-integrity and assay-specific limitations, are retained. The reference linkage for clinical component 139 is 50, 51 and 90, as recorded in the consolidated bibliographic register. No new evidence or analytical eligibility was inferred.

The supplementary tables do not constitute an exhaustive systematic review or comprehensive publication-integrity screening. Original upstream resources can be obtained from miRBase, MONDO and the NCI GDC.
