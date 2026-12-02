> Release scope: this historical checkpoint documents the original workflow. Historical rendered graphics, editable graphic projects and direct third-party downloads are not distributed; the final manuscript analytical panels are provided separately in revision/Figures/. References to such files describe local workflow prerequisites or outputs.

# Anatomical redesign of Figures 2 and 3 (v54 data)

This package changes presentation only. It uses the clinical atlas from the v54 reference reconciliation package. All 36 phenotype labels and evidence-tier counts are unchanged. The anatomical groupings are schematic and do not establish specimen sampling location or tissue-specific mechanisms. The original submitted Figure 2 artwork was cropped and its original text/leader lines removed; no generated text or generated counts are used. Confirm the original artwork's publication/reuse permission before submission.

## Reproduce
`python build_figures.py` (Python 3, pandas, numpy, matplotlib, Pillow). The script reads the bundled `S1_Clinical_atlas.csv` and `anatomy_base.png` and writes PNG (4800 × 3150 pixels, 300 dpi), SVG (vector labels and count graphics with embedded raster anatomical art), and `figure_counts_verified.csv`.

## Data invariants
- Figure 2: 13 phenotype labels, 7 qualified and 11 additional conditional-only sequence–phenotype associations (18 expanded).
- Figure 3: 23 phenotype labels, 20 qualified and 18 additional conditional-only sequence–phenotype associations (38 expanded); 15 labels with qualified evidence.
- Total: 36 labels, 27 qualified, 29 additional conditional-only, 56 expanded. Summed counts represent sequence–phenotype associations, not distinct sequences across an entire figure or independent cohorts.
- No scientific analysis, analytical eligibility or manuscript text has been modified.

## Suggested revised captions
**Figure 2.** Anatomical overview of recorded non-cancer clinical associations of distinct mature miR-548 sequence entities. Thirteen curated clinical phenotypes are organized by broad anatomical groupings; colored dots denote infectious, inflammatory and autoimmune categories. Q indicates the number of distinct mature-sequence entities in the qualified tier (dark teal), C the additional conditional-only tier (ochre), and T the expanded total (Q + C). Clinical qualifiers and shared cohort provenance are documented in the evidence registry. Anatomical groupings are descriptive and do not imply tissue localization or mutually exclusive biological mechanisms.

**Figure 3.** Anatomical overview of recorded cancer-associated clinical phenotypes of distinct mature miR-548 sequence entities. The 23 expanded phenotype labels include 15 with qualified evidence. Q, C and T use the same definitions as Figure 2. Subtype and broader phenotype labels may overlap; counts are not counts of independent cohorts, incidences, causal relationships or validated targets. Anatomical groupings are schematic and do not identify sampling sites.
