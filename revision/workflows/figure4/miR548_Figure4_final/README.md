> Release scope: this historical checkpoint documents the original workflow. Historical rendered graphics, editable graphic projects and direct third-party downloads are not distributed; the final manuscript analytical panels are provided separately in revision/Figures/. References to such files describe local workflow prerequisites or outputs.

# Figure 4 — selected seed annotation, 2026-11-28

User-selected style: E2, discontinuous lower brackets; gaps excluded. Each accession has seven marked nucleotides (mature RNA positions 2–8, counted without alignment gaps). Preserve original nucleotide colours and black text, sequence identifiers, alignment order, consensus and occupancy tracks.

Final main figure: accession-level 3p (53 records, 35 columns) and 5p (59 records, 41 columns), side by side at equal scale. The layout uses a nominal 180 mm width and 600 dpi raster export; final journal sizing remains subject to review. Source tracks are retained in their original position below the rows of each panel.

QC: 4,274 alignment cells, 112 identifiers, 784 seed residues and 175 contiguous bracket segments verified against original aligned FASTA and path geometry. No marked gap cells. PDF rendered and visually inspected.

Suggested legend: Figure 4. Multiple sequence alignments of human miR-548 mature sequences. (A) 53 annotated 3p accession records (35 alignment columns); (B) 59 annotated 5p accession records (41 alignment columns). Lower brackets identify nucleotides 2–8 of each ungapped mature sequence; intervening alignment gaps are excluded. Consensus and occupancy tracks are displayed below each arm-specific MUSCLE alignment. Gaps are excluded from consensus calculations; occupancy represents the number of non-gap observations at each alignment column.

Reproduce: extract the ZIP; run `python miR548_Figure4_final/assemble_figure4.py --input . --output miR548_Figure4_final` (requires lxml, CairoSVG and Pillow). Original FASTA and selected bracket source SVGs are included.

This is an incremental checkpoint, not a replacement for the full recovery archive. The final v2 3p JVP is not available here; retain your local copy. Next: supplementary deduplicated alignment panels, finalize Figure 4 legend and Methods/Results, then phylogenetic consolidation and Figure 5.
