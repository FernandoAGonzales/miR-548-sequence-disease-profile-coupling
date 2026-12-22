# Round 2 search accounting — author-confirmed initial screening
21 December 2026 | Biomolecules biomolecules-4632895

**Audit status:** all 575 fresh-search PMIDs reconciled, all counts verified against retained source files. The author reviewed the initial screening summaries and confirmed all 49 proposed exclusions on 21 December 2026. The retrieval and initial exclusion audit is closed; this is not completed systematic full-text screening or a claim of exhaustive evidence coverage. The evidence scenarios remain fixed at 27 qualified, 80 updated expanded and 96 broader associations.

## Reproducible retrieval (performed 11 December 2026)

The archived PubMed search history records 11 December 2026, 12:28:38 (time zone unspecified), and the exact Boolean query:

```
("miR-548*"[Title/Abstract] OR "miR548*"[Title/Abstract] OR "miR 548*"[Title/Abstract] OR "microRNA-548*"[Title/Abstract] OR "microRNA548*"[Title/Abstract] OR "microRNA 548*"[Title/Abstract] OR "miRNA-548*"[Title/Abstract] OR "miRNA548*"[Title/Abstract] OR "miRNA 548*"[Title/Abstract] OR "hsa-miR-548*"[Title/Abstract] OR "MIRN548*"[Title/Abstract])
```

The archived HMDD v4.0 (July 2023) export contains 53,553 association rows. Its deterministic, case-insensitive filters were independently repeated: full-match miRNA-field regex `hsa-mir-548[a-z]*(?:-[0-9]+)?(?:-[35]p)?`; additional description-field regex `(?<!\w)(?:hsa[\s-]*)?(?:mirna|microrna|mirn|mir)[\s-]*548(?![0-9])`. The first finds 151 records (127 unique PMIDs), the description supplement 158 additional rows (42 unique PMIDs, five new relative to identifier results). The union is 132 PMIDs, all in PubMed. Archive source: miR548_Round2_HMDD_Merged_Retrieval_2026-12-11.zip (retained private source audit archive), all 16 manifest entries SHA-256 verified. Raw PubMed MEDLINE, HMDD data, search history, and merge script preserved; raw third-party data kept private unless redistribution is authorized.

| Identification and initial screening | Count |
|---|---:|
| PubMed unique PMIDs | 575 |
| HMDD unique candidate PMIDs | 132 |
| Cross-database duplicates | 132 |
| Unique retrieved PMIDs | 575 |
| Author-confirmed title/abstract exclusions | 49 |
| Advanced at initial screening | 526 |

The 49 confirmed exclusions are 6 unrelated identifiers/non-human, 10 reviews/syntheses without original evidence, 15 without apparent eligible primary evidence (predictions, incidental mentions, irrelevant models), and 18 linked notices (corrections, errata, retractions or expressions of concern, kept as integrity metadata rather than independent evidence). No automatic exclusion of a corrected primary article. All 49 author-confirmed dispositions and reasons appear in Screening_exclusions_author_confirmed_49.csv. Screening_exclusion_proposals_49.csv preserves the original proposals as provenance. The author reviewed the proposed reasons and bibliographic/source screening summaries; this does not imply an independent second reviewer or full-text review of these records. The 526 are advanced candidates, not included studies.

## Disjoint coverage accounting for the 526

| Stratum | PMIDs |
|---|---:|
| Previously retained bibliography | 135 |
| Previously excluded historical bibliography (audit only) | 5 |
| New main-source or partial-source assessments | 78 |
| New abstract-only assessments, full text unavailable | 2 |
| Priority queue deferred, not full-text assessed | 79 |
| Other advanced candidates outside priority queue, not newly source-assessed | 227 |
| Total | 526 |

The original 159-record priority queue is exactly 78 main/partial-source + 2 abstract-only + 79 not full-text assessed. The former deferred tracker of 81 includes the two abstract-only records. The 227 other new candidates were outside that queue. Hence 306 new candidates lack source assessment, in addition to the two assessed only from abstracts. None may be characterized as rejected, ineligible or full-text screened. Of 78 main/partial-source assessments, one (PMID 38139300) is summary-level partial-source only, with no component rows. The other assessments have component-ledger linkage. No universal assertion of complete full-text review.

Two missing assessment metadata overlays (Sampath 37457712; Jang 40647380) were restored from already documented batch assessments. No new scientific interpretation was made. This supersedes the preliminary 76 main/partial + 2 abstract-only count. The underlying source records are unchanged. Two additional linked source leads outside fresh retrieval (Argyropoulos PMID 23358711 and Ogata PMID 24705249) were assessed for contextual/assay or shared-cohort relevance; neither supplies a new selected key. Do not add these two to the search denominator.

Among the 78 main/partial-source assessed PMIDs, mutually exclusive roles are: 23 with proposed higher-support conditional clinical and/or main reporter additions; 5 with exploratory clinical additions only; 1 separate regional site-deletion reporter candidate; 2 supporting existing keys only; and 47 with no proposed new selected key, which includes context, negative findings, limited evidence, repeats and holds. The last group is not equivalent to full-text exclusions. More than one evidence role may occur in a paper; the source role column uses the priority ordering recorded in the script.

## Historical provenance

Previous bibliography: 171 catalogued items, 165 retained and six excluded. Raw automated crosswalk recovered 139, leaving 32 without exact matching. The existing master register documents one additional PMID linkage (Lee, PMID 22128589, exact title and frozen S2). The corrected reconciliation is 140 matched (135 retained, 5 previously excluded), 31 historical-only items (30 retained, one previously excluded). These 31 do not enter the fresh search denominator. Three historical-only references link to existing expanded clinical entries (one qualified): DOI 10.1007/s10620-020-06740-2; 10.3390/molecules24020368; 10.7150/ijms.43500. Keep earlier evidence provenance transparent; no implication that the fresh query retrieved them.

The submitted 27 qualified keys link to 31 distinct bibliographic references (30 fresh, one historical-only); all 56 submitted expanded keys link to 55 distinct references (52 fresh, three historical-only); the 31 submitted reporter candidates link to 29 references (all fresh). The union of expanded clinical and main reporter source links is 68 unique references (65 fresh, three historical-only). This is a count of bibliography links attached to selected entries, not independent cohorts or newly verified included studies. Candidate higher-support clinical or main reporter additions link to 23 new PMIDs; broader clinical or main reporter additions to 28, and 29 with the separate regional site-deletion candidate. The locked selected key-source link unions (excluding the separate deletion and existing-key support-only sources) are 91 and 96 references, respectively. These are not manuscript bibliography totals.

## Locked scope and status

The primary analysis retains the original 27 qualified associations; updated expanded and broader sensitivity contain 80 and 96 distinct sequence–phenotype keys, respectively. The main molecular inventory contains 43 reported WT/site-mutant reporter candidates; the HLA-G regional site-deletion candidate remains separate. These are analytical relationship counts, not publication counts. Source roles and proposal fields retain the terminology of the as-run curation; the authoritative final screening decision fields and the locked matrices document the adopted dispositions.

The original screening proposals, pre-approval audit, and scripts remain unchanged as provenance. Author confirmation was recorded separately on 21 December 2026. The current master register, summary table, confirmed 49-record ledger and search-flow diagram reflect this confirmation. The 306 unassessed records remain unresolved, not excluded. The two abstract-only records were not fully assessed. This focused update is not a complete PRISMA full-text selection.
