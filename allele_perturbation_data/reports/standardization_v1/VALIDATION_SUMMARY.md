# Validation summary — v1 standardization

Status as of 2026-12-03. **These are the final Stampede3 results, after the review fixes.** All 14 standardized
datasets were converted in full on Stampede3 (`skx` nodes, code commit `627fb5f`, run on 2026-12-02), with no
subsets. Every result below comes from the converter's own `validation.json`, which compares the source stream
with the reopened output files. Jobs and run times are in `TACC_EXECUTION_REPORT.md`, and a short overview is in
`RUN_RESULTS_627fb5f.md`.

## 1. Automated tests (synthetic fixtures)

`python -I scripts/standardize/tests/run_tests.py` → **8/8 passed** on Stampede3. They ran as test job 3783282
and again at the start of every conversion job:
- cell-ID encoding
- schema validation catches errors
- integer and negative-value guards
- streaming writer round trip
- Ursu end to end
- unsorted MatrixMarket refused
- GSE288996 guide-file orientation
- HbF design-name parsing

## 2. Per-dataset results

All 14 results: `status = validated`, `subset_mode = false`, 0 errors, `code_commit = 627fb5f`. For every
matrix, the source and written shape, nnz, total count, and row/column-sum sha256 are identical. The dtype is
int32, and there are no non-integer, negative or explicitly stored zero values.

| dataset_id | Cells | RNA features | RNA nnz | RNA total counts | Other modalities | Assignment states | Output size |
|---|---|---|---|---|---|---|---|
| pepseq_gse349414 | 1,200,369 | 18,132 (probe panel) | 5,808,477,617 | 16,437,349,796 | guides 2,164 (7.08 M nnz) | single 728,069 / multiple 207,615 / none 264,685 | 12 GB |
| ursu2022_kras | 150,044 | 24,491 | 554,092,301 | 3,302,927,467 | – | single 102,767 / multiple 12,301 / none 34,976 | 1.2 GB |
| ursu2022_tp53 | 162,314 | 24,868 | 571,382,528 | 3,201,180,610 | – | single 100,760 / multiple 36,634 / none 24,920 | 1.2 GB |
| perturb_multiome_gse274113 | 152,715 | 36,601 | 585,964,824 | 2,284,217,446 | ATAC on the same cells: 14 replicates, native peaks 93,574–158,290 per replicate (1.59 B nnz, 4.10 B counts). Guides: 187,495 barcodes × 63 (1.37 M nnz) | single (author) 137,604 / unknown 15,111 | 5.8 GB |
| gata1_be_gse215253 | 299,638 | 36,601 | 1,468,005,711 | 8,676,016,680 | guides 524 | single 96,354 / unknown 75,693 / none 127,591 | 3.1 GB |
| hbf_be_gse215253 | 76,961 | 36,601 | 77,404,743 | 464,543,194 | guides 134 | single 14,883 / unknown 23,165 / none 38,913 | 197 MB |
| cd33_gse215253 | 15,269 | 36,601 | 40,805,353 | 144,187,448 | protein 1 ADT | not applicable | 99 MB |
| mouse_transplant_gse215253 | 7,968 | 36,601 | 12,984,528 | 39,294,950 | protein 1 ADT | not applicable | 38 MB |
| superbseq_remod10k | 9,500 | 62,754 | 64,862,321 | 285,250,877 | edit sites 63 | single 4,352 / multiple 1,409 / none 3,737 / unknown 2 | 141 MB |
| superbseq_remod500 | 583 | 62,754 | 4,597,487 | 28,388,648 | edit sites 40 | single 270 / multiple 130 / none 183 | 17 MB |
| superbseq_benchreps | 24,714 | 58,485 | 190,797,591 | 936,766,569 | edit sites 941 | single 16,239 / none 5,740 / unknown 2,735 | 416 MB |
| crispr_multiome_gse288996 | 61,906 | 36,601 | 194,285,073 | 562,975,704 | ATAC on the same cells: 5 samples, native peaks 181,710–275,985 per sample (377.6 M nnz) | K562 author calls: single 11,928 / multiple 12,817 / none 8,496; unknown 28,665 (iPSC and cells without calls) | 1.4 GB |
| gotcha_patients_gse203251 | 153,149 | 36,601 (Pt-02 DOGMA only) | 44,801,658 | 123,985,983 | Pt-02 DOGMA: RNA + ATAC on the same 18,179 cells, 133,109 native peaks (109.1 M nnz, 289.6 M counts). Protein: 165 ADT (37,703 matched cells). ATAC fragments referenced (31 files) | not applicable (observational) | 366 MB |
| gotcha_celllines_gse203251 | 16,797 | – | – | – | ATAC fragments referenced (2 files) | not applicable | 1.5 MB |
| **Total** | **2,331,927** | | | | | | **26 GB** |

**Comparison with the previous full run (`2f277e8`).** Every matrix shape, nnz and total count is identical,
except where this round added data:
- GoT-ChA patients gained the Pt-02 DOGMA RNA + ATAC matrices and 2,722 DOGMA barcodes that are not in the author metadata. Cells went from 150,427 to 153,149.
- GSE288996 gained the authors' K562 guide calls.
- Superb-seq gained per-row evidence levels and corrected no-guide control selectors.

The locally tested subsets (30,000-cell PEP-seq, 3,000-cell Ursu, rep9 Perturb-multiome) are replaced by these
full runs.

"Unknown" for GATA1/HbF means the cell has guide UMIs but fails the heuristic (top guide ≥ 5 UMI and ≥ 80 %).
Those cells are kept, with their top guide as an ambiguous row and the UMI fraction as confidence. Ambiguous rows
are also kept for PEP-seq (530,509) and Ursu (KRAS 26,159; TP53 82,446).

## 3. Label evidence (what each label really is)

| Evidence level | Datasets | Count |
|---|---|---|
| exact_allele_measured | none | **0** |
| design_only nucleotide alleles, build-verified | PEP-seq (1,533 SNVs, GRCh38); HbF (92 SNV components in 91 designs, 35 compound; GRCh38 chr11) | 1,625 components |
| site_detected (on-target T7 UMI for the cell's guide) | Superb-seq remod10k 5,598 rows, remod500 426, benchreps 2,529 | 8,553 rows |
| unknown (guide inferred, no on-target T7 UMI) | Superb-seq remod10k 1,572, remod500 104, benchreps 13,710 | 15,386 rows |
| guide_detected (locus or gene) | GATA1 (514 locus guides; intended edits pending supplement); Perturb-multiome (19 TFs); GSE288996 K562 (author calls, 37 guides called) | – |
| construct_variant (ORF) | Ursu KRAS 97 + WT, TP53 98 + WT | 195 ORF labels |
| observational_genotype | GoT-ChA (JAK2 in patients; 5 loci in cell lines) | – |
| none per cell | GSE288996 iPSC | – |

Only GoT-ChA, which has measured per-cell calls, has a `cell_genotypes.parquet`. No guide call or cassette
measurement was put in a genotype table.

## 4. Data-quality findings

| Issue | Finding (evidence) | Handling |
|---|---|---|
| PEP-seq "10 problematic guides" | The flag came from a 200k-cell sample. Across all 728,069 single-guide cells, **no guide** meets it. For **100 %** of calls, the guide-count matrix UMI equals Cell Ranger's UMI at the mapped column, so the alias map is exact. Argmax agreement is 97.2 %; the low-agreement guides are 1-UMI calls tied with background guides. | Every assignment keeps the source call and UMI, the matrix UMI, the called guide's UMI fraction, a tie-aware max flag and the tie count. `assignment_confidence` stays null because the source gives none. Audit: `audits/PEPseq_guide_call_audit.csv/.json` |
| Designed vs measured | No dataset measures exact edited alleles per cell | `measured_alleles = 0`; designed alleles are in `variants.parquet` with `evidence_level = design_only` |
| HbF intended edits | The guide feature names encode them. All 92 components are REF-verified (chr11, GRCh38), with spacers within 10 bp | `variants.parquet` + `allele_events.parquet` (compound designs, 82 event components) |
| GATA1 controls | The 10 non-GATA1 guides are the authors' `non_targ_1..10` (named in the HbF features, same study) | `non_targeting_guide` with an evidence string |
| NT vs AAVS1 (Perturb-multiome) | The author label "NT" covers both NT_1–3 and AAVS1_1–3 | separate control types and control groups |
| Perturb-multiome metadata | 137,604 annotated cells. Replicates 11 and 15 are absent from GEO. The annotated CSV has an empty line after every data line | all 14 GEO replicates converted; missing replicates not inferred; a line is dropped only when it is fully empty |
| Perturb-multiome guide barcodes | 187,495 guide-library barcodes: 151,168 are ARC cells and 36,327 have no ARC cell (no RNA/ATAC). 1,547 ARC cells have no guide barcode | guide-only barcodes stay as `guides.h5ad` rows (`obs.in_arc = False`), are not cells, and are counted separately |
| GSE288996 author guide calls | Per-cell calls exist only in the authors' GitHub (`guide_caller_calls.zip`), for the 4 K562 samples. Of the 33,255 called barcodes, 14 are not in the GEO matrices. 37 guides are called; 1 has an infinite author threshold | 33,241 cells joined, 43,349 assignment rows (`guide_detected`, multiples flagged ambiguous); the 14 barcodes are excluded and listed; thresholds in `guide_call_thresholds.parquet`; iPSC stays `unknown` |
| GoT-ChA Pt-02 DOGMA | 18,179 DOGMA barcodes; 15,457 are in the author metadata, all JAK2 `Not_detected`; 2,722 are not | RNA + ATAC in `multiome/M12_dogma.h5mu`; the extra barcodes are kept with `qc_pass = False` and `src_in_author_metadata = False`; no genotype → RNA link exists for this sample |
| Superb-seq evidence and controls | A sample-inferred guide does not by itself show an edit | per row: `site_detected` if the cell has an on-target T7 UMI for its guide, otherwise `unknown`. The no-guide control selectors now use `src_inferred_guides=no-guide`, so they match only no-guide cells |
| Author-filtered vs raw cells | – | all raw cells kept; author subsets are flags (`qc_pass`, `src_author_analysis_set`, `src_in_author_metadata`, `src_in_author_processed_subset`, `src_in_author_guide_calls`) |
| Endogenous edit vs ORF | – | Ursu `orf_overexpression` / `construct_variant`; no nucleotide alleles |
| ATAC peaks | per replicate / sample | native peaks only; harmonization belongs in a separate derived view (`ATAC_FEATURE_HARMONIZATION_PLAN.md`) |
| Identifiers | – | cell IDs are unique per dataset (`dataset|sample|barcode`, asserted); feature IDs are unique (duplicate symbols get a suffix); sample IDs come from the source |
| Truncated GEO source files | Perturb-multiome rep2 fragments; Superb-seq `GSM8679748_cellByT7Allele_remod10k` (9,432 of 9,500 rows readable) and `GSM8679747_cellByGene_remod500_t7cleaned` (533 of 583) | quarantined and recorded in `dataset.yaml`; intact alternative tables used instead (rep2 uses the ARC peak counts) |

## 5. Not verified / open

- Perturb-multiome and GSE288996 intervention technology (nuclease vs CRISPRi): `unknown`, because it could not be checked against the primary publications here.
- GATA1 intended edits need the paper's supplementary guide table.
- The Superb-seq benchReps sample-to-guide mapping is inferred from sample names.
- The GoT-ChA genome build is unknown, so locus coordinates are left null on purpose. The two observational control groups (WT cells within patient, known-genotype lines) cannot be resolved to members (`LINK_VALIDATION_REPORT.md`).
- Symbol→Ensembl mapping for Ursu and Superb-seq features: `not_attempted`.
