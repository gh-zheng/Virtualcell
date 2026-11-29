# Validation summary — v1 standardization

Status 2026-11-28. **These are local test results.** The authoritative full conversions on Stampede3 have not run
(see `TACC_EXECUTION_REPORT.md`). Small datasets were converted in full locally as tests; the three large pilots
were tested on subsets. Every result below comes from the converter's own `validation.json`, which compares
the source stream with the reopened output files.

## 1. Automated tests (synthetic fixtures)

`python -I scripts/standardize/tests/run_tests.py` → **8/8 passed**:
- cell-ID encoding
- schema validation catches errors
- integer and negative-value guards
- streaming writer round trip
- Ursu end to end
- unsorted MatrixMarket refused
- GSE288996 guide-file orientation
- HbF design-name parsing

## 2. Per-dataset results

All results: `status = validated`, 0 errors. For every matrix: source and written shape, nnz, total count, and
row/column-sum sha256 are identical; dtype is int32; no non-integer or negative values.

| dataset_id | Local mode | Cells | RNA features | RNA nnz | RNA total counts | Other modalities | Assignment states |
|---|---|---|---|---|---|---|---|
| pepseq_gse349414 | subset (30,000 of 1,200,369) | 30,000 | 18,132 | 177,162,618 | 944,200,510 | guides 2,164 | single / multiple / none (all kept) |
| ursu2022_kras | subset (3,000 of 150,044) | 3,000 | 24,491 | 11,446,801 | 65,164,679 | – | single 1,222 / multiple 57 / none 1,721 |
| ursu2022_tp53 | subset (3,000 of 162,314) | 3,000 | 24,868 | 11,313,454 | 62,601,093 | – | single 1,448 / multiple 279 / none 1,273 |
| perturb_multiome_gse274113 | subset (rep9; earlier rep9 + rep12) | 7,106 | 36,601 | 32,338,810 | 144,644,964 | ATAC 125,131 native peaks (88.8 M nnz) | single (author) / unknown |
| gata1_be_gse215253 | **full** (28 files) | 299,638 | 36,601 | 1,468,005,711 | 8,676,016,680 | guides 524 | single 96,354 / unknown 75,693 / none 127,591 |
| hbf_be_gse215253 | **full** (8 files) | 76,961 | 36,601 | 77,404,743 | 464,543,194 | guides 134 | single 14,883 / unknown 23,165 / none 38,913 |
| cd33_gse215253 | **full** (2 files) | 15,269 | 36,601 | 40,805,353 | 144,187,448 | protein 1 ADT | not applicable |
| mouse_transplant_gse215253 | **full** | 7,968 | 36,601 | 12,984,528 | 39,294,950 | protein 1 ADT | not applicable |
| superbseq_remod10k | **full** | 9,500 | 62,754 | 64,862,321 | 285,250,877 | edit sites 63 | single 4,352 / multiple 1,409 / none 3,737 / unknown 2 |
| superbseq_remod500 | **full** | 583 | 62,754 | 4,597,487 | 28,388,648 | edit sites 40 | single 270 / multiple 130 / none 183 |
| superbseq_benchreps | **full** | 24,714 | 58,485 | 190,797,591 | 936,766,569 | edit sites 941 | single 16,239 / none 5,740 / unknown 2,735 |
| crispr_multiome_gse288996 | **full** (5 samples) | 61,906 | 36,601 | 194,285,073 | 562,975,704 | ATAC native peaks per sample: 181,710–275,985 (377.6 M nnz total) | unknown (no per-cell labels) |
| gotcha_patients_gse203251 | **full** | 150,427 | – | – | – | protein 165 ADT (37,703 matched cells); ATAC fragments referenced (31 files) | not applicable (observational) |
| gotcha_celllines_gse203251 | **full** | 16,797 | – | – | – | ATAC fragments referenced (2 files) | not applicable |

"Unknown" for GATA1/HbF means the cell has guide UMIs but fails the heuristic (top ≥ 5 UMI and ≥ 80 %). Those
cells are kept, with their top guide as an ambiguous row and the UMI fraction as confidence.

## 3. Label evidence (what each label really is)

| Evidence level | Datasets | Count |
|---|---|---|
| exact_allele_measured | none | **0** |
| design_only nucleotide alleles, build-verified | PEP-seq (1,533 SNVs, GRCh38); HbF (92 SNV components in 91 designs, 35 compound; GRCh38 chr11) | 1,625 components |
| site_detected (edit site, no sequence) | Superb-seq (63 / 40 / 941 site columns) | – |
| guide_detected (locus or gene) | GATA1 (514 locus guides; intended edits pending supplement), Perturb-multiome (19 TFs) | – |
| construct_variant (ORF) | Ursu KRAS 97 + WT, TP53 98 + WT | 195 ORF labels |
| observational_genotype | GoT-ChA (JAK2 in patients; 5 loci in cell lines) | – |
| none per cell | GSE288996 | – |

`cell_genotypes.parquet` exists only for GoT-ChA, which has measured per-cell calls. No guide call or cassette
measurement was placed in a genotype table.

## 4. Data-quality findings resolved in this round

| Issue | Finding (evidence) | Handling |
|---|---|---|
| PEP-seq "10 problematic guides" | They came from a 200k-cell sample. Over all 728,069 single-guide cells, **no guide** meets the flag; the guide-count matrix UMI equals Cell Ranger's UMI at the mapped column for **100 %** of calls (alias map exact). Argmax agreement is 97.2 %; low-agreement guides are 1-UMI calls tied with background guides. | Every assignment keeps the source call and UMI, the matrix UMI, the called guide's UMI fraction, a tie-aware max flag and the tie count; `assignment_confidence` stays null (source provides none). Audit: `audits/PEPseq_guide_call_audit.csv/.json` |
| Designed vs measured | No dataset measures exact edited alleles per cell | `measured_alleles = 0`; designed alleles in `variants.parquet` with `evidence_level = design_only` |
| HbF intended edits | Guide feature names encode them; all 92 components REF-verified (chr11 GRCh38) with spacers within 10 bp | `variants.parquet` + `allele_events.parquet` (compound designs) |
| GATA1 controls | The 10 non-GATA1 guides are the authors' `non_targ_1..10` (HbF feature names, same study) | `non_targeting_guide` with evidence string |
| NT vs AAVS1 (Perturb-multiome) | Author label "NT" covers NT_1–3 and AAVS1_1–3 | separate control types and control groups |
| Author-filtered vs raw cells | – | all raw cells kept; author subsets are flags (`qc_pass`, `src_author_analysis_set`, `src_in_author_metadata`, `src_in_author_processed_subset`) |
| Endogenous edit vs ORF | – | Ursu `orf_overexpression` / `construct_variant`; no nucleotide alleles |
| ATAC peaks | per replicate / sample | native peaks only; harmonization in a separate derived view (`ATAC_FEATURE_HARMONIZATION_PLAN.md`) |
| Identifiers | – | cell IDs unique per dataset (`dataset|sample|barcode`, asserted); feature IDs unique (duplicate symbols suffixed); sample IDs from source |
| Truncated GEO source files | Perturb-multiome rep2 fragments; Superb-seq `GSM8679748_cellByT7Allele_remod10k` (9,432/9,500 rows readable) and `GSM8679747_cellByGene_remod500_t7cleaned` (533/583) | quarantined, recorded in `dataset.yaml`; intact alternative tables used |

## 5. Not verified / open

- Perturb-multiome intervention technology (nuclease vs CRISPRi): `unknown`. Checking the primary publication was not possible here (see the full report).
- GATA1 intended edits: need the paper's supplementary guide table.
- Superb-seq benchReps sample-to-guide mapping is inferred from sample names.
- GoT-ChA genome build unknown; locus coordinates intentionally null.
- Full-size results for PEP-seq, Ursu and Perturb-multiome: pending the Stampede3 runs.
