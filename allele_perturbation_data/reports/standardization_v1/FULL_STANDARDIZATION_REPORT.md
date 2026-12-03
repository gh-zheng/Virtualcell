# Full standardization report — v1 (updated 2026-12-03)

## 1. Bottom line

- **All seven source datasets are fully standardized on Stampede3, with the review fixes in.** That gives 14 standardized datasets, 2,331,927 cells and 26 GB, from code `627fb5f`. Every `validation.json` reports `validated` with 0 errors and no subsetting, and 8/8 synthetic tests pass. Jobs and run times: `TACC_EXECUTION_REPORT.md`. Overview: `RUN_RESULTS_627fb5f.md`.
- **End-to-end links hold.** All 14 outputs have 0 broken links along the chain Ref/Alt → intervention → assignment → cell → raw counts → controls. Designed Ref/Alt alleles reach raw RNA for PEP-seq (all 1,045 non-control alleles, median 426 cells each) and HbF (71 of 91 designs). No dataset links Ref/Alt to ATAC. Details: `LINK_VALIDATION_REPORT.md`.
- Raw downloads are untouched, because `raw/` is read-only to all converters. Canonical matrices are raw integer counts in sparse CSR, and every output is checked against its source.

## 2. Status per dataset

| Source | Standardized dataset_id(s) | Converter | Stampede3 full run | Cells |
|---|---|---|---|---|
| PEP-seq GSE349414 (+GSE349416) | pepseq_gse349414 | `convert_pepseq.py` | validated, full | 1,200,369 |
| Ursu GSE161824 | ursu2022_kras, ursu2022_tp53 | `convert_ursu.py` | validated, full | 150,044 / 162,314 |
| Perturb-multiome GSE274113 | perturb_multiome_gse274113 | `convert_perturb_multiome.py` | validated, full (14 replicates, RNA + ATAC + guides) | 152,715 |
| GATA1 study GSE215253 | gata1_be, hbf_be, cd33, mouse_transplant | `convert_gata1_gse215253.py` | validated, full | 299,638 / 76,961 / 15,269 / 7,968 |
| Superb-seq GSE314191 | superbseq_remod10k, _remod500, _benchreps | `convert_superbseq_gse314191.py` | validated, full | 9,500 / 583 / 24,714 |
| GSE288996 | crispr_multiome_gse288996 | `convert_crispr_multiome_gse288996.py` | validated, full (RNA + ATAC + K562 author guide calls) | 61,906 |
| GoT-ChA GSE203251 | gotcha_patients, gotcha_celllines | `convert_gotcha_gse203251.py` | validated, full (patients include Pt-02 DOGMA RNA + ATAC) | 153,149 / 16,797 |

Numbers: `VALIDATION_SUMMARY.md`, `DATASET_INVENTORY.csv`, `ALLELE_LABEL_AUDIT.csv`.

## 3. How the requirements are met

| Requirement | Implementation |
|---|---|
| Raw counts only as canonical X | every block is checked integer and nonnegative before writing (int32); author-normalized matrices are not used as X |
| Sparse + streaming | PEP-seq X and the dense guide matrix are streamed in 20k-row blocks; Ursu MatrixMarket is streamed (row order verified); the Superb-seq dense TSV is streamed line by line; 10x files are read per replicate |
| Complete validation | per matrix: shape, nnz, total, row/column-sum sha256, dtype, integer/nonnegative, reopen; joins and label coverage in `validation.json`; the Perturb-multiome guide matrix is also checked against its source |
| Designed vs measured | no per-cell exact alleles exist; designed alleles are labelled `design_only`; Superb-seq is `site_detected` only where the cell's on-target T7 UMI is present, otherwise `unknown`; GoT-ChA genotypes are `observational` in `cell_genotypes.parquet` |
| Original guide calls, UMIs, confidence | PEP-seq: Cell Ranger call string, UMI, matrix UMI, called-UMI fraction and tie-aware max flag. GATA1/HbF: heuristic top-guide fraction stored as confidence, with thresholds in `dataset.yaml`. GSE288996: the authors' boolean calls, with per-guide thresholds in `guide_call_thresholds.parquet`. Ambiguous assignments are kept |
| NT vs AAVS1 | separate `non_targeting_guide` / `safe_harbor_targeting_guide` |
| Author-filtered vs raw | all raw cells kept, author subsets flagged; GoT-ChA DOGMA barcodes outside the author metadata are kept with `qc_pass = False` |
| Endogenous edit vs ORF | separate `intervention_type` / `evidence_level` (Ursu = `orf_overexpression` / `construct_variant`) |
| Replicate-specific ATAC | native peak sets per replicate/sample; no shared space invented; plan in `ATAC_FEATURE_HARMONIZATION_PLAN.md` |
| Identifier checks | unique `dataset|sample|barcode` cell IDs (asserted), unique feature IDs, sample IDs from the source; cross-file joins counted; guide-only barcodes kept apart from cells |
| No fabricated labels | GATA1 intended edits are not invented; GSE288996 iPSC cells stay `unknown`; GoT-ChA coordinates are not derived from protein names; Superb-seq sample-inferred guides are not promoted to `site_detected` |

## 4. Findings

1. **PEP-seq guide calls are internally consistent.** For 100 % of calls, the guide-count matrix UMI equals the Cell Ranger UMI at the mapped column, so the alias map is exact. The earlier "10 guides" flag was a sampling artifact: the low-agreement guides are 1-UMI calls tied with background guides. About 25 % of single-guide calls rest on a single UMI. This is recorded, so downstream views can filter on it.
2. **The HbF base-editing guide names carry the authors' intended edits.** There are 91 designs (92 SNV components, 35 of them compound designs), plus 33 `no_edit` guides and 10 non-targeting guides. All component REF bases match GRCh38 chr11, and every spacer lies within 10 bp of its edit.
3. **GATA1's 10 non-GATA1 guides are the authors' non-targeting set.** The HbF files carry the same spacers.
4. **Two more GEO-source files are truncated**, both in Superb-seq (listed in `VALIDATION_SUMMARY.md` §4), in addition to the Perturb-multiome rep2 fragments. They are quarantined, and intact alternative tables are used instead.
5. **GSE288996 per-cell guide calls exist in the authors' GitHub** (`guide_caller_calls.zip`), for the 4 K562 samples only. The calls were joined to 33,241 cells (43,349 assignment rows; cells: single 11,928, multiple 12,817, none 8,496). 14 called barcodes are not in the GEO matrices and were excluded. The 8 iPSC library guides have no calls.
6. **GoT-ChA Pt-02 DOGMA has RNA and ATAC matrices for the same cells**: 18,179 barcodes, 36,601 genes, 133,109 peaks. However, all 15,457 DOGMA cells in the author metadata are JAK2 `Not_detected`, so this sample gives no genotype → RNA/ATAC link.
7. **Perturb-multiome guide capture contains 36,327 barcodes with no ARC cell.** They have no RNA/ATAC counts and are kept only as guide rows. 1,547 ARC cells have no guide barcode.
8. **GoT-ChA ADT matches all ASAP metadata cells except Pt-10.** Its CITE file covers 198 of 9,496 cells.

## 5. Not done in this session (and why)

| Item | Reason |
|---|---|
| Discovery of new mutation-edit datasets, and the content of `NEW_DATASET_DOWNLOAD_PLAN.md` | blocked: earlier attempts at this research were stopped by Anthropic's safeguards, and they were not attempted again or worked around. `MUTATION_EDIT_DATASET_DISCOVERY.csv` lists only the existing datasets |
| Checking the Perturb-multiome / GSE288996 technology in the publications; the GATA1 guide→edit table from the supplement | the same literature-research category; left as `unknown` / pending |
| `TRAINING_VIEW_PLAN.md` | not produced here; an earlier response in this area was withheld by a safety classifier |

## 6. Next steps

1. Archive: the tar + zstd archive without `raw/` is being built on TACC (job 3788762). It will then be downloaded to the F: drive and its sha256 checked (`TACC_EXECUTION_REPORT.md`).
2. Your decisions:
   - Perturb-multiome / GSE288996 technology (from the papers).
   - GATA1 supplementary guide table.
   - Symbol→Ensembl annotation release (Ursu, Superb-seq).
   - ATAC harmonization options (bin size / reference atlas).
   - v1.1 schema additions (`cell_filter`, `allele_events`; `LINK_VALIDATION_REPORT.md` §4).
3. Optional: move the conda env from `$WORK` to `$SCRATCH` (file-count limit), as discussed.
