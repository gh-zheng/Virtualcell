# Validation summary — v1 pilots

Status 2026-11-28: converters for the three pilot sources are implemented and **validated on real-data
subsets locally**. Full conversions are to be run on Stampede3 (see `RUNBOOK.md`). Their `validation.json`
results are not yet available, so this file reports subset results only.

## 1. Automated tests (synthetic fixtures, no real data)

`python -I scripts/standardize/tests/run_tests.py` → **6/6 passed**:

| Test | What it proves |
|---|---|
| cell-id encoding | reserved characters are encoded; duplicates are detected |
| schema validation | bad enum, unprefixed extra column, duplicate PK and missing column are all caught |
| count guards | fractional or negative values are refused |
| streaming writer round trip | values identical after write/reopen incl. empty rows; stat mismatch detected; no `.tmp` left |
| Ursu end to end | WT / synonymous / substitution / multi-substitution / multiple / unassigned handled; duplicate symbols suffixed; variants empty |
| Ursu unsorted input | refused (fail closed), no partial output |

## 2. Real-data subset pilots (local)

| Check | Ursu KRAS (first 3,000 cells) | Perturb-multiome (rep9 + rep12) | PEP-seq (first 60,000 cells) |
|---|---|---|---|
| status | validated | validated | validated |
| matrix shape / nnz | 3,000 × 24,491 / 11,446,801 | rep9 RNA 7,106 × 36,601 (32.3 M), ATAC 7,106 × 125,131 (88.8 M); rep12 RNA 6,595 × 36,601 (29.3 M), ATAC 6,595 × 124,316 (90.5 M) | RNA 60,000 × 18,132 (381.1 M); guides 60,000 × 2,164 (193,998) |
| total counts | 65,164,679 | (per replicate, in validation.json) | RNA 1,826,883,530; guides 6,558,293 |
| dtype / integer / nonnegative | int32 / yes / yes | int32 / yes / yes | int32 / yes / yes |
| source-stream vs written (shape, nnz, sum, row/col-sum sha256) | identical | identical (both modalities) | identical (RNA and guides) |
| independent re-read of source | identical to a fresh pandas parse of the MatrixMarket | identical to the source 10x h5 (RNA and ATAC) | first 5,000 rows identical (RNA X and dense guide_counts) |
| cell / label joins | 3,000/3,000 cells have a variants2cell row; 1,130 in author subset | 13,506/13,506 annotated cells found in ARC; 195 ARC cells unannotated; 13,611 of 21,252 guide barcodes in ARC; 0 assigned cells missing guide UMI | 2,164/2,164 obs guide names mapped; 21,640/21,640 gDNA rows mapped; 44,993 QC cells, 38,647 analysis-set cells in scope |
| assignment states | single 1,222 / multiple 57 / none 1,721 | single 13,506 / unknown 195 | single 31,540 / multiple 12,116 / none 16,344 |
| ambiguous rows kept | 115 (57 multi-ORF cells) | 0 | 31,034 (multi-guide cells) |
| controls | WT ORF 11 cells; synonymous ORF 241 | per replicate: NT and AAVS1 groups separated | 488 position-matched synonymous groups + no-guide per library |
| alleles | none (protein variants only) | none (gene-level) | 1,533 designed, all REF-verified on GRCh38; **0 measured per cell** |
| runtime / peak RSS | 10 s / 1.3 GB | 46 s / 4.7 GB | 109 s / 8.7 GB |

## 3. Assay coverage, builds and pairing

| Dataset | Coverage | Build | Pairing |
|---|---|---|---|
| PEP-seq | targeted probe panel (18,132 genes) | GRCh38 **verified** (REF bases) | RNA only |
| Ursu | whole transcriptome (symbols) | unknown | RNA only |
| Perturb-multiome | whole transcriptome + native peaks per replicate | GRCh38 stated by source | RNA+ATAC same cell (same ARC barcode); 0 RNA-only / ATAC-only |

## 4. Source issues carried into dataset.yaml

- Perturb-multiome rep2 fragment file is truncated at the GEO source. Fragment re-counting is quarantined; the ARC peak counts are used.
- Perturb-multiome intervention type (nuclease vs CRISPRi) isn't stated in GEO, so it's recorded as `unknown`.
- PEP-seq: obs guide labels differ in class/gene from the feature reference for some alleles. Cell Ranger calls disagree with the guide-UMI argmax for about 2.6–5.8 % of single-guide cells.
- Ursu: the authors' processed subset caps each variant at 1,000 cells. The canonical data keep all raw cells.

## 5. To fill in after the Stampede3 runs

For each pilot: final `status`, full shapes/nnz/sums, runtime and peak RSS from `metadata/slurm/std_v1_*.log`,
and output sizes. Expected full shapes:

| Dataset | Cells | Features |
|---|---|---|
| Ursu KRAS | 150,044 | 24,491 |
| Ursu TP53 | 162,314 | 24,868 |
| Perturb-multiome | 152,715 ARC cells | 36,601 genes + per-replicate peaks |
| PEP-seq | 1,200,369 | 18,132 genes; 2,164 guides |
