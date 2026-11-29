# ATAC feature harmonization plan (derived view `atac_reference_v1`)

Status: plan only; nothing harmonized yet. The v1 canonical outputs keep **native** peaks per replicate/sample.
This plan defines a **separate, derived** feature space and never overwrites the native matrices.

## 1. What exists (verified)

| Dataset | Native ATAC features | Count matrix on GEO | Fragments | Build |
|---|---|---|---|---|
| Perturb-multiome (GSE274113) | 14 replicate-specific peak sets, 93,574–158,290 peaks | yes (ARC h5, per replicate) | 14 files on TACC (45.4 GB); **rep2 truncated at GEO source** | GRCh38 (stated) |
| CRISPR+RNA+ATAC (GSE288996) | 5 sample-specific peak sets, 181,710–275,985 peaks | yes (combined MTX) | 5 files on TACC (12.5 GB) | GRCh38 (inferred from contigs) |
| GoT-ChA (GSE203251) | none | **no** | 33 files on TACC (39.8 GB) | unknown |

Peak boundaries differ between replicates even for the same region (e.g. rep9 `chr1:9788-10685` vs rep12
`chr1:9796-10696`). Unmeasured regions must stay missing, so a naive union with zero fill is not allowed.

## 2. Options

| Option | Construction | Exact? | Pros | Cons |
|---|---|---|---|---|
| A. Fixed genome bins (e.g. 5 kb, optionally 500 bp) | re-count fragments per cell per bin | exact (from fragments) | trivially shared across datasets and builds of the same assembly; no peak calling | large feature count (5 kb ≈ 620k bins); less regulatory resolution |
| B. Consensus peak set across these datasets | merge native peaks (union of overlapping intervals → fixed-width summit windows), then re-count fragments | exact (from fragments) | tuned to these cell types | depends on the included samples; must be re-derived when data are added |
| C. External reference regulatory atlas (e.g. ENCODE cCREs, GRCh38) | re-count fragments in reference regions | exact (from fragments) | stable, versioned, shared with other projects | needs a chosen, versioned reference download |
| D. Remap native aggregate peak counts by overlap | assign each native peak's counts to overlapping reference features | **approximate** (can double-count or split) | no fragments needed | only allowed as a labelled `approximate` view; excluded from exact-feature training |

Recommendation for your decision: use **A (5 kb bins) as the first exact view** because it has no external
dependencies, plus **C** once a reference atlas version is chosen. Avoid D except as a quick check.

## 3. Rules

1. Count from fragments only (exact). Record the counting rule in the dataset config: fragment = 1 count per overlapping feature vs cut-site counting.
2. **Rep2 of Perturb-multiome is quarantined**: its fragment file is truncated at the source. Exclude it from fragment-based views (its native ARC peak counts remain in v1), or count only after obtaining an intact copy.
3. **GoT-ChA requires build verification first.** For example, check that fragment coordinates fall within GRCh38 chromosome lengths and that GRCh38-specific contigs/positions are present. Until then, exclude it from cross-dataset views.
4. Cells: only barcodes present in each dataset's `cells.parquet`; barcode transforms recorded (fragments use `BC-1`; cell IDs use `dataset|sample|BC-1`).
5. Output: `feature_spaces/atac_reference_v1/<dataset_id>/<sample>.h5ad` (int32 CSR, raw counts), plus `features.parquet` with `feature_space_id = atac_reference_v1:bins5kb:GRCh38`. Never written into `standardized/v1/`.
6. Validation per sample:
   - total binned fragments per cell vs ARC `nCount_atac` (Perturb-multiome); expect high correlation, not equality, because counting rules differ
   - fraction of fragments falling in bins = 1 for whole-genome bins
   - reproducibility of totals across reruns
   - gzip and tabix integrity of every fragment file before use

## 4. Compute (Stampede3)

- Streaming one fragment file at a time, sorted by chromosome: memory scales with cells × bins on one chromosome; < 20 GB for these samples.
- About 100 GB of fragments read once; estimated 2–4 node-hours on `skx` with one job per dataset.
- Output size estimate: 5 kb bins, about 10–30 k nonzero bins per cell → roughly 3–6 GB for all cells.

## 5. Open decisions

1. Bin size(s): 5 kb only, or also 500 bp.
2. Reference atlas and version for option C.
3. Counting rule: fragments or Tn5 cut sites.
4. Whether to attempt an intact rep2 copy (contact GEO/authors) or leave rep2 excluded.
