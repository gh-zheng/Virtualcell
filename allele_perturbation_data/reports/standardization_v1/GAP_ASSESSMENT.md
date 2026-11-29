# Gap assessment before v1 standardization (2026-11-28)

Evidence: the live local tree, `metadata/manifest_*.tsv`, `metadata/download_provenance.tsv`, the TACC `verify`
output pasted on 2026-11-28, `audits/`, and direct inspection of source files. Nothing was re-downloaded.

## Data present

| Item | Local `D:\...\allele_perturbation_data` | Stampede3 `/scratch/10119/ghzheng/Virtualcell/allele_perturbation_data` |
|---|---|---|
| processed + metadata files | 200 / 20.3 GB, sha256 verified | same 200 (76 cross-checked identical to local) |
| ATAC fragments (66 files) | not present | present; 1 truncated at GEO source (Perturb-multiome rep2) |
| PEP-seq QC h5ad (13.3 GB) | obs only (remote read) | present, submitter MD5 OK |
| free space | 248 GB on D: | `$SCRATCH` no quota (purged when unaccessed); `$WORK` 679 / 1,024 GB used |

## Gaps found and how v1 handles them

| # | Gap | Handling in v1 |
|---|---|---|
| 1 | No common format: h5ad, 10x h5, MatrixMarket in two orientations, dense TSV, CSV | per-dataset converters to one schema (`schema_v1.json`) |
| 2 | PEP-seq raw `X` stored as float32 | checked integer-valued per block; stored int32 (values unchanged) |
| 3 | PEP-seq dense 10 GB guide matrix | streamed in 20k-row blocks to sparse `guides.h5ad` |
| 4 | PEP-seq guide names in 3 schemes | deterministic alias rule (`_gN` ↔ `-k`, N = k+1); one-to-one; empirical argmax check per guide stored |
| 5 | PEP-seq genome build not stated | **resolved**: all 1,533 designed REF bases equal GRCh38 → `verified` |
| 6 | Ursu symbols only; Superb-seq mixed IDs | source keys kept; Ensembl mapping `not_attempted` in v1 (needs a chosen annotation release) |
| 7 | Per-replicate / per-sample peak sets | native peaks per replicate in each `.h5mu`; harmonized ATAC deferred to a separate view |
| 8 | Perturb-multiome rep2 fragments truncated | fragments not used in v1; rep2 ARC peak counts used; quarantine recorded in `dataset.yaml` |
| 9 | Perturb-multiome "NT" mixes non-targeting and AAVS1 cutting guides | separate control types `non_targeting_guide` / `safe_harbor_targeting_guide` |
| 10 | Perturb-multiome KO vs CRISPRi not stated in GEO | `intervention_type = unknown`; **needs confirmation from the paper** |
| 11 | GATA1 guide → edit map not on GEO | GATA1 conversion waits for the supplement table (mapping file lists steps) |
| 12 | GSE288996 has no per-cell guide calls | to be converted as unlabeled paired RNA+ATAC |
| 13 | Superb-seq guide labels likely derived from T7 detection | `guide_inferred`, flagged non-independent (planned converter) |
| 14 | GoT-ChA has no peak matrix and no RNA counts | fragment-backed representation + genotype table; build unverified (planned) |
| 15 | Authors' subsets differ from raw populations (Ursu cap at 1,000/variant; PEP-seq QC/analysis sets; Perturb-multiome annotated subset) | all raw cells kept; subsets are flags (`qc_pass`, `src_*`) |

## Not done in this session

- **Discovery of additional mutation-edit datasets** (spec §8): blocked. Earlier research agents for this were stopped by Anthropic's safeguards, so `MUTATION_EDIT_DATASET_DISCOVERY.csv`, `NEW_DATASETS_SHORTLIST.md` and `EXCLUDED_OR_DUPLICATE_DATASETS.csv` were not produced.
- **`TRAINING_VIEW_PLAN.md` and the final modeling-suitability summary**: not produced here for the same reason.
