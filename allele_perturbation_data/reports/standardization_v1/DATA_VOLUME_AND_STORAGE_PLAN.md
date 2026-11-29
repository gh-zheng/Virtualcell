# Data volume and storage plan — v1

## Live storage (checked 2026-11-28)

| Location | State |
|---|---|
| Local D: | 248 GB free; raw processed set 20.3 GB |
| Stampede3 `$SCRATCH` (`/scratch/10119/ghzheng`) | 155 GB used, no quota; **purged when files go unaccessed** — job I/O only |
| Stampede3 `$WORK` | 679.4 / 1,024 GB used (~344 GB free) — durable copy of validated outputs |
| Stampede3 `$HOME` | 10.9 / 14 GB — do not use for data |

## Expected v1 output sizes

Extrapolated linearly from the validated subset runs (gzip-compressed HDF5, zstd Parquet):

| Dataset | Subset measured | Full-size estimate | Main files |
|---|---|---|---|
| Ursu KRAS | 27.9 MB / 3,000 cells | ~1.4 GB | rna.h5ad |
| Ursu TP53 | - | ~1.5 GB | rna.h5ad |
| Perturb-multiome | rep9 h5mu 272 MB / 7,106 cells; rna.h5ad 141 MB / 13,701 cells | ~5.9 GB h5mu + ~1.6 GB rna.h5ad + ~0.1 GB tables | multiome/*.h5mu, rna.h5ad, guides.h5ad |
| PEP-seq | 843 MB / 60,000 cells | ~17 GB | rna.h5ad (~16.5 GB), guides.h5ad (~0.25 GB), tables (~0.1 GB) |
| **Pilot total** | | **~27 GB** | |

The remaining four datasets are likely under 10 GB combined, since their sources are small. GoT-ChA ATAC
stays fragment-backed and is not duplicated.

## Where things go

| Step | Path |
|---|---|
| conversion jobs write to | `$SCRATCH/Virtualcell/allele_perturbation_data/standardized/v1/` |
| validated outputs copied to | `$WORK/allele_perturbation_data/standardized/v1/` (rsync, see RUNBOOK) |
| raw inputs | unchanged, `$SCRATCH/.../raw/` (also re-fetchable with the manifests) |
| local copy | not required; small reports (`validation.json`, `dataset.yaml`) copied back to `reports/standardization_v1/pilot_results/` |

## Compute (Stampede3 `skx`, 1 node, 192 GB)

| Job | Estimate | Basis |
|---|---|---|
| tests | < 1 min | local run |
| ursu (KRAS + TP53) | 15–30 min | 1.1 billion MatrixMarket lines parsed in 20 M-line chunks |
| perturb_multiome | 10–20 min | ~45 s per replicate locally (incl. gzip) |
| pepseq | 40–60 min, ≤ ~20 GB RSS | 60 k cells in 90 s locally; streaming keeps memory bounded |

SU cost is small: 3 jobs × ≤ 1 node-hour each.

## Transfers

None needed for inputs: all 267 source files are already on Stampede3, verified.
