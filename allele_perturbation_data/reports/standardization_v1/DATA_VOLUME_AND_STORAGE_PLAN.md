# Data volume and storage plan — v1

## Live storage

| Location | State |
|---|---|
| Local D: | 248 GB free; processed raw set 20.3 GB (checked 2026-11-28) |
| Stampede3 `$SCRATCH` (`/scratch/10119/ghzheng`) | `raw/` 123 GB + `standardized/v1` 26 GB; the file system is 87 % full (checked 2026-12-03); no quota, but **files are purged when left unaccessed**. Use it for job I/O only |
| Stampede3 `$WORK` | 679.4 / 1,024 GB used, about 344 GB free (checked 2026-11-28) |
| Stampede3 `$HOME` | 10.9 / 14 GB; do not use it for data |
| F: drive (your hard drive) | final archive destination; not mounted yet |

## Actual v1 output sizes (Stampede3 final run, code `627fb5f`, 2026-12-02)

Outputs are gzip-compressed HDF5 and zstd Parquet. Earlier estimates, extrapolated from subsets, are in brackets.

| Dataset | Actual | [Estimate] |
|---|---|---|
| PEP-seq | 12 GB | [~17 GB] |
| Perturb-multiome | 5.8 GB | [~7.6 GB] |
| GATA1 BE / HbF / CD33 / mouse transplant | 3.1 GB / 197 MB / 99 MB / 38 MB | – |
| Ursu KRAS / TP53 | 1.2 GB / 1.2 GB | [~1.4 / ~1.5 GB] |
| GSE288996 | 1.4 GB | – |
| Superb-seq benchreps / remod10k / remod500 | 416 MB / 141 MB / 17 MB | – |
| GoT-ChA patients / cell lines | 366 MB (now including the Pt-02 DOGMA RNA + ATAC) / 1.5 MB | – |
| **Total** | **26 GB** | [~27 GB pilots + < 10 GB rest] |

GoT-ChA ATAC outside Pt-02 stays fragment-backed and is not duplicated.

Raw inputs by source on `$SCRATCH`, mostly already gzip-compressed:

| Source | Size |
|---|---|
| PerturbMultiome | 47 GB |
| GoT_ChA | 38 GB |
| PEPseq | 20 GB |
| CAT_ATAC (GSE288996) | 14 GB |
| Ursu | 3.3 GB |
| Jorge_GATA1 | 2.1 GB |
| Superbseq | 0.4 GB |
| **Total** | **123 GB** |

## Where things go

| Step | Path |
|---|---|
| conversion jobs write to | `$SCRATCH/Virtualcell/allele_perturbation_data/standardized/v1/` |
| link check and summary tables | `$SCRATCH/std_v1_reports/reports/standardization_v1/`, copied back to `reports/standardization_v1/` |
| archive (built on TACC) | `$SCRATCH/archive/allele_perturbation_std_v1_627fb5f.tar.zst` + `.sha256`, without `raw/` (job 3788762) |
| final archive | F: drive: download the archive, then check its sha256 there and the per-file `SHA256SUMS.txt` |
| raw inputs | unchanged in `$SCRATCH/.../raw/`; not archived, because they can be downloaded again with the manifests |
| local copy | not required |

## Compute (Stampede3 `skx`, 1 node, 192 GB): actual

| Job | Actual | [Estimate] |
|---|---|---|
| tests | 4 min | [< 1 min] |
| ursu (KRAS + TP53) | 14 min, 5.1 GB RSS | [15–30 min] |
| perturb_multiome | 22 min, 9.7 GB RSS | [10–20 min] |
| pepseq | 36 min, 9.5 GB RSS | [40–60 min, ≤ ~20 GB] |
| gata1 / superbseq / crispr_multiome / gotcha | 12 / 12 / 8 / 6 min | – |
| link check | 2 min | – |

All jobs together took about 2 node-hours. Details: `TACC_EXECUTION_REPORT.md`.

## Transfers

No transfers are needed for inputs: all 271 source files are already on Stampede3. The only planned transfer is
the archive download to F:.
