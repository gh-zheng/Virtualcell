# TACC execution report — v1 standardization

## Status (2026-12-03)

**All v1 conversions ran in full on Stampede3 and validated, after the review fixes.**
- 14 standardized datasets, 2,331,927 cells, 26 GB, in `$SCRATCH/Virtualcell/allele_perturbation_data/standardized/v1/`.
- Every `validation.json` reports `validated`, `subset_mode = false`, 0 errors and `code_commit = 627fb5f`.
- The end-to-end link check found 0 broken links.

Detailed numbers are in `VALIDATION_SUMMARY.md` and `LINK_VALIDATION_REPORT.md`; a short overview is in
`RUN_RESULTS_627fb5f.md`.

Code: commit `627fb5f` on `main` ("Close standardization review gaps before archiving"). The TACC checkout stayed
clean (no local changes), so `git pull` keeps working.

## Final run (2026-12-02, code `627fb5f`)

Jobs were submitted with `scripts/standardize/tacc/submit_all.sh TG-BIO250244`:
- a 20-minute `skx-dev` test job;
- one `skx` job per dataset, each with `--dependency=afterok:<tests>`;
- the link check and report build (`links.sbatch`), with `afterok` on all dataset jobs.

| Job | Job ID | Result | Elapsed | Converter peak RSS | Output |
|---|---|---|---|---|---|
| tests (8 synthetic tests) | 3783282 | completed | 3 min 48 s | < 0.2 GB | log only |
| ursu (KRAS + TP53) | 3783283 | completed | 14 min 2 s | 5.1 GB | 2.4 GB |
| perturb_multiome | 3783284 | completed | 21 min 58 s | 9.7 GB | 5.8 GB |
| pepseq | 3783285 | completed | 36 min 22 s | 9.5 GB | 12 GB |
| gata1 (4 experiments) | 3783286 | completed | 12 min 26 s | 7.1 GB | 3.4 GB |
| superbseq (3 experiments) | 3783287 | completed | 12 min 28 s | 6.9 GB | 0.6 GB |
| crispr_multiome | 3783288 | completed | 7 min 31 s | 7.7 GB | 1.4 GB |
| gotcha (2 datasets) | 3783289 | completed | 6 min 12 s | 5.4 GB | 368 MB |
| link check + reports | 3783290 | completed | 2 min 0 s | small | 6 report files |

All jobs exited `0:0`. Together they took about 2 node-hours. Every node had 192 GB, and the largest converter
used under 10 GB. Logs are in `metadata/slurm/std_v1_std_<job>_<jobid>.log`.

The first full run (2026-12-01, code `2f277e8`, jobs 3771080–3771087, 3782956 and 3782957) also validated. The
final run replaced all of its outputs. Matrix statistics are identical, except for the data added in `627fb5f`
(see `VALIDATION_SUMMARY.md` §2).

## Problems met and fixed

| Problem | Cause | Fix |
|---|---|---|
| `Batch job submission failed: Job dependency problem` | TACC's `sbatch` filter prints its banner on stdout even with `--parsable`, so the banner was read as the job ID | `submit_all.sh` keeps only the numeric job ID (`2f277e8`) |
| `SETVARS_CALL: unbound variable` at `conda activate` | TACC's Intel oneAPI conda activation hooks use unset variables, which `set -u` rejects | strict mode is relaxed only around activation in `convert.sbatch` and `setup_env.sh` (`2f277e8`) |
| perturb_multiome job 3771082: `bin/python: Input/output error` (exit 126) | a transient `/work2` read error on that node; the other six jobs used the same env | env checked readable, job resubmitted (3782956), validated |
| GSE288996 author calls are `.rds` files | the converter needs `pyreadr` | `pyreadr 0.5.9` and `narwhals` installed into `allele_audit` with `--no-deps`; `pip check` is clean; `environment.yml` updated |

## Environment

The conda env is at `$WORK/envs/allele_audit` (`/work2/10119/ghzheng/stampede3/envs/allele_audit`). It was
created by `scripts/standardize/tacc/setup_env.sh`. Your existing PVC and H100 environments were not touched.
Moving the env to `$SCRATCH` (to stay under the file-count limit on `$WORK`) waits for your decision, as agreed.

## Resources

| Resource | Value |
|---|---|
| Allocation | TG-BIO250244, 4,201 SU available before the first run (2026-11-28) |
| `$SCRATCH` (`/scratch/10119/ghzheng`) | `raw/` 123 GB + `standardized/v1` 26 GB; the file system is 87 % full (2026-12-03); no quota, but **files are purged when left unaccessed** |
| `$WORK` | 679.4 / 1,024 GB used (2026-11-28) |
| Inputs | 271 manifest files. The 267 original files were checked complete with consistent sha256 on 2026-11-28. The 4 files added for `627fb5f` (the Pt-02 DOGMA triplet and the GSE288996 author calls) have a recorded sha256. 1 GEO-source fragment file is truncated (Perturb-multiome rep2) |

## Archive (in progress)

`$SCRATCH` is purged, so the validated outputs are being packed into one archive, without `raw/`:
- Job 3788762 (`$SCRATCH/archive_job/archive.sbatch`) writes `$SCRATCH/archive/allele_perturbation_std_v1_627fb5f.tar.zst` (tar + zstd) and a `.sha256` file next to it.
- Contents: `standardized/v1`, the final TACC report tables, `RUN_RESULTS_627fb5f.md`, `metadata/` (manifests, provenance, reference, Slurm logs), `reports/`, `scripts/`, `audits/`, `environment.yml`, `GIT_COMMIT.txt`, a README, and `SHA256SUMS.txt` listing every file.
- The job checks the archive's zstd integrity and that its file count matches the list.
- `raw/` is left out. It can be downloaded again with `scripts/download_manifest.sh` and `metadata/manifest_*.tsv`.

The archive will be downloaded to the F: drive over the shared SSH connection, and its sha256 checked there.
