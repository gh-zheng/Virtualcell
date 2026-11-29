# TACC execution report — v1 standardization

## Status (2026-11-28)

**No standardization job has run on Stampede3 yet.** Two things block it:

1. **Code is not on TACC.** The converters exist only in the local working tree, plus local commit `32904ee` (the pilots), which is unpushed. Per your instruction, nothing more is committed until all converters are done, and nothing is pushed without your approval. Stampede3 receives code only via `git pull`.
2. **Interactive login.** Stampede3 requires a password + TACC token, so the agent cannot log in; every remote command below is for you to run.

No full-conversion success is claimed anywhere. Results so far are local tests (subsets for the pilots; full
local runs for the small datasets), listed in `VALIDATION_SUMMARY.md`.

## What was checked before planning (from your 2026-11-28 session output)

| Resource | Value |
|---|---|
| Allocation | TG-BIO250244, 4,201 SU available (13 SU used by downloads) |
| `$SCRATCH` (`/scratch/10119/ghzheng`) | 155 GB used, no quota, filesystem 2.6 PB free; purged when files go unaccessed |
| `$WORK` | 679.4 / 1,024 GB used (~344 GB free) |
| Inputs | 267/267 files complete; sha256 consistent; 76 cross-checked with local copies (0 differ); PEP-seq MD5s OK; 1 truncated GEO-source fragment file (Perturb-multiome rep2) |
| Compute nodes | outbound internet confirmed (c454-011); `skx` nodes (48 cores, 192 GB) |

`scripts/standardize/tacc/preflight.sh` re-checks all of this, plus the git state and Python env, right before submission.

## Jobs prepared

`scripts/standardize/tacc/submit_all.sh <alloc>` submits a 20-minute `skx-dev` test job, then one `skx` job per dataset with `--dependency=afterok:<tests>`:

| Job | Converter | Time limit | Expected peak RAM | Expected output |
|---|---|---|---|---|
| tests | `tests/run_tests.py` (8 tests) | 0:20 | < 2 GB | log only |
| ursu | `convert_ursu.py` | 2:00 | < 15 GB | ~3 GB |
| perturb_multiome | `convert_perturb_multiome.py` | 2:00 | < 15 GB | ~7.5 GB |
| pepseq | `convert_pepseq.py` | 4:00 | ≤ ~25 GB | ~17 GB |
| gata1 | `convert_gata1_gse215253.py` (4 experiments) | 2:00 | < 10 GB | ~2 GB |
| superbseq | `convert_superbseq_gse314191.py` (3 experiments; extracts the tar to `processed/`) | 3:00 | < 10 GB | ~1 GB |
| crispr_multiome | `convert_crispr_multiome_gse288996.py` | 2:00 | < 15 GB | ~3 GB |
| gotcha | `convert_gotcha_gse203251.py` | 2:00 | < 5 GB | < 0.2 GB |

Estimated total: about 35 GB of output and under 20 node-hours of limits; actual use is likely 3–5 SU.

## Commands for you, in order

**Locally** (after you approve committing and pushing):
```bash
cd /d/Stephen_lab/virtualcell && git add -A allele_perturbation_data/scripts allele_perturbation_data/reports/standardization_v1 && git commit -m "..." && git push origin main
```

**On Stampede3** (`ssh ghzheng@stampede3.tacc.utexas.edu`):
```bash
cd $SCRATCH/Virtualcell && git pull --ff-only origin main && cd allele_perturbation_data
bash scripts/standardize/tacc/setup_env.sh                      # once (~10 min)
bash scripts/standardize/tacc/preflight.sh                      # must end with "0 failure(s)"
bash scripts/standardize/tacc/submit_all.sh TG-BIO250244
squeue -u $USER
```

**After the jobs finish:**
```bash
for d in standardized/v1/*/; do python3 -c "import json; v=json.load(open('$d/validation.json')); print('$d', v['status'], v['errors'][:3])"; done
grep -h "Maximum resident\|Elapsed (wall" metadata/slurm/std_v1_std_*.log
du -sh standardized/v1/*
```
Every dataset must report `validated` with no errors before it counts as done.

**Archive** (you plan to keep the final copy on your own hard drive):
```bash
rsync -a standardized/v1 $WORK/allele_perturbation_data/standardized/   # durable TACC copy
```
Then, locally (Git Bash has no rsync; one MFA prompt), stream the outputs to the archive drive:
```bash
ssh ghzheng@stampede3.tacc.utexas.edu 'cd $SCRATCH/Virtualcell/allele_perturbation_data && tar -cf - standardized/v1' | tar -xf - -C /path/to/archive/drive/
```
Re-verify on the drive by reopening a few files, or by comparing the `validation.json` `written` stats with a
local run of `h5ad_matrix_stats`.

## What to send back

The output of the validation loop and `du -sh`, and any `failed` validation.json. I will then fill in the full
numbers in `VALIDATION_SUMMARY.md` and `DATASET_INVENTORY.csv`.
