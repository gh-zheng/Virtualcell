# Runbook — v1 standardization on Stampede3

All commands run from the repo checkout on Stampede3:
`cd $SCRATCH/Virtualcell/allele_perturbation_data`.
Code reaches TACC only through git (`git pull --ff-only`); never commit on TACC.

## 0. One time: update code and create the Python environment (login node, light)

```bash
cd $SCRATCH/Virtualcell && git pull --ff-only origin main && cd allele_perturbation_data
bash scripts/standardize/tacc/setup_env.sh          # creates $WORK/envs/allele_audit
```

## 1. Preflight (login node, seconds)

```bash
bash scripts/standardize/tacc/preflight.sh          # git state, env, 267 inputs, scratch/work, queues; must end "0 failure(s)"
```

## 2. Submit everything (tests first; each dataset job starts only if tests pass)

```bash
bash scripts/standardize/tacc/submit_all.sh TG-BIO250244
squeue -u $USER
```
Datasets: ursu, perturb_multiome, pepseq, gata1, superbseq, crispr_multiome, gotcha. To run a subset, list the
names after the allocation. Single job: `sbatch -A TG-BIO250244 scripts/standardize/tacc/convert.sbatch <dataset>`.
Logs: `metadata/slurm/std_v1_std_<dataset>_<jobid>.log`. Each job re-runs the tests (8/8) and exits non-zero
if validation fails. The Superb-seq job extracts `raw/Superbseq/GSE314191_RAW.tar` into
`processed/Superbseq_extracted/` (raw/ untouched).

## 3. Check results

```bash
for d in standardized/v1/*/; do python3 -c "import json,sys; v=json.load(open('$d/validation.json')); print('$d', v['status'], v['errors'][:3])"; done
du -sh standardized/v1/*
grep -h "Maximum resident\|Elapsed (wall" metadata/slurm/std_v1_*.log
```
Every dataset must show `validated` with an empty error list.

## 4. Durable copy (after validation)

```bash
mkdir -p $WORK/allele_perturbation_data/standardized
rsync -a --info=progress2 standardized/v1 $WORK/allele_perturbation_data/standardized/
```

## 5. Bring small reports back to the local repo (run locally in Git Bash; one MFA prompt)

```bash
cd /d/Stephen_lab/virtualcell/allele_perturbation_data && mkdir -p reports/standardization_v1/pilot_results
ssh ghzheng@stampede3.tacc.utexas.edu 'cd $SCRATCH/Virtualcell/allele_perturbation_data/standardized/v1 && tar -cf - */validation.json */dataset.yaml' | tar -C reports/standardization_v1/pilot_results -xf -
```

## Re-running and restart

- Re-running a job overwrites outputs atomically (`*.tmp` → final name). A killed job leaves only `*.tmp` files, which the next run replaces.
- Inputs are opened read-only; `raw/` is never written.
- Local smoke tests on subsets:
  - `--max-rows N` for Ursu and PEP-seq
  - `--replicates rep9` for Perturb-multiome

## Files

| Path | Purpose |
|---|---|
| `scripts/standardize/schema_v1.json` | machine-checkable schema |
| `scripts/standardize/common.py` | IDs, schema validation, streaming writer, invariants, provenance |
| `scripts/standardize/convert_*.py` | converters: ursu, perturb_multiome, pepseq, gata1_gse215253, superbseq_gse314191, crispr_multiome_gse288996, gotcha_gse203251 |
| `scripts/standardize/build_reports.py` | DATASET_INVENTORY / ALLELE_LABEL_AUDIT / discovery CSV from validation.json files |
| `scripts/standardize/fetch_ref_bases_grch38.py` | GRCh38 REF-base check for PEP-seq designed alleles (output committed in `metadata/reference/`) |
| `scripts/standardize/mappings/source_mapping_*.yaml` | source → schema mapping for all seven datasets |
| `scripts/standardize/tests/run_tests.py` | synthetic-fixture tests |
| `scripts/standardize/tacc/{setup_env.sh,preflight.sh,convert.sbatch,submit_all.sh}` | Stampede3 environment, checks, jobs |
| `reports/standardization_v1/*.md` | schema, gap assessment, validation summary, storage plan, this runbook |
