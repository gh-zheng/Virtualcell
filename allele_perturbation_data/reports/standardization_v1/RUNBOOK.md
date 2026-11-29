# Runbook — v1 standardization on Stampede3

All commands run from the repo checkout on Stampede3:
`cd $SCRATCH/Virtualcell/allele_perturbation_data`.
Code reaches TACC only through git (`git pull --ff-only`); never commit on TACC.

## 0. One time: update code and create the Python environment (login node, light)

```bash
cd $SCRATCH/Virtualcell && git pull --ff-only origin main && cd allele_perturbation_data
bash scripts/standardize/tacc/setup_env.sh          # creates $WORK/envs/allele_audit
```

## 1. Tests on a compute node (1–2 min)

```bash
sbatch -A TG-BIO250244 -p skx-dev -t 00:20:00 scripts/standardize/tacc/convert.sbatch tests
```
The log `metadata/slurm/std_v1_std_v1_<jobid>.log` must end with `6/6 passed`.

## 2. Pilot conversions (one job per source; they can run at the same time)

```bash
sbatch -A TG-BIO250244 scripts/standardize/tacc/convert.sbatch ursu
sbatch -A TG-BIO250244 scripts/standardize/tacc/convert.sbatch perturb_multiome
sbatch -A TG-BIO250244 scripts/standardize/tacc/convert.sbatch pepseq
squeue -u $USER
```
Each job runs the tests first, then the converter, and exits non-zero if validation fails.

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
| `scripts/standardize/convert_{ursu,perturb_multiome,pepseq}.py` | pilot converters |
| `scripts/standardize/fetch_ref_bases_grch38.py` | GRCh38 REF-base check for PEP-seq designed alleles (output committed in `metadata/reference/`) |
| `scripts/standardize/mappings/source_mapping_*.yaml` | source → schema mapping for all seven datasets |
| `scripts/standardize/tests/run_tests.py` | synthetic-fixture tests |
| `scripts/standardize/tacc/{setup_env.sh,convert.sbatch}` | Stampede3 environment + jobs |
| `reports/standardization_v1/*.md` | schema, gap assessment, validation summary, storage plan, this runbook |
