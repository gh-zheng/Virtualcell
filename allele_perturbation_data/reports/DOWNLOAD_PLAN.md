# Download plan — allele_perturbation_data

Scope: only GEO accessions whose existence, public status and file lists were checked directly against
NCBI GEO (series SOFT records and `filelist.txt`, 2026-11-27/28). CRAFTseq, scSNV-seq, OSCAR, the NeurIPS multiome
data and newly discovered datasets have **not** been verified (the research steps for them were stopped by
safeguards). They are not covered by this plan.

Integrity: GEO publishes no checksums for supplementary files. A file counts as complete only when its byte
size matches GEO `filelist.txt` or the HTTP `Content-Length` header. A sha256 is recorded at download time
in `metadata/download_provenance.tsv`. PEP-seq h5ad files also have submitter MD5s
(`GSE349414_update_metadata.xlsx`, copied to `metadata/expected_md5.tsv`).

Tools: `scripts/download_manifest.sh` reads a manifest and is resumable (`curl -C -`), retries, uses `--fail`, and
records provenance once per file. `scripts/verify_checksums.sh` re-verifies the recorded sha256 values;
`scripts/merge_provenance.sh` merges the provenance files from parallel jobs.

Storage at planning time: local `D:` had 266 GB free (800 GB volume); `C:` had 39 GB. TACC was not reachable
non-interactively: LS6, Vista and Stampede3 all require a password plus a TACC token.

## Local (processed matrices + metadata) — manifest `metadata/manifest_local.tsv`, 200 files, 20.2 GB

| Dataset | Accession | Files | Compressed size | What | Excluded on purpose |
|---|---|---|---|---|---|
| PEP-seq | GSE349414 | 39 | 7.56 GB | raw-count h5ad (1,200,369 cells, all called cells, MD5 known), feature reference, 36 per-sample guide-call CSVs, update metadata | `RAW.tar` (6.2 GB): per-lane h5 files duplicate the h5ad. QC-filtered h5ad (13.3 GB): its obs table was read remotely over HTTP instead (`scripts/fetch_remote_h5ad_obs.py`) |
| PEP-seq gDNA | GSE349416 | 1 | 5 MB | pegRNA cassette integrity counts | – |
| Ursu KRAS/TP53 | GSE161824 | 18 | 3.51 GB | raw-count MTX, variant→cell tables, processed cell/gene metadata (PCs), README | processed (normalized) MTX files (1.57 GB, derivable from raw); `RAW.tar` (4.9 GB) |
| GATA1 base editing | GSE215253 | 40 | 2.19 GB | 30 GATA1 Perturb-BE-seq h5 files (GEX + guide capture), HbF ×8, CD33 ×2, mouse transplant | `RAW.tar` (44 MB) = bulk RNA-seq salmon `.sf`, not single-cell |
| Superb-seq | GSE314191 | 2 | 0.41 GB | SuperSeries `RAW.tar`: cell×gene, cell×T7-allele, edit summaries | GSE284207 (SubSeries; every file in it is also in GSE314191) |
| Perturb-multiome | GSE274113 | 45 | 4.03 GB | 14 ARC h5 files (GEX + Peaks), 14 GEX + guide h5 files, annotated metadata, peak annotations | ATAC fragments (45.4 GB) → TACC |
| CAT-ATAC | GSE288996 | 27 | 2.44 GB | RNA/GEX matrices, barcodes, features, guide lists, one ATAC matrix (to test duplication) | other ATAC matrices if identical to RNA; fragments (12.5 GB) → TACC |
| GoT-ChA | GSE203251 | 27 | 0.10 GB | per-cell genotype + QC metadata (patients, cell-line mixing), CITE matrices | fragments (39.8 GB) → TACC |

Download method: four parallel `download_manifest.sh` jobs on disjoint dataset filters, each with its own
`PROV_FILE`, merged afterwards.

## TACC (large ATAC fragments, optional h5ad) — manifest `metadata/manifest_tacc.tsv`, 67 files, 111 GB

| Dataset | Files | Size | Needed for | Priority |
|---|---|---|---|---|
| Perturb-multiome fragments + tabix | 28 | 45.4 GB | re-calling peaks, ATAC-level perturbation effects at fragment resolution | 1 (the only ATAC + perturbation-label data in scope) |
| CAT-ATAC fragments | 5 | 12.5 GB | same, K562/iPSC | 2 |
| GoT-ChA fragments | 33 | 39.8 GB | genotype-stratified accessibility from fragments (per-cell genotypes are already in the local metadata) | 3 |
| PEP-seq QC-filtered h5ad | 1 | 13.3 GB | only if author-normalized X/PCA are needed; raw counts + obs already local | optional |

Destination: Stampede3 (`ghzheng@stampede3.tacc.utexas.edu`), with the data placed next to a clone of
https://github.com/gh-zheng/Virtualcell under `$SCRATCH/Virtualcell/allele_perturbation_data/`.
`scripts/tacc_download_all.sh` (`check`, `submit <alloc>`, `status`, `verify`) downloads the full combined
manifest `metadata/manifest_tacc_all.tsv` (267 files, ~131 GB) as one Slurm job per dataset group (default
partition `skx`). `scripts/TACC_TRANSFER_AND_DOWNLOAD.sh push` can instead stream the local downloads. Run
everything after an interactive MFA login, and run large transfers as batch jobs rather than on login nodes.
Scratch is purged, so keep scripts and metadata in git (`.gitignore` excludes `raw/` and `processed/`).

Not planned: SRA FASTQ/BAM. No dataset in scope needs raw reads to recover a genotype that the processed
files lack, with two possible exceptions:
- Calling per-cell edit outcomes for the GATA1 or PEP-seq screens would need targeted genomic amplicon reads.
  GEO does not list any such reads for these series, and the PEP-seq 10x Flex probe chemistry cannot read the
  edited base.
- GoT-ChA raw genotyping reads are already summarized per cell in the metadata.

## Processing requirements

| Dataset | RAM (observed / expected) | Where |
|---|---|---|
| PEP-seq raw h5ad (1.2M cells × 18k genes) | streamed in 50k-row chunks, ~2–3 GB for the cis analysis | local OK; a full in-memory load would need roughly 30+ GB, so use TACC for whole-matrix work |
| Ursu MTX (554M nonzeros) | streamed in 20M-line chunks | local |
| GATA1 h5 (~250k cells across files) | < 4 GB per file | local |
| Perturb-multiome ARC h5 | < 2 GB per file | local; fragment-level work on TACC |
