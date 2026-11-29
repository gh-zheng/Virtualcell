# New dataset download plan

## Status: discovery not performed in this session

Searching the literature and repositories for **additional** mutation-edit single-cell datasets was requested,
but the research steps for this kind of search were stopped by Anthropic's safeguards several times earlier in
this conversation. Following that guidance, no search was attempted and nothing was worked around. **No new
dataset has been identified, verified or downloaded.** `MUTATION_EDIT_DATASET_DISCOVERY.csv` therefore lists
only the datasets already in the collection, as deduplication anchors.

How to proceed: run the discovery in a separate session, or with a model and setting where this research is
permitted. Then add qualified entries to the download infrastructure below.

## Download infrastructure ready for new entries

| Step | Tool |
|---|---|
| metadata and size discovery | GEO SOFT + `filelist.txt` per accession (see `metadata/geo/`) |
| add files | append rows `dataset<TAB>url<TAB>dest<TAB>expected_bytes` to a new manifest |
| download on TACC | `bash scripts/download_manifest.sh <manifest> . '<filter>'` inside a Slurm job (`scripts/tacc_download_all.sh` pattern): resumable, size-checked, per-file lock, sha256 provenance |
| integrity | `scripts/verify_checksums.sh`, `gzip -t`, submitter MD5 when published |
| deduplication | check accession/SuperSeries/SubSeries relations, sample GSMs, file sizes and hashes against `metadata/download_provenance.tsv` and `metadata/tacc_provenance.tsv` |
| standardization | add a converter following `scripts/standardize/convert_*.py` and a `source_mapping_*.yaml`; validate against `schema_v1.json` |

## Acceptance criteria to apply to any future candidate (from the spec)

- Tier A, B and C (exact measured allele, designed allele with guide capture, or site-only) are ranked ahead of ORF and KO data; KO/CRISPRi/CRISPRa and observational eQTL data are excluded from mutation-edit totals.
- Report guides, designed variants, measured alleles, ORF variants and KO conditions as separate totals.
- Prefer processed raw-count matrices plus allele/guide annotations over FASTQ/BAM.
