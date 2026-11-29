# Full standardization report — v1 (2026-11-28)

## 1. Bottom line

- **Converters exist for all seven source datasets** (14 standardized dataset outputs) and all validate in local tests: 8/8 synthetic tests plus real-data conversions (full for the small datasets, subsets for PEP-seq, Ursu and Perturb-multiome).
- **No full conversion has run on Stampede3 yet.** The code is not on TACC: there is one unpushed local commit, the remaining work is uncommitted at your request, and login needs interactive MFA. No full-run success is claimed. `TACC_EXECUTION_REPORT.md` gives the exact commands.
- Raw downloads are untouched (`raw/` is read-only to all converters). Canonical matrices are raw integer counts in sparse CSR. Every output is checked against its source.

## 2. Status per dataset

| Source | Standardized dataset_id(s) | Converter | Local test | Stampede3 full run |
|---|---|---|---|---|
| PEP-seq GSE349414 (+GSE349416) | pepseq_gse349414 | `convert_pepseq.py` | validated, subset 30k / 60k cells | pending |
| Ursu GSE161824 | ursu2022_kras, ursu2022_tp53 | `convert_ursu.py` | validated, subsets 3k cells each | pending |
| Perturb-multiome GSE274113 | perturb_multiome_gse274113 | `convert_perturb_multiome.py` | validated, rep9 (+rep12) | pending |
| GATA1 study GSE215253 | gata1_be, hbf_be, cd33, mouse_transplant | `convert_gata1_gse215253.py` | validated, **full** | pending |
| Superb-seq GSE314191 | superbseq_remod10k, _remod500, _benchreps | `convert_superbseq_gse314191.py` | validated, **full** | pending |
| GSE288996 | crispr_multiome_gse288996 | `convert_crispr_multiome_gse288996.py` | validated, **full** | pending |
| GoT-ChA GSE203251 | gotcha_patients, gotcha_celllines | `convert_gotcha_gse203251.py` | validated, **full** | pending |

Numbers: `VALIDATION_SUMMARY.md`, `DATASET_INVENTORY.csv`, `ALLELE_LABEL_AUDIT.csv`.

## 3. How the requirements are met

| Requirement | Implementation |
|---|---|
| Raw counts only as canonical X | every block checked integer and nonnegative before writing (int32); author-normalized matrices are not used as X |
| Sparse + streaming | PEP-seq X and dense guide matrix streamed in 20k-row blocks; Ursu MatrixMarket streamed (row order verified); Superb-seq dense TSV streamed line by line; 10x files per replicate |
| Complete validation | per matrix: shape, nnz, total, row/column-sum sha256, dtype, integer/nonnegative, reopen; joins and label coverage in `validation.json` |
| Designed vs measured | no per-cell exact alleles exist; designed alleles labelled `design_only`; Superb-seq `site_detected`; GoT-ChA genotypes `observational` in `cell_genotypes.parquet` |
| Original guide calls, UMIs, confidence | PEP-seq: Cell Ranger call string + UMI + matrix UMI + called-UMI fraction + tie-aware max flag; GATA1/HbF: heuristic top-guide fraction stored as confidence with thresholds in `dataset.yaml`; ambiguous assignments kept |
| NT vs AAVS1 | separate `non_targeting_guide` / `safe_harbor_targeting_guide` |
| Author-filtered vs raw | all raw cells kept; author subsets flagged |
| Endogenous edit vs ORF | separate `intervention_type` / `evidence_level` (Ursu = `orf_overexpression` / `construct_variant`) |
| Replicate-specific ATAC | native peak sets per replicate/sample; no shared space invented; plan in `ATAC_FEATURE_HARMONIZATION_PLAN.md` |
| Identifier checks | unique `dataset|sample|barcode` cell IDs (asserted), unique feature IDs, sample IDs from source; cross-file joins counted |
| No fabricated labels | GSE288996 has no per-cell assignment → none created; GATA1 intended edits not invented; GoT-ChA coordinates not derived from protein names |

## 4. New findings this round

1. **PEP-seq guide calls are internally consistent.** For 100 % of calls, the guide-count matrix UMI equals the Cell Ranger UMI at the mapped column, so the alias map is exact. The earlier "10 guides" flag was a sampling artifact; low-agreement guides are 1-UMI calls tied with background guides. About 25 % of single-guide calls rest on a single UMI, which is recorded so downstream views can filter on it.
2. **HbF base-editing guides carry author-intended edits in their feature names.** That gives 91 designs = 92 SNV components, including 35 compound designs, plus 33 `no_edit` guides and 10 non-targeting guides. All component REF bases match GRCh38 chr11, and every spacer lies within 10 bp of its edit.
3. **GATA1's 10 non-GATA1 guides are the authors' non-targeting set** (identified by the same spacers in the HbF files).
4. **Two more GEO-source files are truncated** (Superb-seq; listed in `VALIDATION_SUMMARY.md` §4) in addition to Perturb-multiome rep2 fragments. They are quarantined, and intact alternative tables are used.
5. **GSE288996** has 60 library guides (K562 52, iPSC 8 with a different file layout) and no per-cell labels.
6. **GoT-ChA ADT** matches all ASAP metadata cells except Pt-10, whose CITE file covers 198 of 9,496 cells.

## 5. Not done in this session (and why)

| Item | Reason |
|---|---|
| Discovery of new mutation-edit datasets; `NEW_DATASET_DOWNLOAD_PLAN.md` content | blocked: earlier attempts at this research were stopped by Anthropic's safeguards; not attempted or worked around. `MUTATION_EDIT_DATASET_DISCOVERY.csv` lists the existing datasets only |
| Verifying Perturb-multiome technology from the publication; GATA1 guide→edit table from the supplement | same literature-research category; left as `unknown` / pending |
| `TRAINING_VIEW_PLAN.md` | not produced here; an earlier response in this area was withheld by a safety classifier |
| Full Stampede3 conversions | code not pushed (your approval needed) and interactive MFA |

## 6. Next steps

1. You approve: commit everything (single commit after all converters, as you asked) and push.
2. On Stampede3: `git pull`, then `setup_env.sh`, then `preflight.sh`, then `submit_all.sh TG-BIO250244` (see `TACC_EXECUTION_REPORT.md`).
3. Send back the validation loop output; I replace the local-test numbers with full-run numbers via `build_reports.py`.
4. Your decisions:
   - Perturb-multiome technology (from the paper).
   - GATA1 supplementary guide table.
   - Symbol→Ensembl annotation release (Ursu, Superb-seq).
   - ATAC harmonization options (bin size / reference atlas).
5. Archive: rsync to `$WORK`, then stream to your hard drive.
