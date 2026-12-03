# End-to-end relationship validation — v1

The check follows this chain: **DNA Ref/Alt → intervention → cell assignment → cell → raw RNA/ATAC counts →
control groups**, plus observed genotypes → cells. The script is `scripts/standardize/validate_links.py`, and it
only reads data. Machine-readable results are in `LINK_VALIDATION.csv`, `LINK_VALIDATION.json` and
`LINK_VALIDATION_SUMMARY.json`. No responses were computed, and no genotypes or modalities were inferred.

**Scope.** The check covered the full Stampede3 outputs of all 14 datasets (2,331,927 cells), with no subsets.
- Run: job 3783290 on 2026-12-02 (`skx`, 2 min, code `627fb5f`).
- Dependency: `afterok` on every conversion job.
- Input: `$SCRATCH/Virtualcell/allele_perturbation_data/standardized/v1`.
- Outputs: written to `$SCRATCH/std_v1_reports/reports/standardization_v1/` and copied here.
- Log: `metadata/slurm/std_v1_std_links_3783290.log`.

The script exits non-zero if any dataset is missing, failing or subset. Summary:
`{"datasets": 14, "missing_expected": [], "failing": [], "broken_links_total": 0}`.

## 1. Integrity: 0 broken links in all 14 full outputs

Each of these checks passed in every dataset, with 0 failures:
- `intended_variant_id` → variant / allele event, and every compound event's components → variants (HbF: 82 components)
- `cell_interventions.intervention_id` → interventions
- `cell_interventions.cell_id` → cells
- control intervention references
- `cell_genotypes` → cells and loci
- every cell with `has_rna = true` or `has_atac = true` → present in a matrix, or explained by fragments
- every matrix row → a cell
- guide-matrix rows that are not cells are counted separately (Perturb-multiome 36,327 guide-only barcodes)

Fragment-backed ATAC: GoT-ChA patients have 134,970 cells in 31 fragment files, and cell lines have 16,797 cells
in 2 files. **All 33 files carry a recorded sha256.** The cell → fragment-file lookup itself was not tested,
because the fragments stay on TACC.

## 2. Which links exist per dataset

| Dataset | Ref/Alt (L1) | Allele → intervention (L2) | Assignment → cell (L3–L4) | RNA counts (L5) | ATAC counts (L5) | Controls retrievable (L6) | Exact Ref/Alt + RNA retrievable? |
|---|---|---|---|---|---|---|---|
| PEP-seq | 1,533 SNVs, GRCh38 verified, `design_only` | 2,164 pegRNAs → 1,533 alleles | guide_detected (Cell Ranger), 1,258,578 rows | yes | no (not measured) | 488 synonymous groups (180,870 cells) via interventions; 36 no-guide groups via cell selector | **designed** Ref/Alt + RNA: yes. Measured allele: no |
| HbF (GSE215253) | 92 SNV components / 91 designs (35 compound), chr11 GRCh38 verified, `design_only` | 91 designs → variants / allele events | guide_detected (heuristic), 38,048 rows | yes | no | 10 non-targeting guides (962 cells) | **designed** Ref/Alt + RNA: yes. Measured allele: no |
| GATA1 BE | none (intended edits not on GEO) | – | guide_detected (heuristic), 514 locus guides, 172,047 rows | yes | no | 10 non-targeting (2,116 cells) | no; locus only, pending supplement |
| Superb-seq ×3 | none (site only) | – | sample-inferred guide; per row `site_detected` (on-target T7 UMI) or `unknown` | yes | no | no-guide / untreated groups via cell selector (3 per dataset) | no; edit site, not sequence |
| Ursu KRAS / TP53 | none (protein labels) | – | orf_barcode_detected | yes | no | WT + synonymous ORFs (19,786 / 12,136 cells) | no; protein variant only |
| Perturb-multiome | none (gene level) | – | guide_detected (author), 137,604 rows | yes (152,715 cells) | yes (same 152,715 cells, native peaks) | NT and AAVS1 separately, 28 groups (11,447 cells) | no; gene-level perturbation |
| GSE288996 | none | – | **guide_detected, K562 author calls**: 33,241 cells, 43,349 rows; iPSC none | yes | yes (same cells, native peaks) | non-targeting guides (3,581 cells) via interventions; vehicle via cell selector | no; gene-level perturbation |
| GoT-ChA patients | locus labels only (no coordinates, by rule) | – (observational) | observed genotype per cell (`cell_genotypes`, 150,427 rows) | Pt-02 DOGMA only (18,179 cells) | Pt-02 DOGMA matrix (18,179 cells); other libraries fragments only | WT cells within patient: **not resolvable** (see §4) | no. The only RNA/ATAC sample (Pt-02) has JAK2 `Not_detected` for all its metadata cells |
| GoT-ChA cell lines | locus labels only | – (observational) | observed genotype per cell (83,985 rows) | no RNA | fragments only | known-genotype lines: **not resolvable** | no |
| CD33 / mouse transplant | none | – | none (no guides) | yes | no | – | not applicable |

**Retrieval round trips** (real reads from the output files):
- PEP-seq allele `chr12:55990903:T>C`: 2,199 cells, 30,395,251 RNA counts, all integers.
- HbF compound design `5254954A_G_5254956A_G`: 432 cells, 3,419,940 RNA counts, all integers.

Allele coverage with unambiguous primary assignments (control interventions excluded):

| Dataset | Non-control designs | Designs with ≥1 RNA cell | Designs with ≥20 cells | Median cells/design |
|---|---|---|---|---|
| PEP-seq | 1,045 (1,533 alleles minus 488 synonymous controls) | 1,045 | 1,042 | 426 |
| HbF | 91 | 71 | 71 | 117 |

The earlier audit expected a median of 314 single-guide *analysis-set* cells per PEP-seq allele. The figure of
426 counts all unambiguous primary assignments, before author QC.

## 3. Answers

| Question | Answer from the v1 data |
|---|---|
| Can exact Ref/Alt be retrieved? | Yes, as **designed** alleles for PEP-seq (1,533) and HbF (92 components). Both are GRCh38-verified and keyed `GRCh38:chr:pos:ref:alt`. No dataset provides per-cell **measured** alleles. |
| Ref/Alt → cells → raw RNA? | Yes for PEP-seq and HbF, through guide assignment. Assignment evidence (UMIs, fractions, heuristic confidence) travels with each row. |
| Ref/Alt → cells → raw ATAC? | **No dataset.** The ATAC-bearing perturbation datasets (Perturb-multiome, GSE288996) are gene-level and have no alleles. GoT-ChA has genotypes, but its one RNA + ATAC matrix sample (Pt-02 DOGMA) has no detected JAK2 genotype, and its loci have no coordinates. |
| Intended vs observed evidence preserved? | Yes. `variants.evidence_level = design_only`; GoT-ChA calls are in `cell_genotypes` as observational; Superb-seq is `site_detected` only where the on-target T7 UMI is present, otherwise `unknown`; no guide call is in a genotype table. |
| Appropriate controls? | Yes, each recorded with its type: synonymous edits (PEP-seq); non-targeting guides (HbF, GATA1, Perturb-multiome, GSE288996); AAVS1 kept separate; WT/synonymous ORFs (Ursu); no-guide, untreated and vehicle groups; within-patient WT (observational). 569 control groups resolve to cells; the 2 GoT-ChA observational groups do not (§4). |

## 4. Genuinely missing fields or relationships (schema left unchanged)

None of these prevents accurate representation, so `schema_v1.json` is unchanged. They are proposed for v1.1:

| # | Gap | Effect | Proposed fix (v1.1) |
|---|---|---|---|
| 1 | Controls without an intervention (no-guide, untreated, vehicle) have their selector only as a `col=value` string in `context_keys` | the validator resolves them (PEP-seq 36, Superb-seq 3×3, GSE288996 1), but only by convention | add a structured `cell_filter` field to `controls` |
| 2 | GoT-ChA observational control groups (`WT_cells_within_patient`, `known_genotype_lines`) are defined by genotype per patient or cell line, so no simple column selector exists | reported as L6 unresolved; WT cells can still be found through `cell_genotypes` | a genotype-based selector in `cell_filter` |
| 3 | Compound designed edits live in the sidecar `allele_events.parquet`, which `schema_v1.json` does not define; `intended_variant_id` can point to either table | joins work (0 broken, 82 components checked), but the event table is not schema-validated | add an `allele_events` table to the schema |
| 4 | GoT-ChA ATAC outside Pt-02 exists only as fragments; observed loci have no coordinates (by rule) | genotype → ATAC counts cannot be queried from v1 matrices | a derived fragment-counted view (`ATAC_FEATURE_HARMONIZATION_PLAN.md`), plus locus coordinates after build verification |
| 5 | GATA1 intended edits are absent | the guide → Ref/Alt link is missing for 514 guides | add them from the paper supplement when available |

GSE288996 per-cell guide labels (gap 5 in the previous version) were recovered from the authors' GitHub calls.
No broken references or misrepresented evidence levels were found.
