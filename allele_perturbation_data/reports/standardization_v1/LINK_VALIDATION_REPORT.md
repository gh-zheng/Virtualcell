# End-to-end relationship validation — v1

Chain checked: **DNA Ref/Alt → intervention → cell assignment → cell → raw RNA/ATAC counts → control groups**
(plus observed genotypes → cells). Script: `scripts/standardize/validate_links.py`, read-only. Machine-readable
results: `LINK_VALIDATION.csv` and `LINK_VALIDATION.json`. No responses were computed and no genotypes or
modalities were inferred.

**Scope.** These are local test outputs: full conversions for 10 datasets; subsets for PEP-seq (30,000 cells),
Ursu (3,000 cells each) and Perturb-multiome (rep9). The Stampede3 full conversions have **not** run (GitHub
`main` still lacks the converters), so nothing was interrupted. Rerun the script on
`$SCRATCH/.../standardized/v1` after the full runs.

## 1. Integrity: 0 broken links in all 14 outputs

Checked in every dataset with 0 failures:
- `intended_variant_id` → variant/allele event
- `cell_interventions.intervention_id` → interventions
- `cell_interventions.cell_id` → cells
- control intervention references
- `cell_genotypes` → cells and loci
- every cell with `has_rna = true` → present in an RNA matrix

## 2. Which links exist per dataset

| Dataset | Ref/Alt (L1) | Allele → intervention (L2) | Assignment → cell (L3–L4) | RNA counts (L5) | ATAC counts (L5) | Controls retrievable (L6) | Exact Ref/Alt + RNA retrievable? |
|---|---|---|---|---|---|---|---|
| PEP-seq | 1,533 SNVs, GRCh38 verified, `design_only` | 2,164 pegRNAs → 1,533 alleles | guide_detected (Cell Ranger) | yes | no (not measured) | 488 synonymous groups (via interventions); no-guide groups via cell filter | **designed** Ref/Alt + RNA: yes. Measured allele: no |
| HbF (GSE215253) | 92 SNV components / 91 designs (35 compound), chr11 GRCh38 verified, `design_only` | 91 designs → variants / allele events | guide_detected (heuristic) | yes | no | 10 non-targeting guides (962 cells) | **designed** Ref/Alt + RNA: yes. Measured allele: no |
| GATA1 BE | none (intended edits not on GEO) | – | guide_detected (heuristic), 514 locus guides | yes | no | 10 non-targeting (2,116 cells) | no; locus only, pending supplement |
| Superb-seq ×3 | none (site only) | – | guide_inferred / experimental_group + per-site T7 UMI | yes | no | no-guide / parental via cell filter | no; edit site, not sequence |
| Ursu KRAS / TP53 | none (protein labels) | – | orf_barcode_detected | yes | no | WT + synonymous ORFs | no; protein variant only |
| Perturb-multiome | none (gene level) | – | guide_detected (author) | yes | yes (same cell, native peaks) | NT and AAVS1 separately | no; gene-level perturbation |
| GSE288996 | none | – | **none per cell** | yes | yes (same cell, native peaks) | vehicle only | no; no per-cell labels |
| GoT-ChA patients / cell lines | locus labels only (no coordinates by rule) | – (observational) | observed genotype per cell (`cell_genotypes`) | no RNA | **fragments only** (no matrix) | WT cells within patient / known lines | no; observed genotype, locus not coordinate-resolved, ATAC not tabulated |
| CD33 / mouse transplant | none | – | none (no guides) | yes | no | – | not applicable |

**Retrieval round trips** (real reads from the output files):
- PEP-seq allele `chr14:20470092:A>C`: 60 cells in the subset, 791,630 RNA counts, all integers.
- HbF compound design `5254954A_G_5254956A_G`: 432 cells, 3,419,940 RNA counts, all integers.

Allele coverage with unambiguous primary assignments:

| Dataset | Designs with ≥1 RNA cell | Designs with ≥20 cells | Median cells/design |
|---|---|---|---|
| HbF (full) | 71 of 91 | 71 | 117 |
| PEP-seq (30k-cell subset) | 1,021 of 1,533 | 65 | 6 |

Full-data PEP-seq expectation from the earlier audit: a median of 314 single-guide analysis cells per allele.

## 3. Answers

| Question | Answer from the v1 data |
|---|---|
| Can exact Ref/Alt be retrieved? | Yes, as **designed** alleles for PEP-seq (1,533) and HbF (92 components). Both are GRCh38-verified and keyed `GRCh38:chr:pos:ref:alt`. No dataset provides per-cell **measured** alleles. |
| Ref/Alt → cells → raw RNA? | Yes for PEP-seq and HbF, through guide assignment. Assignment evidence (UMIs, fractions, heuristic confidence) travels with each row. |
| Ref/Alt → cells → raw ATAC? | **No dataset.** The ATAC-bearing datasets (Perturb-multiome, GSE288996) have no alleles. GoT-ChA has genotypes but ATAC only as fragments and no coordinates. |
| Intended vs observed evidence preserved? | Yes: `variants.evidence_level = design_only`; GoT-ChA calls in `cell_genotypes` as observational; Superb-seq `site_detected`; no guide call is in a genotype table. |
| Appropriate controls? | Yes, each recorded with its type: synonymous edits (PEP-seq), non-targeting guides (HbF/GATA1/Perturb-multiome), AAVS1 kept separate, WT/synonymous ORFs (Ursu), no-guide/parental samples, within-patient WT (observational). |

## 4. Genuinely missing fields or relationships (schema left unchanged)

None of these prevents accurate representation, so `schema_v1.json` is unchanged. Proposed for v1.1:

| # | Gap | Effect | Proposed fix (v1.1) |
|---|---|---|---|
| 1 | `controls` has no machine-readable cell selector for controls without an intervention (no-guide, parental, within-patient WT); only free-text `context_keys` | control cells are retrievable, but only via `cells.assignment_state` / `sample_id` by convention (e.g. Superb-seq `control_cells_assigned = 0` through interventions) | add `cell_filter` (structured, e.g. JSON of column = value) to `controls` |
| 2 | Compound designed edits live in sidecar `allele_events.parquet`, not defined in `schema_v1.json`; `intended_variant_id` can point to either table | joins work (0 broken) but the event table is not schema-validated | add an `allele_events` table (`allele_event_id`, `component_variant_ids`, `n_components`, `evidence_level`) to the schema |
| 3 | GoT-ChA ATAC exists only as fragments; observed loci have no coordinates (by rule) | genotype → ATAC counts cannot be queried from v1 matrices | derived fragment-counted view (`ATAC_FEATURE_HARMONIZATION_PLAN.md`) + locus coordinates after build verification |
| 4 | GATA1 intended edits absent | guide → Ref/Alt link missing for 514 guides | add from the paper supplement when available |
| 5 | GSE288996 per-cell guide labels absent | no assignment link | only recoverable from raw guide reads |

No broken references or mis-represented evidence levels were found.
