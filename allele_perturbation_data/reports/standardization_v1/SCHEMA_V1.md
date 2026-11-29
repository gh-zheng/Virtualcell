# Schema v1.0.0 — canonical raw-count standardization

Machine-readable definition: [`scripts/standardize/schema_v1.json`](../../scripts/standardize/schema_v1.json). Every
relational table is validated against it by `common.validate_table()` before it is written. The converters
fail closed: an invalid table aborts the run.

## 1. Output layout (per dataset)

```text
standardized/v1/<dataset_id>/
  rna.h5ad                    RNA-only (or convenience RNA copy for multiome datasets)
  multiome/<sample>.h5mu      genuinely paired same-cell RNA + ATAC only (mod['rna'], mod['atac'])
  guides.h5ad                 guide-capture UMI counts (separate modality; never mixed with genes)
  cells.parquet               one row per cell_id
  interventions.parquet       one row per guide / pegRNA / ORF construct / control
  variants.parquet            one row per defined nucleotide allele (may be empty by design)
  cell_interventions.parquet  0..N rows per cell (assignment evidence)
  cell_genotypes.parquet      ONLY measured per-cell genetic calls (absent when none exist)
  features_rna.parquet / features_atac.parquet
  controls.parquet            control groups at experiment/context level (no cell-to-cell pairing)
  <sidecars>.parquet          dataset-specific source tables (e.g. PEP-seq alias map, cassette fidelity)
  dataset.yaml                provenance, source files + sha256, transformations, build claims, anomalies, environment
  validation.json             machine-readable invariant results; status = validated | failed
```

`raw/` is never modified. Every output is written to `<file>.tmp` and atomically renamed, so a re-run
overwrites cleanly and a crash never leaves a half-written file under the final name.

## 2. Matrix invariants

| Rule | Implementation |
|---|---|
| `X` = raw counts, CSR, cells × features | 10x CSC is transposed; MatrixMarket cells × genes is streamed row-wise |
| integer dtype, nonnegative | every source block is checked (`to_count_block`); any fractional or negative value aborts; stored as int32 |
| values unchanged | source-stream vs reopened-file comparison of shape, nnz, total sum, and sha256 of all row sums and all column sums |
| no derived matrices as `X` | author-normalized matrices (PEP-seq QC `X`, Ursu processed) are not used; they are listed in `dataset.yaml` as non-canonical |
| `obs_names == cell_id`, `var_names == feature_id`, both unique | checked on reopen |
| unmeasured features are missing, not zero | native feature lists per dataset; ATAC peaks per replicate/sample; no global intersection at ingestion |

## 3. Identifiers

| ID | Rule |
|---|---|
| `cell_id` | `<dataset_id>\|<sample_or_library>\|<source_barcode>`, with `\|` → `%7C` and `%` → `%25` inside components; uniqueness asserted |
| `intervention_id` | `<dataset_id>:<kind>:<source_key>` (e.g. `pepseq_gse349414:pegRNA:<guide_var name>`, `ursu2022_kras:orf:G12D`) |
| `variant_id` | `<dataset_id>:var:<chrom>:<pos>:<ref>:<alt>` |
| `cross_dataset_variant_key` | `<build>:<chrom>:<pos>:<ref>:<alt>`, **only** when `genome_build_confidence = verified` (REF base checked) |
| `feature_id` | RNA: source Ensembl ID if provided, else source symbol (duplicates suffixed `#k`); ATAC: `<sample>:<source peak>` |

## 4. Independent label axes (controlled vocabularies)

| Axis | Values | Meaning |
|---|---|---|
| `intervention_type` | prime_editing, base_editing, cas9_nuclease, crispri, crispra, orf_overexpression, control, none, unknown | what was done |
| `target_granularity` | gene, locus, designed_nucleotide, measured_nucleotide, protein_variant, observed_genotype, none | resolution of the intended target |
| `evidence_level` | design_only, guide_detected, site_detected, exact_allele_measured, construct_variant, observational_genotype, unknown | what the data actually show |
| `causal_design` | experimental_edit, experimental_expression, experimental_knockdown, observational, unknown | causal structure |
| `genome_build_confidence` | verified, stated_by_source, inferred, unknown | trust in coordinates |
| `assignment_evidence` | guide_detected, guide_inferred, experimental_group, orf_barcode_detected, site_edit_detected, unknown | how a cell got its label |
| `control_type` | non_targeting_guide, safe_harbor_targeting_guide, wt_orf, synonymous_orf, position_matched_synonymous_edit, no_guide_detected, untreated, unedited_same_sample, vehicle, mock, none | control semantics |
| `count_unit` | UMI, read, estimated, fragments, reads, binary_original, unknown | matrix value meaning |
| `assay_coverage` | whole_transcriptome, targeted_probe_panel, peaks_native, antibody_panel, unknown | feature coverage |

Rules applied:
- Guide calls and cassette fidelity never populate `cell_genotypes`.
- ORF variants never get nucleotide alleles.
- Gene-level guides are never `designed_nucleotide`.
- Observational genotypes are `causal_design = observational`.

## 5. Null semantics

| Value | Meaning |
|---|---|
| null | not provided or not measured. Never zero, WT, or "no perturbation" |
| `unknown` (enum) | the field applies but evidence does not determine it (e.g. Perturb-multiome KO vs CRISPRi) |
| missing feature | gene or peak absent from that dataset's native list = unmeasured |
| `assignment_state = unknown` | cell exists but its perturbation was not assigned by the source (and not re-called in v1) |
| `qc_pass = null` | source provides no QC decision for that cell |

## 6. Tables (column lists)

See `schema_v1.json` for types, nullability and enums. Extra dataset-specific columns are allowed only with
the `src_` prefix, which holds verbatim or near-verbatim source fields.

| Table | Primary key | Key columns |
|---|---|---|
| cells | cell_id | source_cell_id, dataset_id, sample/library/lane/replicate/batch/donor, cell_line, cell_type(+source), timepoint, treatment, dose, has_rna/atac/adt, qc_pass/qc_reason, assignment_state, n_interventions, source_file |
| interventions | intervention_id | source label, the four axes, target gene, guide/pegRNA IDs, spacer, intended_variant_id, protein_change, construct_id, is_control, control_type, protocol, publication |
| variants | variant_id | species, build + confidence, chrom, pos_1based, ref, alt, variant_type, reference_validation, cross_dataset_variant_key, evidence_of_design, evidence_level |
| cell_interventions | (cell_id, intervention_id) | assignment_method, assignment_evidence, evidence_level, confidence, guide_umi, is_primary, is_ambiguous, raw_label |
| cell_genotypes | (cell_id, variant_id) | genotype_call, ref/alt/total reads, zygosity, dosage, call_confidence, assay, is_endogenous, is_edited, evidence_source, missingness_reason |
| features_rna | feature_id | source ID, symbol, Ensembl (versioned / stable), id_mapping_status, assay_coverage, source_order |
| features_atac | feature_id | feature_space_id, chrom, start, end, coordinate_convention, build + confidence, source_order |
| controls | control_group_id | control_type, control interventions, context keys, eligible scope, matching variables, n_cells, notes, confounders |
