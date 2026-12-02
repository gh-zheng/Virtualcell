"""Build DATASET_INVENTORY.csv, ALLELE_LABEL_AUDIT.csv and MUTATION_EDIT_DATASET_DISCOVERY.csv (existing datasets).

Inputs: one or more standardized output roots (each holding <dataset_id>/validation.json). Re-run after the
Stampede3 full conversions to replace local-test numbers with full-run numbers:
  python -I scripts/standardize/build_reports.py <DATA_ROOT> <OUT_ROOT> [<OUT_ROOT2> ...]
Values not verified are written as NA. Source-level facts below come from audits/ and GEO checks.
"""
import json
import sys
from pathlib import Path

import pandas as pd
import yaml

root = Path(sys.argv[1]); outs = [Path(p) for p in sys.argv[2:]]
R = root / "reports/standardization_v1"; R.mkdir(parents=True, exist_ok=True)
NA = "NA"

val, env = {}, {}
for o in outs:
    for v in o.glob("*/validation.json"):
        d = json.loads(v.read_text())
        val[d["dataset_id"]] = d          # later roots override earlier ones
        y = v.parent / "dataset.yaml"
        if y.exists():
            env[d["dataset_id"]] = (yaml.safe_load(y.read_text()) or {}).get("environment", {}) or {}

# source-level facts (verified in audits/ and GEO; full source populations, not test subsets)
SRC = [
    dict(dataset_id="pepseq_gse349414", accession="GSE349414; GSE349416", modalities="RNA (10x Flex probe panel) + guide capture",
         paired_same_cell="no", source_cells=1200369, author_subset="871,203 QC; 749,110 analysis set", rna_features=18132,
         atac_features=NA, count_unit="UMI", genome_build="GRCh38", build_confidence="verified (1,533/1,533 REF bases)",
         intervention_type="prime_editing", target_granularity="designed_nucleotide", cell_level_evidence="guide_detected",
         designed_alleles=1533, designed_variant_components=1533, compound_events=0, measured_alleles=0, protein_variants=0,
         gene_targets="712 design genes", controls="488 position-matched synonymous pegRNAs; no-guide cells",
         source_issues="obs guide labels differ in class/gene for some alleles; 25% of single-guide calls are 1 UMI"),
    dict(dataset_id="ursu2022_kras", accession="GSE161824", modalities="RNA (10x 3')", paired_same_cell="no", source_cells=150044,
         author_subset="90,262 processed (capped 1,000/variant)", rna_features=24491, atac_features=NA, count_unit="UMI",
         genome_build=NA, build_confidence="unknown", intervention_type="orf_overexpression", target_granularity="protein_variant",
         cell_level_evidence="orf_barcode_detected", designed_alleles=0, designed_variant_components=0, compound_events=0,
         measured_alleles=0, protein_variants=97, gene_targets="KRAS", controls="WT ORF; 14 synonymous ORFs",
         source_issues="ORF on top of endogenous gene; small WT group"),
    dict(dataset_id="ursu2022_tp53", accession="GSE161824", modalities="RNA (10x 3')", paired_same_cell="no", source_cells=162314,
         author_subset="85,778 processed (capped 1,000/variant)", rna_features=24868, atac_features=NA, count_unit="UMI",
         genome_build=NA, build_confidence="unknown", intervention_type="orf_overexpression", target_granularity="protein_variant",
         cell_level_evidence="orf_barcode_detected", designed_alleles=0, designed_variant_components=0, compound_events=0,
         measured_alleles=0, protein_variants=98, gene_targets="TP53", controls="WT ORF; 14 synonymous ORFs",
         source_issues="ORF on top of endogenous gene; small WT group"),
    dict(dataset_id="perturb_multiome_gse274113", accession="GSE274113", modalities="RNA + ATAC (10x Multiome) + guide capture",
         paired_same_cell="yes", source_cells=152715, author_subset="137,604 annotated", rna_features=36601,
         atac_features="93,574-158,290 per replicate (native)", count_unit="UMI / ARC peak counts", genome_build="GRCh38",
         build_confidence="stated_by_source", intervention_type="unknown (CROP-seq guides; KO vs CRISPRi unverified)",
         target_granularity="gene", cell_level_evidence="guide_detected", designed_alleles=0, designed_variant_components=0,
         compound_events=0, measured_alleles=0, protein_variants=0, gene_targets="19 TFs",
         controls="NT_1-3 non-targeting; AAVS1_1-3 safe-harbor cutting (author label NT for both)",
         source_issues="rep2 fragments truncated at GEO source; metadata CSV blank rows"),
    dict(dataset_id="gata1_be_gse215253", accession="GSE215253", modalities="RNA + guide capture", paired_same_cell="no",
         source_cells=299638, author_subset=NA, rna_features=36601, atac_features=NA, count_unit="UMI", genome_build="GRCh38",
         build_confidence="stated_by_source", intervention_type="base_editing", target_granularity="locus (GATA1, 514 guides)",
         cell_level_evidence="guide_detected (heuristic)", designed_alleles=NA, designed_variant_components=NA, compound_events=NA,
         measured_alleles=0, protein_variants=0, gene_targets="GATA1", controls="10 non-targeting (author non_targ names in HbF h5)",
         source_issues="guide->edit table not on GEO (paper supplement needed); no per-cell author calls"),
    dict(dataset_id="hbf_be_gse215253", accession="GSE215253", modalities="RNA + guide capture", paired_same_cell="no",
         source_cells=NA, author_subset=NA, rna_features=36601, atac_features=NA, count_unit="UMI", genome_build="GRCh38",
         build_confidence="verified for designs (REF + spacer position, chr11)", intervention_type="base_editing",
         target_granularity="designed_nucleotide (91 guides) / locus (33 no_edit)", cell_level_evidence="guide_detected (heuristic)",
         designed_alleles=91, designed_variant_components=92, compound_events=35, measured_alleles=0, protein_variants=0,
         gene_targets="HBG/beta-globin locus region (chr11:5.254-5.255 Mb)", controls="10 non-targeting (author names)",
         source_issues="no per-cell author calls"),
    dict(dataset_id="cd33_gse215253", accession="GSE215253", modalities="RNA + 1 antibody", paired_same_cell="no", source_cells=NA,
         author_subset=NA, rna_features=36601, atac_features=NA, count_unit="UMI", genome_build="GRCh38", build_confidence="stated_by_source",
         intervention_type="none recorded (no guides)", target_granularity="none", cell_level_evidence="none", designed_alleles=0,
         designed_variant_components=0, compound_events=0, measured_alleles=0, protein_variants=0, gene_targets=NA, controls=NA,
         source_issues="experimental design not described in processed files"),
    dict(dataset_id="mouse_transplant_gse215253", accession="GSE215253", modalities="RNA + 1 antibody", paired_same_cell="no",
         source_cells=7968, author_subset=NA, rna_features=36601, atac_features=NA, count_unit="UMI", genome_build="GRCh38",
         build_confidence="stated_by_source", intervention_type="none recorded (no guides)", target_granularity="none",
         cell_level_evidence="none", designed_alleles=0, designed_variant_components=0, compound_events=0, measured_alleles=0,
         protein_variants=0, gene_targets=NA, controls=NA, source_issues="experimental design not described in processed files"),
    dict(dataset_id="superbseq_remod10k", accession="GSE314191 (contains GSE284207)", modalities="RNA + T7 edit-site UMI",
         paired_same_cell="no", source_cells=9500, author_subset=NA, rna_features=62754, atac_features=NA, count_unit="UMI",
         genome_build="GRCh38", build_confidence="stated_by_source (hg38 site names)", intervention_type="cas9_nuclease",
         target_granularity="locus", cell_level_evidence="site_detected (labels inferred from T7)", designed_alleles=0,
         designed_variant_components=0, compound_events=0, measured_alleles=0, protein_variants=0,
         gene_targets="ARID1A, SMARCA4, CHD3, CHD4", controls="no-guide cells; no_ki sample",
         source_issues="GSM8679748_cellByT7Allele_remod10k truncated at GEO source (quarantined)"),
    dict(dataset_id="superbseq_remod500", accession="GSE314191", modalities="RNA + T7 edit-site UMI", paired_same_cell="no",
         source_cells=583, author_subset=NA, rna_features=62754, atac_features=NA, count_unit="UMI", genome_build="GRCh38",
         build_confidence="stated_by_source", intervention_type="cas9_nuclease", target_granularity="locus",
         cell_level_evidence="site_detected", designed_alleles=0, designed_variant_components=0, compound_events=0,
         measured_alleles=0, protein_variants=0, gene_targets="remodelers (pilot)", controls="no-guide; no_ki",
         source_issues="GSM8679747_cellByGene_remod500_t7cleaned truncated at GEO source (quarantined)"),
    dict(dataset_id="superbseq_benchreps", accession="GSE314191", modalities="RNA + T7 edit-site UMI", paired_same_cell="no",
         source_cells=24714, author_subset=NA, rna_features=62754, atac_features=NA, count_unit="UMI", genome_build="GRCh38",
         build_confidence="stated_by_source", intervention_type="cas9_nuclease", target_granularity="locus",
         cell_level_evidence="site_detected (sample-level guide mapping inferred)", designed_alleles=0, designed_variant_components=0,
         compound_events=0, measured_alleles=0, protein_variants=0, gene_targets="VEGFA site2, HEK293 site4, EMX1, USP9X, CHD3",
         controls="parental-named samples (293t, k562, u2os; inferred)", source_issues="sample->guide mapping inferred from names"),
    dict(dataset_id="crispr_multiome_gse288996", accession="GSE288996", modalities="RNA + ATAC (same barcodes)", paired_same_cell="yes",
         source_cells=61906, author_subset=NA, rna_features=36601, atac_features="181,710-275,985 per sample (native)",
         count_unit="UMI / ARC peak counts", genome_build="GRCh38", build_confidence="inferred (contigs)",
         intervention_type="unknown (not stated in processed files)", target_granularity="gene",
         cell_level_evidence="guide_detected (author calls, K562 only; iPSC none)",
         designed_alleles=0, designed_variant_components=0, compound_events=0, measured_alleles=0, protein_variants=0,
         gene_targets="20 K562 genes; 3 iPSC genes", controls="non-targeting guides (K562 author calls); DMSO vehicle",
         source_issues="per-cell calls only in the authors' GitHub release (14 called barcodes absent from GEO matrices); "
                       "no per-cell guide UMIs; ATAC/GEX matrix uploads duplicated"),
    dict(dataset_id="gotcha_patients_gse203251", accession="GSE203251",
         modalities="ATAC (fragments; Pt-02 DOGMA peak matrix) + RNA (Pt-02 DOGMA) + ADT subset",
         paired_same_cell="RNA+ATAC for 18,179 Pt-02 DOGMA cells; ADT for 37,703 ASAP cells", source_cells=150427,
         author_subset="150,427 author-metadata rows; +2,722 DOGMA barcodes outside metadata (qc_pass False)", rna_features=36601,
         atac_features="Pt-02 DOGMA 133,109 native peaks; other libraries fragments only", count_unit="UMI / ARC peak counts / ADT UMI", genome_build=NA, build_confidence="unknown",
         intervention_type="none (observational)", target_granularity="observed_genotype", cell_level_evidence="observational_genotype",
         designed_alleles=0, designed_variant_components=0, compound_events=0, measured_alleles="1 locus (JAK2 V617F, observed)",
         protein_variants=0, gene_targets="JAK2", controls="WT cells within patient (observational)",
         source_issues="68% JAK2 not detected (all 15,457 DOGMA cells not_detected, so no genotype->RNA link); "
                       "Pt-10 CITE file covers 198/9,496 cells"),
    dict(dataset_id="gotcha_celllines_gse203251", accession="GSE203251", modalities="ATAC (fragments only)", paired_same_cell="no",
         source_cells=16797, author_subset=NA, rna_features=NA, atac_features="fragments only (no matrix)", count_unit=NA,
         genome_build=NA, build_confidence="unknown", intervention_type="none (observational)", target_granularity="observed_genotype",
         cell_level_evidence="observational_genotype", designed_alleles=0, designed_variant_components=0, compound_events=0,
         measured_alleles="5 loci (observed)", protein_variants=0, gene_targets="JAK2, NRAS, TP53",
         controls="known-genotype cell lines", source_issues="genotyping benchmark only"),
]
inv = pd.DataFrame(SRC)
inv["converter"] = "implemented"
# observed (not edited) genotype loci are kept apart from measured edited alleles
inv["observed_genotype_loci"] = inv.measured_alleles.where(inv.measured_alleles.astype(str).str.contains("observed"), 0)
inv["measured_alleles"] = inv.measured_alleles.where(~inv.measured_alleles.astype(str).str.contains("observed"), 0)


def n_rna_features(v):
    f = v.get("features") if isinstance(v.get("features"), dict) else {}
    for x in (f.get("genes"), f.get("n"), v.get("genes")):
        if isinstance(x, int):
            return x
    m = v.get("matrix", {})
    for k in ("rna_written", "written", "rna_h5ad_written"):
        w = m.get(k)
        if isinstance(w, dict) and isinstance(w.get("rna"), dict):
            w = w["rna"]
        if isinstance(w, dict) and "shape" in w:
            return w["shape"][1]
    return None


def vinfo(ds):
    v = val.get(ds)
    if not v:
        return pd.Series({"run_status": "not run", "run_mode": NA, "run_cells": NA, "run_host": NA, "run_commit": NA, "run_utc": NA})
    m = v.get("matrix", {})
    cells = v.get("cells")
    for k in ("written", "rna_written", "rna_source", "rna_h5ad_written"):
        if cells is None and isinstance(m.get(k), dict) and "shape" in m[k]:
            cells = m[k]["shape"][0]
    if cells is None and "pairing" in v:
        cells = v["pairing"].get("paired_same_cell_rna_atac")
    e = env.get(ds, {})
    sm = v.get("subset_mode")
    return pd.Series({"run_status": v["status"], "run_mode": NA if sm is None else ("subset" if sm else "full"),
                      "run_cells": cells if cells is not None else NA, "run_host": e.get("host", NA),
                      "run_commit": (e.get("code_commit") or NA)[:12], "run_utc": e.get("run_utc", NA)})


inv = pd.concat([inv, inv.dataset_id.apply(vinfo)], axis=1)
for ds, v in val.items():
    nf = n_rna_features(v)
    if nf is not None and (inv.dataset_id == ds).any() and inv.loc[inv.dataset_id == ds, "rna_features"].iloc[0] != NA:
        inv.loc[inv.dataset_id == ds, "rna_features"] = nf
    if not v.get("subset_mode") and isinstance(v.get("cells"), int):
        inv.loc[inv.dataset_id == ds, "source_cells"] = v["cells"]
inv.to_csv(R / "DATASET_INVENTORY.csv", index=False)

# allele / label audit: one row per dataset x label type
lab = []
def L(**k): lab.append(k)
L(dataset_id="pepseq_gse349414", label_type="designed SNV allele (pegRNA)", evidence_level="design_only", n_labels=1533,
  cell_link="guide_detected (Cell Ranger calls; UMI matches guide matrix 100%)", per_cell_genotype="no",
  ref_alt="yes, GRCh38-verified", controls="488 synonymous pegRNAs", notes="2,164 pegRNAs; 1,360 alleles with single-guide analysis cells; median 314 cells/allele")
L(dataset_id="hbf_be_gse215253", label_type="designed base-edit outcome (author feature names)", evidence_level="design_only",
  n_labels="91 designs = 92 SNV components (35 compound events)", cell_link="guide_detected (heuristic)", per_cell_genotype="no",
  ref_alt="yes, GRCh38 chr11 verified (REF + spacer)", controls="10 non-targeting", notes="33 guides labelled no_edit (locus only)")
L(dataset_id="gata1_be_gse215253", label_type="base-editing guide (spacer) at GATA1", evidence_level="guide_detected",
  n_labels="514 locus guides", cell_link="guide_detected (heuristic)", per_cell_genotype="no", ref_alt="no (intended edits need paper supplement)",
  controls="10 non-targeting", notes="intended edits not on GEO")
L(dataset_id="superbseq_*", label_type="Cas9 edit site detected (T7 tag)", evidence_level="site_detected when on-target T7 UMI > 0, else unknown",
  n_labels="sites: remod10k 63, remod500 40, benchReps 941 (UMI table columns)", cell_link="guide_inferred (remod) / experimental_group (benchReps)",
  per_cell_genotype="site presence only", ref_alt="no (repaired sequence not resolved)", controls="no-guide / parental samples", notes="labels not independent of T7 detection")
L(dataset_id="ursu2022_kras", label_type="ORF protein variant", evidence_level="construct_variant", n_labels="97 variant labels (83 non-synonymous incl. multi-substitution constructs, 14 synonymous) + WT",
  cell_link="orf_barcode_detected", per_cell_genotype="no", ref_alt="no (protein-level only)", controls="WT, synonymous", notes="not an endogenous edit")
L(dataset_id="ursu2022_tp53", label_type="ORF protein variant", evidence_level="construct_variant", n_labels="98 variant labels (84 non-synonymous, 14 synonymous) + WT",
  cell_link="orf_barcode_detected", per_cell_genotype="no", ref_alt="no (protein-level only)", controls="WT, synonymous", notes="not an endogenous edit")
L(dataset_id="gotcha_patients_gse203251", label_type="observed somatic genotype (JAK2 V617F)", evidence_level="observational_genotype",
  n_labels="1 locus; calls MUT 22,928 / HET 10,387 / WT 14,999 / not_detected 102,113", cell_link="measured per cell", per_cell_genotype="yes",
  ref_alt="locus label only (coordinates not derived from protein name)", controls="WT cells within patient", notes="observational, not edited")
L(dataset_id="gotcha_celllines_gse203251", label_type="observed genotype (5 loci)", evidence_level="observational_genotype",
  n_labels="5 loci x 16,797 cells", cell_link="measured per cell", per_cell_genotype="yes", ref_alt="locus labels only",
  controls="known cell-line genotypes", notes="89.2% strict agreement with truth among called cells")
L(dataset_id="perturb_multiome_gse274113", label_type="gene-targeting guide (TF)", evidence_level="guide_detected", n_labels="63 guides, 19 TFs",
  cell_link="author assignment", per_cell_genotype="no", ref_alt="no", controls="NT_1-3; AAVS1_1-3 separate", notes="technology unverified")
L(dataset_id="crispr_multiome_gse288996", label_type="gene-targeting guide (author per-cell calls)", evidence_level="guide_detected",
  n_labels="60 library guides; 37 called in K562", cell_link="author guide caller (per-guide UMI thresholds), K562 only",
  per_cell_genotype="no", ref_alt="no", controls="NTC guides (K562); DMSO vehicle", notes="iPSC cells have no per-cell calls")
pd.DataFrame(lab).to_csv(R / "ALLELE_LABEL_AUDIT.csv", index=False)

# discovery CSV: existing datasets only (deduplication anchors); discovery itself was not performed
disc = pd.DataFrame([dict(study=r.dataset_id, primary_accession=r.accession.split(";")[0].split(" ")[0], other_accessions=r.accession,
                          experimental_method=r.intervention_type, allele_evidence_tier={"design_only": "B", "site_detected": "C"}.get(
                              "design_only" if "designed" in str(r.target_granularity) else "site_detected" if "site" in str(r.cell_level_evidence) else "", NA),
                          scRNA="yes" if r.rna_features != NA else "no", scATAC="yes" if r.atac_features != NA else "no",
                          paired_same_cell=r.paired_same_cell, total_cells=r.source_cells,
                          number_designed_variants=r.designed_variant_components, number_measured_alleles=r.measured_alleles,
                          number_observed_genotype_loci=r.observed_genotype_loci,
                          genes_targeted=r.gene_targets, controls=r.controls, genome_build=r.genome_build,
                          already_present="yes", duplicate_of=NA, verification_status="verified from downloaded files",
                          download_status="downloaded (local + TACC)", notes="existing collection; NOT a new discovery")
                     for r in inv.itertuples()])
disc.to_csv(R / "MUTATION_EDIT_DATASET_DISCOVERY.csv", index=False)
print("wrote", [p.name for p in R.glob("*.csv")], "validation files:", sorted(val))
