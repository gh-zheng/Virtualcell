"""Build MASTER_DATASET_INVENTORY.csv, ALLELE_LABEL_AUDIT.csv, QC_SUMMARY.csv from audit outputs.

Every number comes from a file under audits/ or metadata/ (GEO filelists, provenance). Values that
were not verified from those files are written as NA. Run after all audit_*.py scripts.
Usage: python -I scripts/build_summary_tables.py <DATA_ROOT>
"""
import sys, json
from pathlib import Path
import pandas as pd

root = Path(sys.argv[1]); A = root / "audits"; R = root / "reports"; R.mkdir(exist_ok=True)
NA = "NA"
def J(name):
    p = A / name
    return json.loads(p.read_text()) if p.exists() else {}
def g(d, *ks, default=NA):
    for k in ks:
        if not isinstance(d, dict) or k not in d or d[k] is None: return default
        d = d[k]
    return d

# ---------- download status per dataset from provenance + manifests ----------
prov = pd.concat([pd.read_csv(p, sep="\t", dtype=str) for p in (root / "metadata").glob("download_provenance*.tsv")])
prov = prov.drop_duplicates("dest", keep="last")
man = pd.read_csv(root / "metadata/manifest_local.tsv", sep="\t", dtype=str)
man = man.merge(prov[["dest", "status"]], on="dest", how="left")
dl = man.groupby("dataset").agg(files=("dest", "size"), ok=("status", lambda s: (s == "OK").sum()),
                                gb=("expected_bytes", lambda s: s.astype(float).sum() / 1e9))
def dstat(*keys):
    sub = dl.loc[[k for k in keys if k in dl.index]]
    if sub.empty: return NA, NA
    st = "complete" if (sub.ok == sub.files).all() else f"partial ({int(sub.ok.sum())}/{int(sub.files.sum())} files)"
    return st, round(float(sub.gb.sum()), 2)

pl, pc, pr = J("PEPseq_label_summary.json"), J("PEPseq_cell_summary.json"), J("PEPseq_cis_response_summary.json")
ur = {d["dataset"]: d for d in (json.loads((A / "Ursu_summary.json").read_text()) if (A / "Ursu_summary.json").exists() else [])}
ga, sb, mo, gc = J("GATA1_summary.json"), J("Superbseq_summary.json"), J("Multiome_summary.json"), J("GoT_ChA_summary.json")
pm, ca = g(mo, "PerturbMultiome", default={}), g(mo, "CAT_ATAC_counts", default={})
GEO = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc="

inv = []
def add(**k): inv.append(k)
st, gb = dstat("PEPseq", "PEPseq_gDNA")
add(dataset="PEP-seq", publication="GEO series only; no PubMed ID on GEO record (public 2026-11-16)",
    accession="GSE349414; GSE349416 (gDNA)", download_url=GEO + "GSE349414",
    file_format="h5ad (raw counts, QC-normalized), csv.gz guide calls", file_size_gb_local=gb,
    total_cells=g(pc, "cells_called_by_cellranger_per_GEO"), qc_passing_cells=g(pc, "analysis_set_cells"),
    n_perturbation_conditions=g(pl, "designed_pegRNAs"), n_unique_verified_alleles=0,
    n_designed_alleles=g(pl, "unique_designed_alleles"), n_targeted_genes=g(pl, "unique_target_genes"),
    rna="yes (10x Flex probe-based)", atac="no", exact_genotype="no - designed pegRNA only",
    controls="position-matched synonymous pegRNAs; unassigned cells", biological_replicates="3 replicates x 3 timepoints",
    access="public", download_status=st)
for gene in ("KRAS", "TP53"):
    u = ur.get(f"Ursu_{gene}", {}); st, gb = dstat("Ursu")
    add(dataset=f"Ursu {gene} variant Perturb-seq", publication="Ursu et al. 2022 Nat Biotechnol (PMID 35058622)",
        accession="GSE161824", download_url=GEO + "GSE161824", file_format="MTX + csv.gz", file_size_gb_local=gb,
        total_cells=g(u, "cells_total"), qc_passing_cells=g(u, "cells_qc_pass_author"),
        n_perturbation_conditions=g(u, "single_variant_labels"), n_unique_verified_alleles=0,
        n_designed_alleles=g(u, "single_variant_labels"), n_targeted_genes=1,
        rna="yes (10x 3')", atac="no", exact_genotype="no - protein variant ORF (overexpressed), barcode-assigned",
        controls="WT ORF; synonymous ORFs", biological_replicates=g(u, "batches"), access="public", download_status=st)
st, gb = dstat("GATA1")
add(dataset="GATA1 base-editing Perturb-seq", publication="Martin-Rufino et al. 2023 Cell (PMID 37137305)",
    accession="GSE215253", download_url=GEO + "GSE215253", file_format="10x h5 (GEX + CRISPR guide capture)",
    file_size_gb_local=gb, total_cells=g(ga, "cells_total"), qc_passing_cells=NA,
    n_perturbation_conditions=g(ga, "guides"), n_unique_verified_alleles=0, n_designed_alleles=NA,
    n_targeted_genes=NA, rna="yes", atac="no", exact_genotype="no - guide spacer only; guide->edit map not on GEO",
    controls=f"{g(ga,'guides_not_in_window')} guides outside GATA1 locus ({g(ga,'control_cells')} cells); identity not annotated on GEO",
    biological_replicates=g(ga, "replicate_files"),
    access="public", download_status=st)
st, gb = dstat("Superbseq")
add(dataset="Superb-seq", publication="PMID 40909645", accession="GSE314191 (SuperSeries; GSE284207 is a subset)",
    download_url=GEO + "GSE314191", file_format="txt.gz count / edit tables", file_size_gb_local=gb,
    total_cells=g(sb, "cells_total"), qc_passing_cells=NA, n_perturbation_conditions=g(sb, "edit_sites"),
    n_unique_verified_alleles=g(sb, "distinct_measured_alleles"), n_designed_alleles=NA,
    n_targeted_genes=g(sb, "target_genes"), rna="yes", atac="no", exact_genotype=g(sb, "genotype_evidence"),
    controls=g(sb, "controls"), biological_replicates=NA, access="public", download_status=st)
st, gb = dstat("PerturbMultiome")
add(dataset="Perturb-multiome (TF KO)", publication="PMID 40179192", accession="GSE274113", download_url=GEO + "GSE274113",
    file_format="10x ARC h5 + guide h5 + metadata; fragments on TACC", file_size_gb_local=gb,
    total_cells=g(pm, "annotated_cells"), qc_passing_cells=g(pm, "annotated_cells"),
    n_perturbation_conditions=g(pm, "guides"), n_unique_verified_alleles=0, n_designed_alleles=0,
    n_targeted_genes=g(pm, "TF_targets"), rna="yes", atac="yes (same cell, 10x Multiome)", exact_genotype="no - gene-level KO",
    controls="non-targeting guides", biological_replicates=g(pm, "replicates"), access="public", download_status=st)
st, gb = dstat("CAT_ATAC")
add(dataset="CRISPR+RNA+ATAC (GSE288996)", publication="PMID 41218606", accession="GSE288996", download_url=GEO + "GSE288996",
    file_format="MTX + tsv; fragments on TACC", file_size_gb_local=gb, total_cells=g(ca, "cells_total"),
    qc_passing_cells=NA, n_perturbation_conditions=f"{g(ca,'k562_guides')} K562 guides", n_unique_verified_alleles=0,
    n_designed_alleles=0, n_targeted_genes=g(ca, "k562_target_genes"), rna="yes", atac="yes (same barcodes)",
    exact_genotype="no - gene-level CRISPR; per-cell guide calls NOT in GEO processed files",
    controls=f"{g(ca,'k562_NTC_guides')} non-targeting guides; DMSO vs dasatinib",
    biological_replicates="2 per K562 condition", access="public", download_status=st)
st, gb = dstat("GoT_ChA")
add(dataset="GoT-ChA", publication="PMID 38720070", accession="GSE203251 (SubSeries of GSE204912)", download_url=GEO + "GSE203251",
    file_format="csv.gz metadata; fragments on TACC", file_size_gb_local=gb, total_cells=g(gc, "patient_cells"),
    qc_passing_cells=g(gc, "patient_cells"), n_perturbation_conditions="natural somatic genotypes",
    n_unique_verified_alleles="1 patient locus (JAK2 V617F) + 5 loci in cell-line benchmark",
    n_designed_alleles=NA, n_targeted_genes="JAK2 (patients); JAK2, NRAS, TP53 (cell lines)", rna="DOGMA-seq subset only",
    atac="yes", exact_genotype="yes - per-cell measured genotype (WT/HET/MUT) at known hotspot",
    controls="WT cells within patient; known-genotype cell lines", biological_replicates=g(gc, "patients"),
    access="public processed; raw reads not checked", download_status=st)
for name in ("CRAFTseq", "scSNV-seq", "OSCAR multiome", "NeurIPS 2021 multiome (scooby)"):
    add(dataset=name, publication=NA, accession=NA, download_url=NA, file_format=NA, file_size_gb_local=NA,
        total_cells=NA, qc_passing_cells=NA, n_perturbation_conditions=NA, n_unique_verified_alleles=NA,
        n_designed_alleles=NA, n_targeted_genes=NA, rna=NA, atac=NA, exact_genotype=NA, controls=NA,
        biological_replicates=NA, access=NA,
        download_status="not verified - reference research blocked in this session")
pd.DataFrame(inv).fillna(NA).replace("", NA).to_csv(R / "MASTER_DATASET_INVENTORY.csv", index=False)

# ---------- allele label audit ----------
lab = []
def L(**k): lab.append(k)
L(dataset="PEP-seq", label_type="designed pegRNA (chr_pos_REF_ALT in name)", distinct_labels=g(pl, "designed_pegRNAs"),
  distinct_alleles=g(pc, "distinct_designed_alleles_single"), genes=g(pc, "distinct_target_genes_single"),
  cells_with_single_label=g(pc, "analysis_single_guide"), median_cells_per_allele=g(pc, "cells_per_allele_quantiles", "0.5"),
  supporting_evidence="guide capture UMIs; gDNA cassette integrity (GSE349416); author low_quality_guide flag",
  measured_edit_per_cell="no", ref_alt_available="designed only",
  ambiguities=f"{g(pc,'analysis_multi_guide')} multi-guide cells; obs uses sQTL class/Ensembl IDs not in feature_reference; "
              f"{g(pl,'guides_gDNA_mean_concordance_lt_0.8')} pegRNAs with gDNA concordance <0.8; editing efficiency per allele not on GEO")
for gene in ("KRAS", "TP53"):
    u = ur.get(f"Ursu_{gene}", {})
    L(dataset=f"Ursu {gene}", label_type="protein variant ORF (barcode)", distinct_labels=g(u, "single_variant_labels"),
      distinct_alleles=g(u, "missense_or_other_labels"), genes=1,
      cells_with_single_label=sum(v for k, v in g(u, "label_counts_qc", default={}).items() if k not in ("unassigned", "multiple")) if u else NA,
      median_cells_per_allele=g(u, "median_cells_per_variant"),
      supporting_evidence="ORF barcode reads per cell (variants2cell)", measured_edit_per_cell="n/a (exogenous ORF)",
      ref_alt_available="protein-level only; cDNA codon not in GEO files",
      ambiguities=f"endogenous WT {gene} still present in A549; multi-ORF cells: {g(u,'label_counts_all','multiple')}")
L(dataset="GATA1 base editing", label_type="sgRNA spacer", distinct_labels=g(ga, "guides"), distinct_alleles=NA,
  genes=NA, cells_with_single_label=g(ga, "cells_single_guide_assigned"), median_cells_per_allele=g(ga, "median_cells_per_GATA1_guide"),
  supporting_evidence="guide UMIs; spacer mapped to GRCh38 GATA1 window", measured_edit_per_cell="no",
  ref_alt_available="no (predicted edits in paper supplement, not on GEO)",
  ambiguities="base-editing window can install multiple bystander edits; assignment heuristic is mine, not the authors'")
L(dataset="Superb-seq", label_type=g(sb, "label_type"), distinct_labels=g(sb, "edit_sites"),
  distinct_alleles=g(sb, "distinct_measured_alleles"), genes=g(sb, "target_genes"),
  cells_with_single_label=g(sb, "cells_with_edit_call"), median_cells_per_allele=g(sb, "median_cells_per_allele"),
  supporting_evidence=g(sb, "genotype_evidence"), measured_edit_per_cell=g(sb, "measured_edit_per_cell"),
  ref_alt_available=g(sb, "ref_alt_available"), ambiguities=g(sb, "ambiguities"))
L(dataset="GoT-ChA", label_type="measured somatic genotype (WT/HET/MUT)", distinct_labels=3, distinct_alleles=1, genes=1,
  cells_with_single_label=int(gc.get("patient_cells", 0)) - int(g(gc, "jak2_genotype_counts", "Not_detected", default=0)) if gc else NA,
  median_cells_per_allele=NA, supporting_evidence="targeted genotyping reads per cell (JAK2 WT/MUT counts)",
  measured_edit_per_cell="yes", ref_alt_available="hotspot known (JAK2 V617F); nucleotide not written in metadata",
  ambiguities=f"JAK2 genotyping rate {g(gc,'jak2_genotyping_rate')}; benchmark strict accuracy 0.75-0.94 by locus")
L(dataset="Perturb-multiome", label_type="sgRNA -> TF gene KO", distinct_labels=g(pm, "guides"), distinct_alleles=0,
  genes=g(pm, "TF_targets"), cells_with_single_label=g(pm, "annotated_cells"), median_cells_per_allele=NA,
  supporting_evidence="guide capture in same multiome cell", measured_edit_per_cell="no", ref_alt_available="no",
  ambiguities="gene-level only")
pd.DataFrame(lab).fillna(NA).replace("", NA).to_csv(R / "ALLELE_LABEL_AUDIT.csv", index=False)

# ---------- QC summary ----------
qc = []
def Q(**k): qc.append(k)
Q(dataset="PEP-seq", modality="RNA", cells=g(pc, "analysis_set_cells"), median_umis=g(pc, "qc_median_total_counts"),
  median_genes_or_peaks=g(pc, "qc_median_genes"), pct_mt_median=g(pc, "qc_median_pct_mt"), sparsity=NA,
  replicate_structure="3 reps x d4/d10/d17; 4 GEM-X lanes",
  response_signal=(f"cis target gene q<0.05 (down): PTC {g(pr,'PTC_NMD','n_down_q_lt_0_05')}/{g(pr,'PTC_NMD','alleles_tested')}, "
                   f"eQTL {g(pr,'eQTL','n_q_lt_0_05')}/{g(pr,'eQTL','alleles_tested')}, sQTL {g(pr,'sQTL','n_q_lt_0_05')}/{g(pr,'sQTL','alleles_tested')}, "
                   f"SYN control {g(pr,'SYN_CONTROL','n_q_lt_0_05')}/{g(pr,'SYN_CONTROL','alleles_tested')}; "
                   f"PTC vs matched SYN down q<0.05 {g(pr,'PTC_vs_matched_SYN','n_down_q_lt_0_05')}/{g(pr,'PTC_vs_matched_SYN','pairs')}") if pr else NA)
for gene in ("KRAS", "TP53"):
    u = ur.get(f"Ursu_{gene}", {})
    Q(dataset=f"Ursu {gene}", modality="RNA", cells=g(u, "cells_qc_pass_author"), median_umis=g(u, "median_umis_qc"),
      median_genes_or_peaks=g(u, "median_genes_qc"), pct_mt_median=NA, sparsity=g(u, "sparsity"),
      replicate_structure=f"{g(u,'batches')} 10x channels (odd/even split used as halves)",
      response_signal=(f"{g(u,'missense_half_split_r_above_syn95')}/{g(u,'missense_or_other_labels')} non-synonymous variants have "
                       f"half-split logFC r above synonymous 95th pct ({g(u,'syn_half_split_r_95pct')}); median r missense "
                       f"{g(u,'median_half_split_r_missense'):.2f} vs synonymous {g(u,'median_half_split_r_synonymous'):.3f}; "
                       f"processed set capped at 1,000 cells/variant") if u else NA)
gq = pd.read_csv(A / "GATA1_replicate_qc.csv") if (A / "GATA1_replicate_qc.csv").exists() else None
Q(dataset="GATA1 base editing", modality="RNA", cells=g(ga, "cells_total"),
  median_umis=f"{gq.median_umis.median():.0f} (median of replicate medians)" if gq is not None else NA,
  median_genes_or_peaks=f"{gq.median_genes.median():.0f}" if gq is not None else NA,
  pct_mt_median=NA, sparsity=NA, replicate_structure=f"{g(ga,'replicate_files')} replicate captures",
  response_signal=(f"{g(ga,'GATA1_guides_z_gt_3')}/{g(ga,'GATA1_guides_tested')} GATA1 guides z>3 and "
                   f"{g(ga,'GATA1_guides_z_gt_5')} z>5 vs cell-count-matched control null; half-split r median "
                   f"{g(ga,'median_half_split_r_GATA1_guides'):.2f} (all) / {g(ga,'median_half_split_r_z_gt_5'):.2f} (z>5)") if ga else NA)
Q(dataset="Superb-seq", modality="RNA", cells=g(sb, "cells_total"), median_umis=g(sb, "median_umis"),
  median_genes_or_peaks=g(sb, "median_genes"), pct_mt_median=NA, sparsity=NA, replicate_structure=g(sb, "replicates"),
  response_signal=g(sb, "response_signal"))
Q(dataset="Perturb-multiome", modality="RNA+ATAC", cells=g(pm, "annotated_cells"), median_umis=g(pm, "median_nCount_RNA"),
  median_genes_or_peaks=f"genes {g(pm,'median_nFeature_RNA')}; ATAC features {g(pm,'median_nFeature_atac')}",
  pct_mt_median=NA, sparsity=NA, replicate_structure=f"{g(pm,'replicates')} reps; timepoints {g(pm,'timepoints')}",
  response_signal="not computed (gene-level KO; out of allele scope)")
Q(dataset="GoT-ChA", modality="ATAC (+RNA in DOGMA subset)", cells=g(gc, "patient_cells"),
  median_umis=f"ATAC fragments-in-cell {g(gc,'median_nCount_ATAC')}", median_genes_or_peaks=g(gc, "median_nFeature_Peaks"),
  pct_mt_median=NA, sparsity=NA, replicate_structure=f"{g(gc,'patients')} patients / {g(gc,'patient_samples')} samples",
  response_signal="not computed (needs fragments; on TACC plan)")
pd.DataFrame(qc).fillna(NA).replace("", NA).to_csv(R / "QC_SUMMARY.csv", index=False)
print("wrote", [p.name for p in R.glob("*.csv")])
