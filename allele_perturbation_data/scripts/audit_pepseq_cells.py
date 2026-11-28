"""PEP-seq cell-level audit from the authors' QC-filtered obs table.

Input : processed/PEPseq/GSE349414_QC_filtered_obs.csv.gz
        (fetched with scripts/fetch_remote_h5ad_obs.py from the 13 GB QC h5ad on GEO; X not downloaded)
        audits/PEPseq_guide_table.csv (from audit_pepseq_labels.py)
Output: audits/PEPseq_cells_per_allele.csv, audits/PEPseq_cell_summary.json
Analysis set = cells passing author QC with low_quality_guide == False (author definition, 749,110 cells).
"Allele" = designed chr_pos_REF_ALT; several pegRNAs (_g1, _g2, ...) can encode the same allele.
"""
import sys, json, re
from pathlib import Path
import numpy as np, pandas as pd

root = Path(sys.argv[1]); out = root / "audits"
o = pd.read_csv(root / "processed/PEPseq/GSE349414_QC_filtered_obs.csv.gz", index_col=0)
a = o[~o.low_quality_guide.astype(bool)].copy()
single = a[a.n_guides == 1].copy()
pat = r"^(?P<cls>[A-Za-z_]+?)_(?P<chrom>chr[0-9XYM]+)_(?P<pos>\d+)_(?P<ref>[ACGT]+)_(?P<alt>[ACGT]+)_(?P<gene>.+?)(?:_(?P<g>g\d+))?$"
p = single.guide_call.str.extract(pat)
single = pd.concat([single, p], axis=1)
single["allele"] = single.chrom + ":" + single.pos + ":" + single.ref + ">" + single.alt
unparsed = int(p.cls.isna().sum())

per_allele = single.groupby(["cls", "allele", "gene"]).agg(
    cells=("guide_call", "size"), pegRNAs=("guide_call", "nunique"),
    timepoints=("timepoint", "nunique"), replicates=("replicate", "nunique")).reset_index()
for t in sorted(single.timepoint.unique()):
    per_allele[f"cells_d{t}"] = per_allele.allele.map(single[single.timepoint == t].allele.value_counts()).fillna(0).astype(int)
rep_cov = single.groupby(["allele", "timepoint", "replicate"]).size()
per_allele["timepoint_x_replicate_with_ge10_cells"] = per_allele.allele.map(rep_cov.ge(10).groupby(level=0).sum()).fillna(0).astype(int)
per_allele.to_csv(out / "PEPseq_cells_per_allele.csv", index=False)

# naming consistency vs the GEO feature reference
fr = pd.read_csv(out / "PEPseq_guide_table.csv")
fr_alleles = set(fr.allele)
obs_alleles = set(per_allele.allele)

def q(s): return {k: float(v) for k, v in s.quantile([.1, .5, .9]).items()}
summary = dict(
    dataset="PEPseq", cells_called_by_cellranger_per_GEO=1200369, cells_qc_pass=len(o),
    cells_low_quality_guide=int(o.low_quality_guide.sum()), analysis_set_cells=len(a),
    analysis_unassigned=int((a.n_guides == 0).sum()), analysis_single_guide=len(single),
    analysis_multi_guide=int((a.n_guides > 1).sum()),
    guide_name_unparsed_single=unparsed,
    perturbation_type_single=single.perturbation_type.value_counts().to_dict(),
    classes_in_obs_names=single.cls.value_counts().to_dict(),
    distinct_pegRNAs_single=int(single.guide_call.nunique()),
    distinct_designed_alleles_single=int(single.allele.nunique()),
    distinct_target_genes_single=int(single.gene.nunique()),
    cells_per_allele_quantiles=q(per_allele.cells),
    alleles_ge50_cells=int((per_allele.cells >= 50).sum()), alleles_ge200_cells=int((per_allele.cells >= 200).sum()),
    alleles_in_all_9_timepoint_replicates_ge10=int((per_allele.timepoint_x_replicate_with_ge10_cells == 9).sum()),
    alleles_in_obs_not_in_feature_reference=len(obs_alleles - fr_alleles),
    alleles_in_feature_reference_not_in_obs_single=len(fr_alleles - obs_alleles),
    qc_median_total_counts=float(a.total_counts.median()), qc_median_genes=float(a.n_genes_by_counts.median()),
    qc_median_pct_mt=float(a.pct_counts_mt.median()),
    cells_per_timepoint=a.timepoint.value_counts().sort_index().to_dict(),
    cells_per_lane=a.lane.value_counts().to_dict(),
    note=("obs guide names use Ensembl IDs / _gN suffixes and an 'sQTL' class absent from the GEO "
          "feature_reference; alleles compared on chr:pos:REF>ALT"),
)
(out / "PEPseq_cell_summary.json").write_text(json.dumps(summary, indent=2, default=int))
print(json.dumps(summary, indent=1, default=int))
