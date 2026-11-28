"""PEP-seq (GSE349414 / GSE349416) perturbation-label audit from small GEO files.

Evidence used:
  * GSE349414_feature_reference.csv.gz  : 2,164 pegRNA features; names encode class_chr_pos_REF_ALT_gene
  * GSM*_protospacer_calls_per_cell.csv.gz : Cell Ranger per-cell guide calls (36 lane x sample files)
  * GSE349416_guide_counts_by_sample.csv.gz : gDNA sequencing of the integrated pegRNA cassette
    (construct integrity only - this is NOT a measurement of the genomic edit)
Outputs: audits/PEPseq_guide_table.csv, audits/PEPseq_label_summary.json
Run: python -I scripts/audit_pepseq_labels.py <DATA_ROOT>
"""
import sys, json, re
from pathlib import Path
import pandas as pd

root = Path(sys.argv[1] if len(sys.argv) > 1 else ".")
raw, out = root / "raw/PEPseq", root / "audits"
out.mkdir(exist_ok=True)

fr = pd.read_csv(raw / "GSE349414_feature_reference.csv.gz")
p = fr["name"].str.extract(r"^(?P<cls>.*?)_(?P<chrom>chr[0-9XYM]+)_(?P<pos>\d+)_(?P<ref>[ACGT]+)_(?P<alt>[ACGT]+)_(?P<gene>.+)$")
assert p["cls"].notna().all(), "unparsed feature names"
g = pd.concat([fr[["name"]], p], axis=1)
g["pos"] = g["pos"].astype(int)
g["site"] = g.chrom + ":" + g.pos.astype(str)
g["allele"] = g.site + ":" + g.ref + ">" + g.alt
g["edit_len_ref"], g["edit_len_alt"] = g.ref.str.len(), g.alt.str.len()

# ---- per-cell guide calls (Cell Ranger) ----
calls = []
for f in sorted(raw.glob("GSM*_protospacer_calls_per_cell.csv.gz")):
    m = re.search(r"_(lane\d)_HEK_(d\d+)_(rep\d)_", f.name)
    d = pd.read_csv(f)
    d["lane"], d["day"], d["rep"] = m.groups()
    calls.append(d)
calls = pd.concat(calls, ignore_index=True)
single = calls[calls.num_features == 1].copy()
single["num_umis"] = single["num_umis"].astype(int)  # multi-guide rows hold "a|b" strings
per_guide = single.groupby("feature_call").agg(single_guide_cells=("cell_barcode", "size"),
                                               median_guide_umis=("num_umis", "median"))
per_guide_day = single.pivot_table(index="feature_call", columns="day", values="cell_barcode",
                                   aggfunc="size", fill_value=0).add_prefix("cells_")
per_guide_rep = single.groupby(["feature_call", "day", "rep"]).size().unstack(["day", "rep"], fill_value=0)
g = g.merge(per_guide, left_on="name", right_index=True, how="left").merge(
    per_guide_day, left_on="name", right_index=True, how="left")
g["n_day_rep_with_ge5_cells"] = g["name"].map((per_guide_rep >= 5).sum(axis=1)).fillna(0).astype(int)
g = g.fillna({"single_guide_cells": 0})

# ---- gDNA construct integrity (GSE349416) ----
gd_path = raw / "GSE349416_guide_counts_by_sample.csv.gz"
if gd_path.exists():
    gd = pd.read_csv(gd_path)
    gd["name"] = gd["sequence_name"].str.replace(":", "_", regex=False)
    cells = gd[gd.sample_type == "gDNA"]
    integ = cells.groupby("name").agg(gDNA_mean_concordance=("concordance_rate", "mean"),
                                      gDNA_mean_high_fidelity=("high_fidelity_rate", "mean"),
                                      gDNA_mean_log2FC_vs_library=("log2FC_vs_library", "mean"))
    g = g.merge(integ, left_on="name", right_index=True, how="left")

g.to_csv(out / "PEPseq_guide_table.csv", index=False)

# PTC / synonymous pairing at identical positions
ptc, syn = g[g.cls == "PTC_NMD"], g[g.cls == "SYN_CONTROL"]
paired_sites = set(ptc.site) & set(syn.site)
cell_calls = calls.drop_duplicates(["cell_barcode", "lane", "day", "rep"])
summary = dict(
    dataset="PEPseq", accession="GSE349414 (+GSE349416 gDNA)",
    designed_pegRNAs=len(g), classes=g.cls.value_counts().to_dict(),
    unique_designed_alleles=int(g.allele.nunique()), unique_sites=int(g.site.nunique()),
    unique_target_genes=int(g.gene.nunique()),
    target_genes_by_class={k: int(v.gene.nunique()) for k, v in g.groupby("cls")},
    ptc_sites_with_position_matched_syn=len(paired_sites),
    snv_designs=int(((g.edit_len_ref == 1) & (g.edit_len_alt == 1)).sum()),
    non_snv_designs=int(((g.edit_len_ref != 1) | (g.edit_len_alt != 1)).sum()),
    guide_call_files=int(calls[["lane", "day", "rep"]].drop_duplicates().shape[0]),
    cells_with_any_guide_call=len(cell_calls),
    cells_with_exactly_one_guide=int((cell_calls.num_features == 1).sum()),
    cells_with_multiple_guides=int((cell_calls.num_features > 1).sum()),
    guides_with_ge1_single_guide_cell=int((g.single_guide_cells > 0).sum()),
    guides_with_ge50_single_guide_cells=int((g.single_guide_cells >= 50).sum()),
    median_single_guide_cells_per_guide=float(g.single_guide_cells.median()),
    genotype_evidence=("designed pegRNA identity only; 10x Flex probe-based RNA cannot read the edited "
                       "nucleotide, and no per-cell or bulk genomic edit-outcome table is on GEO. "
                       "GSE349416 measures pegRNA cassette integrity, not the installed edit."),
    genome_build_note="coordinates in guide names; build not stated in the files inspected (NA)",
)
if "gDNA_mean_concordance" in g:
    summary["guides_gDNA_mean_concordance_lt_0.8"] = int((g.gDNA_mean_concordance < 0.8).sum())
(out / "PEPseq_label_summary.json").write_text(json.dumps(summary, indent=2, default=int))
print(json.dumps(summary, indent=1, default=int))
