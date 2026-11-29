"""Audit Superb-seq (GSE314191; GSE284207 is a subset) from the GEO RAW.tar tables.

Superb-seq tags Cas9 edit sites with T7 and reads them out with the transcriptome, so each cell has
counts per edit SITE (cellByT7Allele, columns hg38_chr:pos). It records that a site was edited (cut and
tagged) in that cell; the repaired indel sequence (exact Ref/Alt) is not in these tables.

Experiments:
  remod10k (GSM8679748): chromatin-remodeler guides (ARID1A, SMARCA4, CHD3, CHD4) +/- knock-in samples
  remod500 (GSM8679747): pilot of the same
  benchReps (GSM9378414): benchmark guides (VEGFA_site2, HEK293_site4, EMX1, ...) in 293T / K562 / U2OS
Analyses (remod10k):
  * per guide: fraction of guide-assigned cells with >=1 T7 UMI at that guide's on-target site(s)
  * target-gene expression: edited vs guide-only (no edit detected) vs no-guide cells
Run: python -I scripts/audit_superbseq.py <DATA_ROOT>
"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu

root = Path(sys.argv[1]); X = root / "raw/Superbseq/extracted"; out = root / "audits"
rd = lambda f, **k: pd.read_csv(X / f, sep="\t", **k)

res = {}
# ---------------- remod10k ----------------
es = rd("GSM8679748_editSummary_remod10k.txt.gz")
cs = rd("GSM8679748_cellSummary_remod10k.txt.gz")
al = rd("GSM8679748_cellByT7Allele_remod10k_ambientcleaned.txt.gz", index_col=0)
cs = cs.set_index("bc_wells"); al = al.reindex(cs.index).fillna(0)
es["on_target"] = es["hamming_aln_distance"].eq(0)
site_guide = es.groupby("name").agg(guide=("homol_guide_name", "first"), on_target=("on_target", "max"),
                                    genes=("intersecting_genes", "first"), n_cells_edited=("n_cells_edited_CORRECTED", "max"))
site_guide.to_csv(out / "Superbseq_remod10k_sites.csv")

def guides_of(lbl):  # "CHD3 g10_CHD4 g14" -> ["CHD3 g10", "CHD4 g14"]
    if lbl in ("no-guide", "no_ki"): return []
    parts = lbl.split("_"); return [p for p in parts if " g" in p]

rows = []
on_sites = {g: list(d.index) for g, d in site_guide[site_guide.on_target].groupby("guide")}
for lbl, d in cs.groupby("inferred_guides"):
    gs = guides_of(lbl)
    sites = [s for g in gs for s in on_sites.get(g, [])]
    edited = (al.loc[d.index, sites].sum(1) > 0) if sites else pd.Series(False, index=d.index)
    any_edit = al.loc[d.index].sum(1) > 0
    rows.append(dict(inferred_guides=lbl, cells=len(d), on_target_sites=len(sites),
                     cells_on_target_edit_detected=int(edited.sum()),
                     frac_on_target_edit_detected=round(float(edited.mean()), 4) if sites else np.nan,
                     cells_any_edit_detected=int(any_edit.sum()), median_umis=float(d.total_umis.median())))
gt = pd.DataFrame(rows).sort_values("cells", ascending=False)
gt.to_csv(out / "Superbseq_remod10k_guides.csv", index=False)

# target-gene expression: edited vs guide-only vs no-guide (single-guide labels only)
target_gene = {g: g.split(" ")[0] for g in on_sites}
genes_needed = sorted(set(target_gene.values()))
hdr = pd.read_csv(X / "GSM8679748_cellByGene_remod10k.txt.gz", sep="\t", nrows=0).columns
use = [hdr[0]] + [g for g in genes_needed if g in hdr]
ge = pd.read_csv(X / "GSM8679748_cellByGene_remod10k.txt.gz", sep="\t", usecols=use, index_col=0).reindex(cs.index)
cp10k = ge.div(cs.total_umis, axis=0) * 1e4
noguide = cs.index[cs.inferred_guides.eq("no-guide")]
erows = []
for g, sites in on_sites.items():
    tg = target_gene[g]
    if tg not in cp10k: continue
    cells = cs.index[cs.inferred_guides.eq(g)]
    ed = al.loc[cells, sites].sum(1) > 0
    a, b, c = cp10k.loc[cells[ed], tg], cp10k.loc[cells[~ed], tg], cp10k.loc[noguide, tg]
    lf = lambda x, y: float(np.log2((x.mean() + 1e-3) / (y.mean() + 1e-3)))
    erows.append(dict(guide=g, target_gene=tg, cells_edited=len(a), cells_guide_only=len(b), cells_no_guide=len(c),
                      log2FC_edited_vs_noguide=lf(a, c), log2FC_guideonly_vs_noguide=lf(b, c),
                      log2FC_edited_vs_guideonly=lf(a, b),
                      p_edited_vs_guideonly=float(mannwhitneyu(a, b).pvalue) if len(a) >= 5 and len(b) >= 5 else np.nan))
et = pd.DataFrame(erows); et.to_csv(out / "Superbseq_remod10k_target_expression.csv", index=False)

res["remod10k"] = dict(
    cells=len(cs), samples=cs["sample"].value_counts().to_dict(), guide_labels=gt.inferred_guides.tolist(),
    edit_sites=len(site_guide), on_target_sites=int(site_guide.on_target.sum()),
    off_target_sites=int((~site_guide.on_target).sum()),
    cells_any_edit_detected=int((al.sum(1) > 0).sum()),
    median_umis=float(cs.total_umis.median()), median_genes=float(cs.n_genes_detected.median()))

# ---------------- benchReps ----------------
bs = rd("GSM9378414_cellSummary_benchReps.txt.gz", index_col=0)
be = rd("GSM9378414_editSummary_benchReps_benchmarkSamples.txt.gz")
bv = rd("GSM9378414_editSummary_benchReps_validationSamples.txt.gz")
be["on_target"] = be["hamming_aln_distance"].eq(0)
res["benchReps"] = dict(
    cells=len(bs), samples=bs["sample"].value_counts().to_dict(), cell_types=bs["cell_type"].value_counts().to_dict(),
    benchmark_edit_sites=len(be), benchmark_on_target=int(be.on_target.sum()),
    benchmark_off_target=int((~be.on_target).sum()),
    sites_per_guide=be.homol_guide_name.value_counts().to_dict(),
    validation_edit_sites=len(bv), validation_guides=bv["guide"].value_counts().to_dict(),
    median_umis=float(bs.total_umis.median()), median_genes=float(bs.n_genes_detected.median()))

summary = dict(
    dataset="Superbseq", accession="GSE314191 (contains GSE284207)",
    cells_total=int(len(cs) + len(bs) + len(rd("GSM8679747_cellSummary_remod500.txt.gz"))),
    edit_sites=int(len(site_guide) + len(be) + len(bv)),
    target_genes=int(len(genes_needed)),
    distinct_measured_alleles=0,
    label_type="per-cell T7-tagged Cas9 edit SITE (presence/UMI count)",
    measured_edit_per_cell="yes - edit site detected per cell (cut/tag), not the repaired sequence",
    ref_alt_available="no - indel outcome sequence not in GEO tables",
    genotype_evidence="per-cell T7 UMI at hg38 edit coordinates; ambient-corrected tables provided",
    controls="no-guide cells; no_ki sample; mock samples (bulk counts GSM8679741-6)",
    replicates="benchReps: replicate samples per guide/cell type",
    median_umis=res["remod10k"]["median_umis"], median_genes=res["remod10k"]["median_genes"],
    response_signal=(f"{int((et.p_edited_vs_guideonly < 0.05).sum())}/{len(et)} remodeler guides: target gene differs "
                     f"edited vs guide-only (p<0.05); median log2FC edited vs guide-only "
                     f"{et.log2FC_edited_vs_guideonly.median():.2f}") if len(et) else "NA",
    ambiguities="combined-guide cells (e.g. CHD3 g10_CHD4 g14); off-target sites included in tables; "
                "edit detection sensitivity <100% so 'guide-only' cells may be edited but undetected",
    details=res)
(out / "Superbseq_summary.json").write_text(json.dumps(summary, indent=2, default=int))
print(gt.to_string(index=False)); print(et.to_string(index=False)); print(json.dumps(summary, indent=1, default=int)[:2500])
