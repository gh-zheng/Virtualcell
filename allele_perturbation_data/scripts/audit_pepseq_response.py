"""PEP-seq cis-response audit (target-gene expression per designed allele).

Inputs : raw/PEPseq/GSE349414_PEPseq_HEK293T_PE7_singlecell_all_cells_raw_counts.h5ad (raw UMI counts)
         processed/PEPseq/GSE349414_QC_filtered_obs.csv.gz (author QC + low_quality_guide flag)
Cells  : author analysis set (QC pass, low_quality_guide False) with exactly one guide.
Tests  : for each designed allele, expression (CP10k) of its annotated target gene in allele cells vs
         background = single-guide cells whose target gene differs (all classes).
         * PTC_NMD alleles additionally vs the position-matched SYN_CONTROL allele at the same site.
         * SYN_CONTROL alleles serve as the empirical null (they should not change their target gene).
         Per-replicate log2FC (replicates 1-3, all timepoints pooled) gives a sign-consistency check.
         Mann-Whitney U (background subsampled to 20,000 cells, fixed seed), BH-FDR within class.
Output : audits/PEPseq_cis_response.csv, audits/PEPseq_cis_response_summary.json
"""
import sys, json, re
from pathlib import Path
import numpy as np, pandas as pd, h5py
from scipy.stats import mannwhitneyu
from anndata.io import read_elem

root = Path(sys.argv[1]); out = root / "audits"
H5 = root / "raw/PEPseq/GSE349414_PEPseq_HEK293T_PE7_singlecell_all_cells_raw_counts.h5ad"
rng = np.random.default_rng(0)

o = pd.read_csv(root / "processed/PEPseq/GSE349414_QC_filtered_obs.csv.gz", index_col=0)
o = o[(~o.low_quality_guide.astype(bool)) & (o.n_guides == 1)]
pat = r"^(?P<cls>[A-Za-z_]+?)_(?P<chrom>chr[0-9XYM]+)_(?P<pos>\d+)_(?P<ref>[ACGT]+)_(?P<alt>[ACGT]+)_(?P<gid>.+?)(?:_(?P<g>g\d+))?$"
o = pd.concat([o, o.guide_call.str.extract(pat)], axis=1)
o["site"] = o.chrom + ":" + o.pos
o["allele"] = o.site + ":" + o.ref + ">" + o.alt

with h5py.File(H5, "r") as h:
    var = read_elem(h["var"]); genes = var.index.astype(str)
    sym_col = next((c for c in var.columns if c.lower() in ("gene_symbols", "gene_symbol", "symbol", "gene_name")), None)
    symbols = var[sym_col].astype(str).values if sym_col else genes.values
    cells = read_elem(h["obs"][h["obs"].attrs["_index"]]).astype(str)
    pos = pd.Series(np.arange(len(cells)), index=cells)
    keep = o.index.intersection(cells)
    o = o.loc[keep]
    sym2col = {s: i for i, s in enumerate(symbols)}
    ens_ids = var["gene_ids"].astype(str).values if "gene_ids" in var else genes.values
    ens2col = {s: i for i, s in enumerate(ens_ids)}
    o["gcol"] = [sym2col.get(t, ens2col.get(t, -1)) for t in o.target_gene.astype(str)]
    need = np.unique(o.gcol[o.gcol >= 0])
    colmap = -np.ones(len(genes), dtype=np.int64); colmap[need] = np.arange(len(need))
    rows = np.sort(pos[o.index].values); rowpos = -np.ones(len(cells), dtype=np.int64); rowpos[rows] = np.arange(len(rows))
    vals = np.zeros((len(rows), len(need)), dtype=np.float32); tot = np.zeros(len(rows))
    X = h["X"]; enc = X.attrs.get("encoding-type")
    assert enc == "csr_matrix", f"expected CSR, got {enc}"
    indptr = X["indptr"][:]
    step = 20_000  # ~5.8e9 nonzeros overall; ~100M per chunk keeps peak RAM < ~4 GB
    for s in range(0, len(cells), step):
        e = min(s + step, len(cells)); a, b = indptr[s], indptr[e]
        d, ix = X["data"][a:b], X["indices"][a:b]
        rid = np.repeat(np.arange(s, e), np.diff(indptr[s:e + 1]))
        sel = rowpos[rid] >= 0
        if not sel.any(): continue
        r, c, v = rowpos[rid[sel]], ix[sel], d[sel]
        tot += np.bincount(r, weights=v, minlength=len(rows))
        k = colmap[c] >= 0
        vals[r[k], colmap[c[k]]] = v[k]
        if (e // step) % 10 == 0 or e == len(cells): print(f"rows {e}/{len(cells)}", flush=True)

cp10k = vals / np.maximum(tot, 1)[:, None] * 1e4
o["row"] = rowpos[pos[o.index].values]
bg_by_gene = {}
res = []
syn_by_site = o[o.cls == "SYN_CONTROL"].groupby("site")
for (cls, allele, tg), d in o[o.gcol >= 0].groupby(["cls", "allele", "target_gene"]):
    j = colmap[d.gcol.iloc[0]]
    x = cp10k[d.row.values, j]
    if tg not in bg_by_gene:
        bg_rows = o.row[o.target_gene != tg].values
        bg_by_gene[tg] = rng.choice(bg_rows, size=min(20000, len(bg_rows)), replace=False)
    y = cp10k[bg_by_gene[tg], j]
    lfc = float(np.log2((x.mean() + 1e-3) / (y.mean() + 1e-3)))
    p = float(mannwhitneyu(x, y, alternative="two-sided").pvalue) if x.size >= 5 else np.nan
    rep_lfc = {}
    for r in (1, 2, 3):
        xr = cp10k[d.row[d.replicate == r].values, j]
        rep_lfc[f"log2FC_rep{r}"] = float(np.log2((xr.mean() + 1e-3) / (y.mean() + 1e-3))) if xr.size else np.nan
    row = dict(cls=cls, allele=allele, target_gene=tg, cells=len(x), mean_cp10k_allele=float(x.mean()),
               mean_cp10k_background=float(y.mean()), frac_bg_cells_expressing=float((y > 0).mean()),
               log2FC_vs_background=lfc, p_vs_background=p, **rep_lfc)
    site = allele.rsplit(":", 1)[0]
    if cls == "PTC_NMD" and site in syn_by_site.groups:
        z = cp10k[syn_by_site.get_group(site).row.values, j]
        row.update(syn_cells=len(z), log2FC_vs_matched_SYN=float(np.log2((x.mean() + 1e-3) / (z.mean() + 1e-3))),
                   p_vs_matched_SYN=float(mannwhitneyu(x, z).pvalue) if len(z) >= 5 and len(x) >= 5 else np.nan)
    res.append(row)
r = pd.DataFrame(res)

def bh(p):
    p = np.asarray(p, float); n = np.isfinite(p).sum(); out_ = np.full(p.shape, np.nan)
    idx = np.where(np.isfinite(p))[0]; o_ = idx[np.argsort(p[idx])]
    q = p[o_] * n / np.arange(1, n + 1); q = np.minimum.accumulate(q[::-1])[::-1]; out_[o_] = np.minimum(q, 1); return out_
r["q_vs_background"] = r.groupby("cls").p_vs_background.transform(bh)
if "p_vs_matched_SYN" in r: r["q_vs_matched_SYN"] = bh(r.p_vs_matched_SYN)
lf = r[["log2FC_rep1", "log2FC_rep2", "log2FC_rep3"]]
r["replicate_sign_consistent"] = (np.sign(lf).nunique(axis=1) == 1) & lf.notna().all(axis=1)
r.to_csv(out / "PEPseq_cis_response.csv", index=False)

syn = r[r.cls == "SYN_CONTROL"]
null_lo, null_hi = syn.log2FC_vs_background.quantile([.025, .975])
summ = {}
for cls, d in r.groupby("cls"):
    summ[cls] = dict(alleles_tested=len(d), median_cells=float(d.cells.median()),
                     median_log2FC=float(d.log2FC_vs_background.median()),
                     n_q_lt_0_05=int((d.q_vs_background < .05).sum()),
                     n_down_q_lt_0_05=int(((d.q_vs_background < .05) & (d.log2FC_vs_background < 0)).sum()),
                     n_outside_SYN_null_95=int(((d.log2FC_vs_background < null_lo) | (d.log2FC_vs_background > null_hi)).sum()),
                     n_replicate_sign_consistent=int(d.replicate_sign_consistent.sum()))
ptc = r[r.cls == "PTC_NMD"]
if "q_vs_matched_SYN" in r:
    summ["PTC_vs_matched_SYN"] = dict(pairs=int(ptc.syn_cells.notna().sum()),
                                      median_log2FC=float(ptc.log2FC_vs_matched_SYN.median()),
                                      n_down_q_lt_0_05=int(((ptc.q_vs_matched_SYN < .05) & (ptc.log2FC_vs_matched_SYN < 0)).sum()))
summ["SYN_null_log2FC_95pct_interval"] = [float(null_lo), float(null_hi)]
summ["target_genes_not_found_in_var"] = int((o.gcol < 0).groupby(o.target_gene).any().sum())
(out / "PEPseq_cis_response_summary.json").write_text(json.dumps(summ, indent=2))
print(json.dumps(summ, indent=1))
