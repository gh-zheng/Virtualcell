"""Audit Martin-Rufino et al. 2023 (GSE215253) GATA1 base-editing Perturb-seq ("perturb_BE_seq").

GEO provides Cell Ranger filtered_feature_bc_matrix.h5 files with Gene Expression + CRISPR Guide
Capture features. Guide features are named only by their 20-nt spacer, so the guide -> intended
base edit mapping is NOT on GEO (it is in the paper's supplementary tables). Edited genotypes are
not measured per cell in these files.

What this script does:
  * QC per replicate h5 (cells, UMIs, genes, guide UMIs)
  * per-cell guide assignment: top guide UMIs >= MIN_UMI and >= MIN_FRAC of guide UMIs
    (a simple, documented heuristic - NOT the authors' calls)
  * locates each spacer (+ NGG/NG PAM agnostic) in the GRCh38 GATA1 locus (Ensembl REST sequence,
    metadata/reference/GRCh38_chrX_48766000_48806000.txt) to separate GATA1-targeting from other guides
  * pseudobulk response per guide vs pooled guides that do not match the GATA1 locus
Run: python -I scripts/audit_gata1.py <DATA_ROOT>
"""
import sys, json, re
from pathlib import Path
import numpy as np, pandas as pd, h5py, scipy.sparse as sp

root = Path(sys.argv[1]); raw, out = root / "raw/Jorge_GATA1", root / "audits"
MIN_UMI, MIN_FRAC = 5, 0.8
REF_START = 48766000  # 1-based start of the fetched GRCh38 chrX window
ref = (root / "metadata/reference/GRCh38_chrX_48766000_48806000.txt").read_text().strip().upper()
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def locate(spacer):
    hits = [(m.start(), "+") for m in re.finditer(f"(?={spacer})", ref)]
    hits += [(m.start(), "-") for m in re.finditer(f"(?={rc(spacer)})", ref)]
    return hits


def load(f):
    with h5py.File(f, "r") as h:
        m = h["matrix"]
        X = sp.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=m["shape"][:]).T.tocsr()
        ft = np.array([x.decode() for x in m["features/feature_type"][:]])
        nm = np.array([x.decode() for x in m["features/name"][:]])
        bc = np.array([x.decode() for x in m["barcodes"][:]])
    return X, ft, nm, bc


files = sorted(raw.glob("GSE215253_perturb_BE_seq_GATA1_rep*_filtered_feature_bc_matrix.h5"),
               key=lambda p: int(re.search(r"rep(\d+)", p.name).group(1)))
qc_rows, assign, pb = [], [], {}
gene_names = None
ctrl_rows = []          # per-cell GEX of cells assigned to guides outside the GATA1 window
ctrl_names = None
for f in files:
    rep = re.search(r"(rep\d+)", f.name).group(1)
    X, ft, nm, bc = load(f)
    gex, gd = ft == "Gene Expression", ft == "CRISPR Guide Capture"
    G, R = X[:, gex], X[:, gd].toarray()
    if gene_names is None:
        gene_names, guide_names = nm[gex], nm[gd]
        ctrl_names = {gname for gname in guide_names if not locate(gname)}
    assert (nm[gd] == guide_names).all()
    umis = np.asarray(G.sum(1)).ravel(); ngen = np.diff(G.indptr)
    gtot = R.sum(1); top = R.argmax(1); topv = R.max(1)
    ok = (topv >= MIN_UMI) & (topv >= MIN_FRAC * np.maximum(gtot, 1))
    qc_rows.append(dict(replicate=rep, cells=X.shape[0], median_umis=float(np.median(umis)),
                        median_genes=float(np.median(ngen)), median_guide_umis=float(np.median(gtot)),
                        cells_no_guide_umi=int((gtot == 0).sum()), cells_single_guide_assigned=int(ok.sum())))
    a = pd.DataFrame(dict(replicate=rep, barcode=bc, guide=np.where(ok, guide_names[top], "unassigned"),
                          umis=umis))
    assign.append(a)
    cidx = np.where(ok & a.guide.isin(ctrl_names).values)[0]
    if len(cidx): ctrl_rows.append(G[cidx])
    # pseudobulk raw sums per (guide, replicate)
    for gname in np.unique(a.guide[ok]):
        idx = np.where(ok & (a.guide.values == gname))[0]
        pb[(gname, rep)] = (np.asarray(G[idx].sum(0)).ravel(), len(idx))
    print(rep, X.shape, flush=True)

qc = pd.DataFrame(qc_rows); qc.to_csv(out / "GATA1_replicate_qc.csv", index=False)
assign = pd.concat(assign)

# ---- guide table ----
gt = pd.DataFrame(dict(spacer=guide_names))
loc = gt.spacer.map(locate)
gt["hits_in_GATA1_window"] = loc.map(len)
gt["chrX_pos_1based"] = loc.map(lambda h: REF_START + h[0][0] if h else np.nan)
gt["strand"] = loc.map(lambda h: h[0][1] if h else "")
gt["in_GATA1_gene_body"] = gt.chrX_pos_1based.between(48783122, 48794311)
cnt = assign[assign.guide != "unassigned"].groupby("guide").size()
gt["cells_assigned"] = gt.spacer.map(cnt).fillna(0).astype(int)
gt["replicates_with_ge5_cells"] = gt.spacer.map(
    assign[assign.guide != "unassigned"].groupby(["guide", "replicate"]).size().ge(5).groupby(level=0).sum()).fillna(0).astype(int)

# ---- response: pseudobulk vs pooled non-GATA1-window guides ----
ctrl = set(gt.spacer[gt.hits_in_GATA1_window == 0])
reps = qc.replicate.tolist()
def pooled(guides, reps_):
    v = [pb[(g, r)][0] for g in guides for r in reps_ if (g, r) in pb]
    return np.sum(v, 0) if v else None
cpm = lambda v: v / v.sum() * 1e6
ctrl_all = pooled(ctrl, reps)
expr = cpm(ctrl_all) >= 10 if ctrl_all is not None else None
half_a, half_b = reps[0::2], reps[1::2]
ca, cb = pooled(ctrl, half_a), pooled(ctrl, half_b)
l2, rr = [], []
for g in gt.spacer:
    if ctrl_all is None or g in ctrl: l2.append(np.nan); rr.append(np.nan); continue
    v = pooled([g], reps)
    if v is None: l2.append(np.nan); rr.append(np.nan); continue
    lf = np.log2(cpm(v)[expr] + 1) - np.log2(cpm(ctrl_all)[expr] + 1)
    l2.append(float(np.linalg.norm(lf)))
    va, vb = pooled([g], half_a), pooled([g], half_b)
    if va is None or vb is None: rr.append(np.nan); continue
    la = np.log2(cpm(va)[expr] + 1) - np.log2(cpm(ca)[expr] + 1)
    lb = np.log2(cpm(vb)[expr] + 1) - np.log2(cpm(cb)[expr] + 1)
    rr.append(float(np.corrcoef(la, lb)[0, 1]))
gt["logFC_L2_vs_nonGATA1_guides"], gt["half_split_logFC_r"] = l2, rr
gt.to_csv(out / "GATA1_guide_table.csv", index=False)

# ---- cell-count-matched null ----
# L2 of a pseudobulk logFC shrinks with cell number, so each guide is compared with random
# subsets of control-guide cells of the SAME size (vs the remaining control cells).
C = sp.vstack(ctrl_rows).tocsr(); nC = C.shape[0]
rng = np.random.default_rng(0); N_DRAW = 50
null_cache = {}
def null_L2(n):
    if n not in null_cache:
        vals = []
        for _ in range(N_DRAW):
            pick = np.zeros(nC, bool); pick[rng.choice(nC, size=min(n, nC // 2), replace=False)] = True
            a_ = np.asarray(C[pick].sum(0)).ravel(); b_ = np.asarray(C[~pick].sum(0)).ravel()
            vals.append(np.linalg.norm(np.log2(cpm(a_)[expr] + 1) - np.log2(cpm(b_)[expr] + 1)))
        null_cache[n] = (float(np.mean(vals)), float(np.std(vals, ddof=1)))
    return null_cache[n]
bins = lambda n: int(min(max(10, round(n / 10) * 10), nC // 2))   # reuse nulls for similar n
mu_sd = gt.cells_assigned.map(lambda n: null_L2(bins(n)) if n >= 10 else (np.nan, np.nan))
gt["null_L2_mean"] = [m for m, s_ in mu_sd]; gt["null_L2_sd"] = [s_ for m, s_ in mu_sd]
gt["L2_z_vs_count_matched_null"] = (gt.logFC_L2_vs_nonGATA1_guides - gt.null_L2_mean) / gt.null_L2_sd
gt.to_csv(out / "GATA1_guide_table.csv", index=False)
tg = gt[gt.hits_in_GATA1_window > 0]
summary = dict(
    dataset="GATA1_base_editing", accession="GSE215253", replicate_files=len(files),
    cells_total=int(qc.cells.sum()), cells_single_guide_assigned=int(qc.cells_single_guide_assigned.sum()),
    genes=int(len(gene_names)), guides=int(len(guide_names)),
    guides_matching_GATA1_window=int(len(tg)), guides_in_GATA1_gene_body=int(gt.in_GATA1_gene_body.sum()),
    guides_not_in_window=int(len(ctrl)),
    median_cells_per_GATA1_guide=float(tg.cells_assigned.median()),
    assignment_rule=f"top guide UMIs >= {MIN_UMI} and >= {MIN_FRAC:.0%} of guide UMIs (heuristic)",
    control_cells=int(nC), null="per-guide random control-cell subsets of equal size (50 draws)",
    GATA1_guides_tested=int(tg.L2_z_vs_count_matched_null.notna().sum()),
    GATA1_guides_z_gt_3=int((tg.L2_z_vs_count_matched_null > 3).sum()),
    GATA1_guides_z_gt_5=int((tg.L2_z_vs_count_matched_null > 5).sum()),
    spearman_rawL2_vs_cells=float(tg[["logFC_L2_vs_nonGATA1_guides", "cells_assigned"]].corr("spearman").iloc[0, 1]),
    spearman_z_vs_cells=float(tg[["L2_z_vs_count_matched_null", "cells_assigned"]].corr("spearman").iloc[0, 1]),
    median_half_split_r_z_gt_5=float(tg.half_split_logFC_r[tg.L2_z_vs_count_matched_null > 5].median()),
    median_half_split_r_GATA1_guides=float(tg.half_split_logFC_r.median()),
    genotype_evidence="guide spacer identity only; intended base edit per guide not in GEO files; no per-cell genotyping",
    genome_build="GRCh38 (10x feature genome field)",
)
(out / "GATA1_summary.json").write_text(json.dumps(summary, indent=2, default=int))
print(json.dumps(summary, indent=1, default=int))
