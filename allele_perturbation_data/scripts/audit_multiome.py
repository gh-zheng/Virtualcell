"""Audit paired RNA+ATAC CRISPR datasets from processed GEO files.

GSE274113 (Perturb-multiome, primary CD34+-derived erythroid cultures; TF knockout guides)
  * GSE274113_annotated_metadata.csv.gz : per-cell guide, target, replicate, timepoint, RNA + ATAC counts
  * GSE274113_repN_filtered_feature_bc_matrix.h5 : 10x ARC (Gene Expression + Peaks) per replicate
  * GSE274113_filtered_feature_bc_matrix_N.h5    : Gene Expression + CRISPR Guide Capture per replicate
GSE288996 (CRISPR + RNA + ATAC in one cell; K562 DMSO/dasatinib + iPSC)
  * per-sample RNA / ATAC barcodes, features, matrix, guideRNA list
Run: python -I scripts/audit_multiome.py <DATA_ROOT>
"""
import sys, json, re, gzip, hashlib
from pathlib import Path
import numpy as np, pandas as pd, h5py

root = Path(sys.argv[1]); out = root / "audits"; res = {}

# ------------------------- GSE274113 -------------------------
pm = root / "raw/PerturbMultiome"
md = pd.read_csv(pm / "GSE274113_annotated_metadata.csv.gz", low_memory=False)
md = md.rename(columns={"Unnamed: 0": "cell"}).dropna(subset=["cell"])
md["is_NT"] = md.target.eq("NT")
per_target = md.groupby("target").agg(cells=("cell", "size"), guides=("perturbation", "nunique"),
                                      replicates=("replicate", "nunique")).sort_values("cells", ascending=False)
per_target.to_csv(out / "PerturbMultiome_cells_per_target.csv")
per_guide = md.groupby(["target", "perturbation_name", "perturbation"]).size().rename("cells").reset_index()
per_guide.to_csv(out / "PerturbMultiome_cells_per_guide.csv", index=False)
pd.crosstab(md.target, md.Timepoint).to_csv(out / "PerturbMultiome_target_by_timepoint.csv")
pd.crosstab(md.target, md.annotation_simplified).to_csv(out / "PerturbMultiome_target_by_celltype.csv")

# matrix-level checks where the h5 files exist
h5rows = []
for f in sorted(pm.glob("GSE274113_rep*_filtered_feature_bc_matrix.h5")):
    rep = re.search(r"_(rep\d+)_", f.name).group(1)
    with h5py.File(f, "r") as h:
        m = h["matrix"]; ft = pd.Series([x.decode() for x in m["features/feature_type"][:]])
        bc = set(f"{rep}_{x.decode()}" for x in m["barcodes"][:])
        shape = m["shape"][:]
    g = pm / f"GSE274113_filtered_feature_bc_matrix_{rep[3:]}.h5"
    gbc = None
    if g.exists():
        with h5py.File(g, "r") as h:
            gbc = set(f"{rep}_{x.decode()}" for x in h["matrix/barcodes"][:])
    ann = set(md.cell[md.replicate == rep])
    h5rows.append(dict(replicate=rep, arc_barcodes=int(shape[1]), gex_features=int((ft == "Gene Expression").sum()),
                       peak_features=int((ft == "Peaks").sum()),
                       guide_h5_barcodes=len(gbc) if gbc is not None else None,
                       arc_and_guide_shared=len(bc & gbc) if gbc is not None else None,
                       annotated_cells=len(ann), annotated_in_arc=len(ann & bc)))
h5t = pd.DataFrame(h5rows); h5t.to_csv(out / "PerturbMultiome_barcode_pairing.csv", index=False)
res["PerturbMultiome"] = dict(
    accession="GSE274113", annotated_cells=len(md), targets_incl_NT=int(md.target.nunique()),
    TF_targets=int(md.target[~md.is_NT].nunique()), guides=int(md.perturbation.nunique()),
    NT_cells=int(md.is_NT.sum()), replicates=int(md.replicate.nunique()), timepoints=sorted(md.Timepoint.unique()),
    median_cells_per_guide=float(per_guide.cells.median()),
    median_nCount_RNA=float(md.nCount_RNA.median()), median_nFeature_RNA=float(md.nFeature_RNA.median()),
    median_nCount_atac=float(md.nCount_atac.median()), median_nFeature_atac=float(md.nFeature_atac.median()),
    cells_with_RNA_and_ATAC_counts=int(((md.nCount_RNA > 0) & (md.nCount_atac > 0)).sum()),
    arc_h5_files_checked=len(h5t),
    peaks_per_replicate_median=float(h5t.peak_features.median()) if len(h5t) else None,
    annotated_cells_found_in_arc_h5=int(h5t.annotated_in_arc.sum()) if len(h5t) else None,
    perturbation_granularity="CRISPR guide -> TF gene-level perturbation (no allele information)",
)

# ------------------------- GSE288996 -------------------------
ca = root / "raw/CAT_ATAC"
samples = sorted({re.sub(r"_(RNA|ATAC|GEX)(_\d)?_.*$|_guideRNA.*$", "", f.name.split("_", 1)[1])
                  for f in ca.glob("GSM*")})
rows = []
def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""): h.update(b)
    return h.hexdigest()
for f in sorted(ca.glob("GSM*barcodes.tsv.gz")):
    rows.append(dict(file=f.name, barcodes=sum(1 for _ in gzip.open(f, "rt"))))
bct = pd.DataFrame(rows)
pairs = []
for r in bct.file:
    if "_RNA_" in r or "_GEX_" in r:
        key = r.split("_", 1)[1].replace("_RNA_", "_ATAC_").replace("_GEX_", "_ATAC_")
        atac = [x for x in bct.file if x.split("_", 1)[1] == key]
        if atac:
            a = set(gzip.open(ca / atac[0], "rt").read().split()); b = set(gzip.open(ca / r, "rt").read().split())
            pairs.append(dict(rna=r, atac=atac[0], rna_barcodes=len(b), atac_barcodes=len(a), shared=len(a & b)))
pt = pd.DataFrame(pairs); pt.to_csv(out / "CAT_ATAC_barcode_pairing.csv", index=False)
dup = None
a, b = ca / "GSM8780553_iPSC_ATAC_matrix.mtx.gz", ca / "GSM8780554_iPSC_GEX_matrix.mtx.gz"
if a.exists() and b.exists():
    dup = md5(a) == md5(b)
guides = {f.name: gzip.open(f, "rt").read().split() for f in ca.glob("GSM*guideRNA*.txt.gz")}
feat = {}
for f in ca.glob("GSM*features.tsv.gz"):
    d = pd.read_csv(f, sep="\t", header=None)
    feat[f.name] = d[2].value_counts().to_dict() if d.shape[1] > 2 else {"n": len(d)}
# guide files: whitespace tokens alternate UMI-count / guide-name (library-level totals, not per cell)
def guide_names(tokens):
    names = [t for t in tokens if not t.isdigit()]
    return names if names else tokens[1::2]
k562 = {k: guide_names(v) for k, v in guides.items() if "K562" in k}
k562_guides = sorted(set(sum(k562.values(), [])))
k562_genes = sorted({g.rsplit("_", 1)[0] for g in k562_guides if not g.startswith("NTC")})
res["CAT_ATAC_counts"] = dict(
    cells_total=int(pt.rna_barcodes.sum()) if len(pt) else None,
    cells_by_sample=dict(zip(pt.rna, pt.rna_barcodes)) if len(pt) else {},
    k562_guides=len(k562_guides), k562_target_genes=len(k562_genes),
    k562_NTC_guides=len([g for g in k562_guides if g.startswith("NTC")]),
    k562_target_gene_list=k562_genes,
    per_cell_guide_assignment_in_GEO_processed_files=False,
    guide_file_content="library-level UMI totals per guide (count/name pairs), no cell barcodes",
)
res["CAT_ATAC"] = dict(
    accession="GSE288996", barcode_pairs=pairs, guide_files={k: v[:12] for k, v in guides.items()},
    guide_file_token_counts={k: len(v) for k, v in guides.items()},
    feature_types_per_file=feat,
    iPSC_ATAC_and_GEX_matrix_identical_md5=dup,
    note=("ATAC and GEX/RNA matrix files share byte sizes; if md5-identical, the 'ATAC_matrix' upload is the "
          "same combined matrix as the RNA one (features.tsv holds both feature types)"),
)
(out / "Multiome_summary.json").write_text(json.dumps(res, indent=2, default=str))
print(json.dumps(res, indent=1, default=str)[:6000])
