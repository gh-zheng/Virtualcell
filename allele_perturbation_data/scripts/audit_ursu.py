"""Audit Ursu et al. 2022 (GSE161824) KRAS / TP53 variant Perturb-seq in A549.

Perturbations are lentiviral ORF overexpression of protein variants (labels like G12D) on top of the
endogenous locus - protein-level substitutions, not endogenous DNA edits. Variant per cell is from
the ORF barcode ('variants2cell'); exact cDNA nucleotide changes are not in these files.

Single streaming pass over the raw MatrixMarket file (cells x genes) accumulates:
  * per-cell UMI totals and detected genes (QC)
  * per-(variant, replicate-half) pseudobulk raw sums over all genes
Response metrics (per variant, vs WT ORF cells):
  * L2 norm of log2 pseudobulk CPM fold-change over expressed genes
  * replicate-half reproducibility: Pearson r of logFC computed in even- vs odd-numbered batches
  * empirical null from synonymous variants (X#X labels) = negative controls
Run: python -I scripts/audit_ursu.py <DATA_ROOT> [KRAS TP53]
"""
import sys, json, gzip
from pathlib import Path
import numpy as np, pandas as pd

root = Path(sys.argv[1]); genes_to_run = sys.argv[2:] or ["KRAS", "TP53"]
raw, out = root / "raw/Ursu_KRAS_TP53", root / "audits"
out.mkdir(exist_ok=True)
CHUNK = 20_000_000


def classify(v):
    if v in ("unassigned", "multiple"): return v
    if v == "WT": return "WT"
    aa = [p for p in v.split(",")]
    if len(aa) > 1: return "multi_variant_ORF"
    if v[0] == v[-1] and v[1:-1].isdigit(): return "synonymous"
    return "missense_or_other"


def run(gene):
    pre = raw / f"GSE161824_A549_{gene}"
    v2c = pd.read_csv(f"{pre}.variants2cell.csv.gz", sep="\t", low_memory=False)
    cells = pd.read_csv(f"{pre}.rawcounts.cells.csv.gz", header=None)[0]
    genes = pd.read_csv(f"{pre}.rawcounts.genes.csv.gz", header=None)[0]
    proc = set(pd.read_csv(f"{pre}.processed.cells.csv.gz", header=None)[0])
    v2c = v2c.set_index("cell").reindex(cells)
    lab = v2c["variant"].fillna("unassigned").astype(str)
    lab_detail = v2c["variant.detailed_multi"].fillna("unassigned").astype(str)
    cls = lab.map(classify)
    batch = v2c["batch"].fillna(-1).astype(int)
    qc_pass = cells.isin(proc).values

    # groups: single-variant cells that pass the authors' QC
    use = qc_pass & ~lab.isin(["unassigned", "multiple"]).values
    variants = sorted(lab[use].unique())
    vidx = {v: i for i, v in enumerate(variants)}
    half = (batch.values % 2)  # even / odd batches = two replicate halves
    grp = np.full(len(cells), -1)
    grp[use] = np.array([vidx[v] for v in lab[use]]) * 2 + half[use]
    sums = np.zeros((len(variants) * 2, len(genes)), dtype=np.float64)
    umis = np.zeros(len(cells)); ngenes = np.zeros(len(cells))

    with gzip.open(f"{pre}.rawcounts.matrix.mtx.gz", "rt") as fh:
        line = fh.readline()
        while line.startswith("%"): line = fh.readline()
        nr, nc, nnz = map(int, line.split())
        assert nr == len(cells) and nc == len(genes), (nr, nc)
        reader = pd.read_csv(fh, sep=" ", header=None, names=["r", "c", "x"],
                             dtype={"r": np.int32, "c": np.int32, "x": np.float32},
                             chunksize=CHUNK, engine="c")
        for ch in reader:
            r, c, x = ch.r.values - 1, ch.c.values - 1, ch.x.values
            umis += np.bincount(r, weights=x, minlength=nr)
            ngenes += np.bincount(r, minlength=nr)
            g = grp[r]; k = g >= 0
            if k.any():
                flat = g[k].astype(np.int64) * nc + c[k]
                sums += np.bincount(flat, weights=x[k], minlength=sums.size).reshape(sums.shape)
            print(f"  {gene}: {r.max()+1} rows seen", flush=True)

    # ---------- QC ----------
    qc = dict(dataset=f"Ursu_{gene}", accession="GSE161824", modality="scRNA (10x 3')",
              cells_total=int(nr), cells_qc_pass_author=int(qc_pass.sum()), genes=int(nc), nnz=int(nnz),
              sparsity=round(1 - nnz / (nr * nc), 4),
              median_umis_all=float(np.median(umis)), median_umis_qc=float(np.median(umis[qc_pass])),
              median_genes_qc=float(np.median(ngenes[qc_pass])),
              batches=int(batch[batch >= 0].nunique()),
              label_counts_all=cls.value_counts().to_dict(),
              label_counts_qc=cls[qc_pass].value_counts().to_dict())

    # ---------- per-variant table + response ----------
    tot = sums.reshape(len(variants), 2, nc)
    both = tot.sum(1)
    cpm = lambda m: m / m.sum(-1, keepdims=True) * 1e6
    wt = vidx["WT"]
    expressed = cpm(both)[wt] >= 10
    lfc = lambda a, b: np.log2(cpm(a)[..., expressed] + 1) - np.log2(cpm(b)[..., expressed] + 1)
    full = lfc(both, both[[wt]])
    h0, h1 = lfc(tot[:, 0], tot[[wt], 0]), lfc(tot[:, 1], tot[[wt], 1])
    n_cells = pd.Series(lab[use]).value_counts()
    n_half = pd.crosstab(lab[use].values, half[use])
    rows = []
    for v, i in vidx.items():
        r = np.corrcoef(h0[i], h1[i])[0, 1] if v != "WT" else np.nan
        rows.append(dict(gene=gene, variant_label=v, label_class=classify(v),
                         cells_qc=int(n_cells.get(v, 0)), cells_even_batches=int(n_half.loc[v].get(0, 0)),
                         cells_odd_batches=int(n_half.loc[v].get(1, 0)),
                         logFC_L2_vs_WT=float(np.linalg.norm(full[i])) if v != "WT" else 0.0,
                         half_split_logFC_r=float(r)))
    t = pd.DataFrame(rows)
    syn = t[t.label_class == "synonymous"]
    thr = syn.logFC_L2_vs_WT.quantile(0.95) if len(syn) else np.nan
    t["exceeds_syn95_L2"] = t.logFC_L2_vs_WT > thr
    t.to_csv(out / f"Ursu_{gene}_variant_response.csv", index=False)
    mis = t[t.label_class == "missense_or_other"]
    qc.update(single_variant_labels=len(variants) - 1, synonymous_labels=len(syn),
              missense_or_other_labels=len(mis),
              median_cells_per_variant=float(t[t.variant_label != "WT"].cells_qc.median()),
              wt_cells=int(n_cells.get("WT", 0)), expressed_genes_used=int(expressed.sum()),
              syn_L2_95pct=float(thr), missense_exceeding_syn95=int(mis.exceeds_syn95_L2.sum()),
              median_half_split_r_missense=float(mis.half_split_logFC_r.median()),
              median_half_split_r_synonymous=float(syn.half_split_logFC_r.median()))
    return qc


res = [run(g) for g in genes_to_run]
(out / "Ursu_summary.json").write_text(json.dumps(res, indent=2, default=int))
print(json.dumps(res, indent=1, default=int))
