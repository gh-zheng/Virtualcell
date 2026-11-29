"""Convert Ursu et al. 2022 (GSE161824) KRAS / TP53 variant Perturb-seq to schema v1.

Source facts (verified in audits/): MatrixMarket coordinate integer, CELLS x GENES (not 10x
orientation); gene symbols only; 'variants2cell.csv.gz' is TAB-separated; variants are lentiviral ORFs
expressed on top of the endogenous gene (protein-level labels; no nucleotide alleles, no per-cell genotype).

Output: <OUT>/ursu2022_<gene>/{rna.h5ad, cells.parquet, interventions.parquet, cell_interventions.parquet,
        variants.parquet (empty by design), features_rna.parquet, controls.parquet, dataset.yaml, validation.json}

Usage: python -I scripts/standardize/convert_ursu.py <DATA_ROOT> <OUT_ROOT> [--genes KRAS TP53] [--max-rows N]
--max-rows converts only the first N cells (test mode; output marked as subset).
"""
import argparse
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).parent))
import common as C  # noqa: E402

CHUNK_LINES = 20_000_000
DOI = "10.1038/s41587-021-01160-7"


def stream_mtx_rows(path: Path, n_rows_limit: int | None, stats: C.MatrixStats, writer_append):
    """Stream a row-sorted cells x genes MatrixMarket file into CSR row blocks."""
    with gzip.open(path, "rt") as fh:
        line = fh.readline()
        while line.startswith("%"):
            line = fh.readline()
        nr, nc, nnz = map(int, line.split())
        limit = nr if n_rows_limit is None else min(nr, n_rows_limit)
        done = 0  # rows already emitted
        carry = None
        last_row = -1
        reader = pd.read_csv(fh, sep=" ", header=None, names=["r", "c", "x"],
                             dtype={"r": np.int64, "c": np.int64, "x": np.float64}, chunksize=CHUNK_LINES, engine="c")
        for ch in reader:
            r, c, x = ch.r.to_numpy() - 1, ch.c.to_numpy() - 1, ch.x.to_numpy()
            if r.size and (r[0] < last_row or np.any(np.diff(r) < 0)):
                raise RuntimeError("MatrixMarket file is not row-sorted; streaming conversion not possible")
            last_row = int(r[-1]) if r.size else last_row
            if carry is not None:
                r, c, x = np.concatenate([carry[0], r]), np.concatenate([carry[1], c]), np.concatenate([carry[2], x])
            # rows < r[-1] are complete; keep the last (possibly partial) row for the next chunk
            upto = min(int(r[-1]), limit)
            k = np.searchsorted(r, upto, side="left")
            if upto > done:
                blk = sp.csr_matrix((x[:k], (r[:k] - done, c[:k])), shape=(upto - done, nc))
                writer_append(C.to_count_block(blk, stats))
                done = upto
            carry = (r[k:], c[k:], x[k:])
            if done >= limit:
                break
        if done < limit:  # final rows (including trailing empty rows)
            r, c, x = carry if carry is not None else (np.zeros(0, int), np.zeros(0, int), np.zeros(0))
            keep = r < limit
            blk = sp.csr_matrix((x[keep], (r[keep] - done, c[keep])), shape=(limit - done, nc))
            writer_append(C.to_count_block(blk, stats))
            done = limit
    return nr, nc, nnz, done


def classify(label: str) -> str:
    if label in ("unassigned", "multiple"):
        return label
    if label == "WT":
        return "WT"
    if "," in label:
        return "multiple"
    core = label[1:-1]
    if label[0] == label[-1] and core.isdigit():
        return "synonymous"
    if core.isdigit():
        return "single_substitution"
    return "multi_substitution_construct"


def convert(gene: str, root: Path, out_root: Path, max_rows: int | None):
    T = C.Timer()
    ds = f"ursu2022_{gene.lower()}"
    out = out_root / ds
    out.mkdir(parents=True, exist_ok=True)
    pre = f"raw/Ursu_KRAS_TP53/GSE161824_A549_{gene}"
    files = {k: f"{pre}.{k}" for k in ["rawcounts.matrix.mtx.gz", "rawcounts.cells.csv.gz", "rawcounts.genes.csv.gz",
                                         "variants2cell.csv.gz", "processed.cells.csv.gz", "processed.cells.metadata.csv.gz"]}
    C.log(f"{ds}: reading metadata")
    cells_src = pd.read_csv(root / files["rawcounts.cells.csv.gz"], header=None)[0].astype(str)
    genes_src = pd.read_csv(root / files["rawcounts.genes.csv.gz"], header=None)[0].astype(str)
    v2c = pd.read_csv(root / files["variants2cell.csv.gz"], sep="\t", low_memory=False)
    proc = set(pd.read_csv(root / files["processed.cells.csv.gz"], header=None)[0].astype(str))
    pmeta = pd.read_csv(root / files["processed.cells.metadata.csv.gz"],
                        usecols=["cell", "percent_mito", "n_counts_original", "louvain", "phase.multi"]).set_index("cell")
    label_cols = list(v2c.columns[v2c.columns.get_loc("n_counts") + 1: v2c.columns.get_loc("variant")])

    # ---------------- matrix ----------------
    n_limit = max_rows
    stats = C.MatrixStats()
    writer = C.StreamingH5adWriter(out / "rna.h5ad", n_cols=len(genes_src))
    try:
        nr, nc, nnz_hdr, n_done = stream_mtx_rows(root / files["rawcounts.matrix.mtx.gz"], n_limit, stats, writer.append)
        assert nr == len(cells_src) and nc == len(genes_src), "matrix header vs cells/genes files"
        cells = cells_src.iloc[:n_done].reset_index(drop=True)
        batch_from_bc = cells.str.extract(r"-1-(\d+)$")[0]
        v = v2c.set_index("cell").reindex(cells)
        if v["variant"].isna().any():
            raise ValueError(f"{int(v['variant'].isna().sum())} cells lack a variants2cell row")
        batch_src = v["batch"].astype(int).astype(str)
        if not (batch_from_bc == batch_src.values).all():
            raise ValueError("barcode batch suffix disagrees with variants2cell batch")
        sample_ids = ("channel" + batch_src).values
        cell_ids = C.make_cell_ids(ds, sample_ids, cells.values)
        C.assert_unique(cell_ids, "cell_id")
        feat = genes_src.copy()
        dup = feat.duplicated(keep=False)
        feature_ids = feat.where(~dup, feat + "#" + feat.groupby(feat).cumcount().add(1).astype(str))
        C.assert_unique(feature_ids, "feature_id")
        obs = pd.DataFrame({"sample_id": pd.Categorical(sample_ids), "source_cell_id": cells.values}, index=pd.Index(cell_ids, name="cell_id"))
        var = pd.DataFrame({"source_feature_id": genes_src.values}, index=pd.Index(feature_ids.values, name="feature_id"))
        writer.close(obs, var, uns={"schema_version": C.SCHEMA_VERSION, "dataset_id": ds, "count_unit": "UMI",
                                    "X_semantics": "raw UMI counts, source orientation cells x genes"})
    except BaseException:
        writer.abort()
        raise
    src_stats = stats.summary()
    C.log(f"{ds}: matrix written {src_stats['shape']} nnz={src_stats['nnz']} ({T.s()} s)")

    # ---------------- cells ----------------
    lab = v["variant"].astype(str).values
    state = np.where(lab == "unassigned", "none", np.where(lab == "multiple", "multiple", "single"))
    det = v["variant.detailed_multi"].astype(str).values
    n_int = np.array([0 if s == "none" else len(d.split(",")) if s == "multiple" else 1 for s, d in zip(state, det)])
    in_proc = cells.isin(proc).values
    pm = pmeta.reindex(cells)
    cells_df = pd.DataFrame({
        "cell_id": cell_ids, "source_cell_id": cells.values, "dataset_id": ds, "sample_id": sample_ids,
        "library_id": sample_ids, "lane_id": None, "replicate_id": None, "batch_id": batch_src.values,
        "donor_id": None, "cell_line": "A549", "cell_type": None, "cell_type_source": None,
        "timepoint_value": np.nan, "timepoint_unit": None, "treatment": None, "dose": np.nan, "dose_unit": None,
        "condition_source": None, "has_rna": True, "has_atac": False, "has_adt": False,
        "qc_pass": pd.array([pd.NA] * len(cells), dtype="boolean"),
        "qc_reason": "source provides no pure QC flag; see src_in_author_processed_subset (includes per-variant downsampling)",
        "assignment_state": state, "n_interventions": n_int.astype(np.int64),
        "source_file": files["variants2cell.csv.gz"],
        "src_variant": lab, "src_variant_detailed_multi": det,
        "src_n_counts": v["n_counts"].astype(float).values,
        "src_in_author_processed_subset": in_proc,
        "src_percent_mito": pm["percent_mito"].values, "src_louvain": pm["louvain"].astype("string").values,
        "src_phase_multi": pm["phase.multi"].astype("string").values,
    })

    # ---------------- interventions ----------------
    rows = []
    for L in label_cols:
        k = classify(L)
        ctrl = "wt_orf" if k == "WT" else "synonymous_orf" if k == "synonymous" else "none"
        rows.append(dict(intervention_id=f"{ds}:orf:{L}", dataset_id=ds, source_intervention_label=L,
                         intervention_type="orf_overexpression", target_granularity="protein_variant",
                         evidence_level="construct_variant", causal_design="experimental_expression",
                         target_gene_source=gene, target_gene_ensembl=None, guide_id=None, guide_spacer=None,
                         pegRNA_id=None, intended_variant_id=None, protein_change=None if k == "WT" else L,
                         construct_id=f"{gene}_{L}_ORF", is_control=ctrl != "none", control_type=ctrl,
                         protocol="lentiviral ORF library with ORF barcode; expressed on top of endogenous gene",
                         publication_reference=DOI, src_label_class=k))
    inter = pd.DataFrame(rows)

    # ---------------- cell_interventions ----------------
    lab_idx = {L: i for i, L in enumerate(label_cols)}
    counts = v[label_cols].to_numpy(dtype=float)
    ci = []
    for i, (s, l1, dm) in enumerate(zip(state, lab, det)):
        if s == "single":
            ci.append((cell_ids[i], l1, True, False, counts[i, lab_idx[l1]], l1))
        elif s == "multiple":
            for L in dm.split(","):
                if L not in lab_idx:
                    raise ValueError(f"multi label component '{L}' not a variant column")
                ci.append((cell_ids[i], L, False, True, counts[i, lab_idx[L]], dm))
    ci = pd.DataFrame(ci, columns=["cell_id", "label", "is_primary", "is_ambiguous", "guide_umi", "raw_label"])
    ci_df = pd.DataFrame({
        "cell_id": ci.cell_id, "intervention_id": ds + ":orf:" + ci.label,
        "assignment_method": "author variants2cell (ORF barcode)", "assignment_evidence": "orf_barcode_detected",
        "evidence_level": "construct_variant", "assignment_confidence": np.nan,
        "guide_umi": pd.array(np.round(ci.guide_umi).astype("int64")), "is_primary": ci.is_primary,
        "is_ambiguous": ci.is_ambiguous, "raw_label": ci.raw_label, "source_file": files["variants2cell.csv.gz"]})

    # ---------------- features / variants / controls ----------------
    feats = pd.DataFrame({"feature_id": feature_ids.values, "source_feature_id": genes_src.values,
                          "symbol_source": genes_src.values, "ensembl_id_versioned": None, "ensembl_id": None,
                          "id_mapping_status": "not_attempted", "assay_coverage": "whole_transcriptome",
                          "feature_type_source": "Gene Expression", "source_order": np.arange(len(genes_src), dtype=np.int64)})
    variants = pd.DataFrame({c: pd.Series(dtype="object") for c in C.SCHEMA["tables"]["variants"]["columns"]})
    variants["pos_1based"] = variants["pos_1based"].astype("int64")
    single_lab = pd.Series(lab[state == "single"])
    cls_single = single_lab.map(classify)
    controls = pd.DataFrame([
        dict(control_group_id=f"{ds}:ctrl:wt_orf", dataset_id=ds, control_type="wt_orf",
             control_intervention_ids=f"{ds}:orf:WT", context_keys="cell_line=A549; batch_id (10x channel)",
             eligible_intervention_scope="all ORF variant labels of this gene", matching_variables="batch_id",
             n_cells=int((single_lab == "WT").sum()),
             compatibility_notes="WT ORF overexpressed on top of endogenous gene; small group",
             confounders="ORF expression level; barcode detection depth"),
        dict(control_group_id=f"{ds}:ctrl:synonymous_orf", dataset_id=ds, control_type="synonymous_orf",
             control_intervention_ids=";".join(inter.intervention_id[inter.control_type == "synonymous_orf"]),
             context_keys="cell_line=A549; batch_id", eligible_intervention_scope="all ORF variant labels of this gene",
             matching_variables="batch_id", n_cells=int((cls_single == "synonymous").sum()),
             compatibility_notes="synonymous ORFs differ from WT ORF only silently; not equivalent to an unperturbed cell",
             confounders="ORF expression level")])

    tables = {
        "cells.parquet": C.write_parquet(cells_df, out / "cells.parquet", "cells"),
        "interventions.parquet": C.write_parquet(inter, out / "interventions.parquet", "interventions"),
        "cell_interventions.parquet": C.write_parquet(ci_df, out / "cell_interventions.parquet", "cell_interventions"),
        "variants.parquet": C.write_parquet(variants, out / "variants.parquet", "variants"),
        "features_rna.parquet": C.write_parquet(feats, out / "features_rna.parquet", "features_rna"),
        "controls.parquet": C.write_parquet(controls, out / "controls.parquet", "controls"),
    }

    # ---------------- validation ----------------
    written = C.h5ad_matrix_stats(out / "rna.h5ad")
    errs = C.compare_stats(src_stats, written)
    if max_rows is None and (src_stats["shape"][0] != nr or src_stats["nnz"] != nnz_hdr):
        errs.append(f"full conversion mismatch vs MatrixMarket header: rows {nr}, nnz {nnz_hdr}")
    import anndata as ad
    a = ad.read_h5ad(out / "rna.h5ad", backed="r")
    if list(a.obs_names) != list(cell_ids) or list(a.var_names) != list(feature_ids):
        errs.append("obs/var names in written h5ad differ from cells/features tables")
    a.file.close()
    ci_cov = pd.Index(ci_df.cell_id.unique()).isin(cell_ids).mean() if len(ci_df) else 1.0
    if ci_cov < 1:
        errs.append("cell_interventions references unknown cell_ids")
    missing_inter = set(ci_df.intervention_id) - set(inter.intervention_id)
    if missing_inter:
        errs.append(f"cell_interventions references unknown interventions: {list(missing_inter)[:5]}")
    validation = {
        "dataset_id": ds, "schema_version": C.SCHEMA_VERSION, "subset_mode": max_rows is not None,
        "status": "validated" if not errs else "failed", "errors": errs,
        "matrix": {"source_stream": src_stats, "written": written, "source_header": {"rows": nr, "cols": nc, "nnz": nnz_hdr}},
        "joins": {"cells_with_variants2cell_row": int(len(cells)), "cells_total": int(len(cells)),
                  "author_processed_subset_cells_in_scope": int(in_proc.sum()),
                  "author_processed_metadata_rows_matched": int(pm["percent_mito"].notna().sum()),
                  "cell_interventions_cell_coverage": float(ci_cov)},
        "labels": {"assignment_state": pd.Series(state).value_counts().to_dict(),
                   "single_label_classes": cls_single.value_counts().to_dict(),
                   "interventions": int(len(inter)), "cell_intervention_rows": int(len(ci_df)),
                   "ambiguous_rows": int(ci_df.is_ambiguous.sum())},
        "features": {"n": int(len(feats)), "duplicated_symbols_suffixed": int(dup.sum()), "ensembl_mapping": "not_attempted"},
        "tables": tables, "runtime_s": T.s(), "peak_rss_gb": C.peak_rss_gb(),
    }
    prov = C.provenance_lookup(root)
    dataset = {
        "dataset_id": ds, "schema_version": C.SCHEMA_VERSION, "title": f"Ursu et al. 2022 {gene} variant Perturb-seq (A549)",
        "source_accessions": ["GSE161824"], "publication_doi": DOI,
        "source_files": [C.source_record(root, f, prov) for f in files.values()],
        "modalities": {"rna": {"file": "rna.h5ad", "count_unit": "UMI", "assay": "10x Chromium 3' scRNA-seq",
                               "assay_coverage": "whole_transcriptome", "feature_ids": "gene symbol (source)",
                               "orientation_source": "cells x genes MatrixMarket"}},
        "genome_build": None, "genome_build_confidence": "unknown",
        "perturbation_semantics": {"intervention_type": "orf_overexpression", "target_granularity": "protein_variant",
                                   "evidence_level": "construct_variant",
                                   "note": "ORF variants expressed on top of endogenous gene; protein labels do not define unique DNA alleles"},
        "cell_genotypes": "absent - no per-cell genomic genotype measured",
        "variants": "empty by design - no nucleotide-level alleles in source",
        "transformations": ["MatrixMarket (1-based, cells x genes, row-sorted) streamed to CSR int32 without value change",
                            "cell_id = dataset|channel<batch>|barcode",
                            "duplicate gene symbols (if any) suffixed '#k' in feature_id; source symbol kept"],
        "filters": "none (all raw cells retained); author processed subset flagged in cells.src_in_author_processed_subset",
        "anomalies": ["variants2cell.csv.gz is tab-separated",
                      "author processed subset caps each variant at 1,000 cells and contains exactly 1,000 unassigned and 1,000 multiple cells",
                      "WT ORF group is small (KRAS 644 / TP53 356 cells in author subset)"],
        "environment": C.environment_info(root),
    }
    C.write_json(validation, out / "validation.json")
    C.write_yaml(dataset, out / "dataset.yaml")
    C.log(f"{ds}: {validation['status']} errors={errs} ({T.s()} s)")
    return validation


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root", type=Path)
    ap.add_argument("out_root", type=Path)
    ap.add_argument("--genes", nargs="+", default=["KRAS", "TP53"])
    ap.add_argument("--max-rows", type=int, default=None)
    a = ap.parse_args()
    res = [convert(g, a.root, a.out_root, a.max_rows) for g in a.genes]
    sys.exit(0 if all(r["status"] == "validated" for r in res) else 1)


if __name__ == "__main__":
    main()
