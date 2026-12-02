"""Convert Superb-seq (GSE314191; GSE284207 is a contained SubSeries) to schema v1, one output per experiment.

Experiments: remod10k (GSM8679748), remod500 (GSM8679747), benchReps (GSM9378414).
Source facts (verified): dense TSV tables (cells x genes; cells x hg38 edit sites); SPLiT well-combination cell
IDs; per-site T7 UMI tables record that a Cas9 cut site was tagged in a cell - NOT the repaired sequence ->
evidence = site_detected, never exact_allele_measured; remod 'inferred_guides' appear derived from T7 detection.
Two GEO source files are truncated gzip streams (sizes match GEO) and are QUARANTINED (not read):
  GSM8679748_cellByT7Allele_remod10k.txt.gz (9,432 of 9,500 cell rows readable)
  GSM8679747_cellByGene_remod500_t7cleaned.txt.gz (533 of 583 rows readable)

Output per experiment <OUT>/superbseq_<exp>/:
  rna.h5ad (cellByGene, streamed dense->sparse), edit_sites.h5ad (cellByT7UMI raw T7 UMI per site),
  cells.parquet, interventions.parquet, cell_interventions.parquet, variants.parquet (empty), features_rna.parquet,
  controls.parquet, edit_sites.parquet (editSummary verbatim), cell_edit_site_tables.parquet (other T7 tables,
  nonzero entries, long format), dataset.yaml, validation.json
Usage: python -I scripts/standardize/convert_superbseq_gse314191.py <DATA_ROOT> <OUT_ROOT> [--experiments remod10k remod500 benchreps]
"""
import argparse
import gzip
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).parent))
import common as C  # noqa: E402

# directory holding the members of GSE314191_RAW.tar (relative to DATA_ROOT); on TACC the job extracts the tar
# into processed/Superbseq_extracted so raw/ stays untouched
X = os.environ.get("SUPERB_EXTRACTED", "raw/Superbseq/extracted")
QUARANTINED = {"GSM8679748_cellByT7Allele_remod10k.txt.gz", "GSM8679747_cellByGene_remod500_t7cleaned.txt.gz"}
EXP = {
    "remod10k": dict(gsm="GSM8679748", tag="remod10k", gene="cellByGene_remod10k", umi="cellByT7UMI_remod10k",
                     summary="cellSummary_remod10k", edits=["editSummary_remod10k"],
                     extra=["cellByT7Allele_remod10k", "cellByT7Allele_remod10k_ambientcleaned",
                            "cellByT7Allele_remod10k_ambientcleaned_genecollapsed", "cellByT7UMI_remod10k_ambientcleaned",
                            "cellByGene_remod10k_t7cleaned"]),
    "remod500": dict(gsm="GSM8679747", tag="remod500", gene="cellByGene_remod500", umi="cellByT7UMI_remod500",
                     summary="cellSummary_remod500", edits=["editSummary_remod500"],
                     extra=["cellByT7Allele_remod500", "cellByT7Allele_remod500_ambientcleaned",
                            "cellByT7Allele_remod500_ambientcleaned_genecollapsed", "cellByT7UMI_remod500_ambientcleaned",
                            "cellByGene_remod500_t7cleaned"]),
    "benchreps": dict(gsm="GSM9378414", tag="benchReps", gene="cellByGene_benchReps", umi="cellByT7UMI_benchReps",
                      summary="cellSummary_benchReps", edits=["editSummary_benchReps_benchmarkSamples", "editSummary_benchReps_validationSamples"],
                      extra=["cellByT7Allele_benchReps_benchmarkSamples", "cellByT7Allele_benchReps_benchmarkSamples_ambientcleaned",
                             "cellByT7Allele_benchReps_validationSamples", "cellByT7Allele_benchReps_validationSamples_ambientcleaned",
                             "cellByGene_benchReps_t7cleaned"]),
}
# benchReps sample name -> guide (inferred from sample names; flagged as inference)
BENCH_SAMPLE_GUIDE = {"vegfa2": "VEGFA_site2", "hek4": "HEK293_site4", "emx1": "EMX1", "usp9x_exon": "USP9X_exon",
                      "usp9x_inton": "USP9X_intron", "chd3": "CHD3_g10"}
BENCH_PARENTAL = {"293t", "k562", "u2os"}



def site_level(on_target_t7_umi):
    """site_detected only when this cell has >=1 T7 UMI at an on-target site of its assigned guide; otherwise the
    assignment rests on the author label / sample group alone -> 'unknown' (not upgraded to site evidence)."""
    return "site_detected" if on_target_t7_umi else "unknown"

def fpath(root, e, name):
    return root / X / f"{e['gsm']}_{name}.txt.gz"


NL, TAB = chr(10), chr(9)


def stream_dense_tsv(path: Path, writer, stats, chunk=1000):
    """Stream a dense cells x features TSV (first column = cell ID) into CSR int32 blocks.

    Lines are split manually (about 17x faster than pandas for 60k-column tables); every row must have the
    header's column count, and values are verified integer/nonnegative by to_count_block()."""
    with gzip.open(path, "rt") as fh:
        cols = fh.readline().rstrip(NL).split(TAB)[1:]
        ids, buf = [], []
        for ln, line in enumerate(fh, start=2):
            p = line.rstrip(NL).split(TAB)
            if len(p) != len(cols) + 1:
                raise ValueError(f"{path.name}: line {ln} has {len(p) - 1} values, header has {len(cols)}")
            ids.append(p[0]); buf.append(np.array(p[1:], dtype=np.float64))
            if len(buf) == chunk:
                writer.append(C.to_count_block(sp.csr_matrix(np.vstack(buf)), stats)); buf = []
        if buf:
            writer.append(C.to_count_block(sp.csr_matrix(np.vstack(buf)), stats))
    return cols, ids


def unique_ids(cols):
    s = pd.Series(cols)
    dup = s.duplicated(keep=False)
    return s.where(~dup, s + "#" + s.groupby(s).cumcount().add(1).astype(str)).tolist(), int(dup.sum())


def convert_one(key, root: Path, out_root: Path):
    import anndata as ad
    T = C.Timer()
    e = EXP[key]
    ds = f"superbseq_{key}"
    out = out_root / ds
    out.mkdir(parents=True, exist_ok=True)
    rels = []
    rel = lambda n: f"{X}/{e['gsm']}_{n}.txt.gz"

    # ---------------- rna ----------------
    gpath = fpath(root, e, e["gene"]); rels.append(rel(e["gene"]))
    hdr = list(pd.read_csv(gpath, sep="\t", nrows=0).columns[1:])
    s_r = C.MatrixStats()
    w = C.StreamingH5adWriter(out / "rna.h5ad", n_cols=len(hdr))
    try:
        cols, cells_src = stream_dense_tsv(gpath, w, s_r)
        fid, n_dup = unique_ids(cols)
        C.assert_unique(cells_src, "source cell id")
        summ = pd.read_csv(fpath(root, e, e["summary"]), sep="\t", index_col=0); rels.append(rel(e["summary"]))
        summ.index = summ.index.astype(str)
        if set(summ.index) != set(cells_src):
            raise ValueError("cellSummary cells differ from cellByGene cells")
        summ = summ.reindex(cells_src)
        sample = summ["sample"].astype(str).values
        cid = C.make_cell_ids(ds, sample, cells_src)
        C.assert_unique(cid, "cell_id")
        obs = pd.DataFrame({"sample_id": sample, "source_cell_id": cells_src}, index=pd.Index(cid, name="cell_id"))
        w.close(obs, pd.DataFrame({"source_feature_id": cols}, index=pd.Index(fid, name="feature_id")),
                uns={"schema_version": C.SCHEMA_VERSION, "dataset_id": ds, "count_unit": "UMI"})
    except BaseException:
        w.abort(); raise
    C.log(f"{ds}: rna {s_r.summary()['shape']} ({T.s()} s)")

    # ---------------- edit sites (raw T7 UMI per site) ----------------
    upath = fpath(root, e, e["umi"]); rels.append(rel(e["umi"]))
    u = pd.read_csv(upath, sep="\t", index_col=0); u.index = u.index.astype(str)
    if set(u.index) != set(cells_src):
        raise ValueError("cellByT7UMI cells differ from cellByGene cells")
    u = u.reindex(cells_src)
    s_t = C.MatrixStats()
    U = C.to_count_block(sp.csr_matrix(u.to_numpy(dtype=np.float64)), s_t)
    site_ids, _ = unique_ids(list(u.columns))
    et = ad.AnnData(U, obs=obs.copy(), var=pd.DataFrame({"source_feature_id": list(u.columns)}, index=pd.Index(site_ids, name="feature_id")))
    et.uns["X_semantics"] = "raw T7 UMI per Cas9 edit site (site detection; repaired sequence not resolved)"
    tmp = C.atomic_path(out / "edit_sites.h5ad"); et.write_h5ad(tmp, compression="gzip"); C.commit(tmp, out / "edit_sites.h5ad")

    # other T7 tables -> long format (nonzero entries), quarantined files skipped
    longs, quarantined, extra_info = [], [], {}
    for name in e["extra"]:
        fn = f"{e['gsm']}_{name}.txt.gz"
        if fn in QUARANTINED:
            quarantined.append(fn); continue
        d = pd.read_csv(root / X / fn, sep="\t", index_col=0); d.index = d.index.astype(str)
        rels.append(rel(name))
        v = d.to_numpy(dtype=np.float64)
        r, c = np.nonzero(v)
        known = pd.Index(d.index).isin(cells_src)
        extra_info[name] = {"shape": list(d.shape), "nonint": int((v != np.round(v)).sum()), "rows_in_rna": int(known.sum())}
        longs.append(pd.DataFrame({"source_table": name, "cell_id": C.make_cell_ids(ds, summ["sample"].reindex(d.index[r]).fillna("NA").values, d.index[r]),
                                   "source_cell_id": d.index[r].values, "column": d.columns[c].values, "value": v[r, c]}))
    ext = pd.concat(longs, ignore_index=True) if longs else pd.DataFrame(columns=["source_table", "cell_id", "source_cell_id", "column", "value"])

    # edit site annotation (verbatim)
    eds = []
    for name in e["edits"]:
        d = pd.read_csv(fpath(root, e, name), sep="\t"); rels.append(rel(name))
        d.insert(0, "source_table", name); eds.append(d)
    es = pd.concat(eds, ignore_index=True)
    es.columns = [c if c in ("source_table", "name") else "src_" + str(c).replace("-", "_") for c in es.columns]
    es = es.rename(columns={"name": "site_id"})
    es["on_target"] = es["src_hamming_aln_distance"].eq(0)
    guide_col = "src_homol_guide_name"
    es["guide_label"] = es[guide_col].where(es[guide_col].notna(), es.get("src_guide"))
    site_on = es[es.on_target].groupby("guide_label").site_id.agg(lambda s: sorted(set(s))).to_dict()

    # ---------------- interventions / assignments ----------------
    if key in ("remod10k", "remod500"):
        lab = summ["inferred_guides"].astype(str).values
        guides = sorted({g for l in lab for g in l.split("_") if " g" in g} | set(es.guide_label.dropna()))
    else:
        guides = sorted(set(es.guide_label.dropna()) | set(BENCH_SAMPLE_GUIDE.values()))
    gid = {g: f"{ds}:guide:{g.replace(' ', '_')}" for g in guides}
    inter = pd.DataFrame({
        "intervention_id": [gid[g] for g in guides], "dataset_id": ds, "source_intervention_label": guides,
        "intervention_type": "cas9_nuclease", "target_granularity": "locus", "evidence_level": "site_detected",
        "causal_design": "experimental_edit",
        "target_gene_source": [g.split(" ")[0] if " g" in g else g.split("_")[0] for g in guides],
        "target_gene_ensembl": None, "guide_id": guides, "guide_spacer": None, "pegRNA_id": None,
        "intended_variant_id": None, "protein_change": None, "construct_id": None, "is_control": False, "control_type": "none",
        "protocol": "Cas9 editing with T7-tagged cut-site readout (Superb-seq); repaired sequence not resolved",
        "publication_reference": "PMID 40909645",
        "src_on_target_sites": [";".join(site_on.get(g, [])) for g in guides]})
    rows = []
    if key in ("remod10k", "remod500"):
        st = np.array(["none"] * len(cid), dtype=object)
        n_int = np.zeros(len(cid), np.int64)
        for i, l in enumerate(lab):
            parts = [g for g in l.split("_") if " g" in g]
            if l == "doublet":
                st[i] = "unknown"
            elif parts:
                st[i] = "single" if len(parts) == 1 else "multiple"; n_int[i] = len(parts)
                for g in parts:
                    sites = [s for s in site_on.get(g, []) if s in u.columns]
                    tumi = int(u.iloc[i][sites].sum()) if sites else None
                    rows.append(dict(cell_id=cid[i], intervention_id=gid[g], assignment_method="author inferred_guides (cellSummary)",
                                     assignment_evidence="guide_inferred", evidence_level=site_level(tumi), assignment_confidence=np.nan,
                                     guide_umi=None, is_primary=len(parts) == 1, is_ambiguous=len(parts) > 1, raw_label=l,
                                     source_file=rel(e["summary"]), src_on_target_t7_umi=tumi))
    else:
        smp = summ["sample"].astype(str).values
        st = np.where(np.isin(smp, list(BENCH_SAMPLE_GUIDE)), "single", np.where(np.isin(smp, list(BENCH_PARENTAL)), "none", "unknown")).astype(object)
        n_int = (st == "single").astype(np.int64)
        for i, s_ in enumerate(smp):
            g = BENCH_SAMPLE_GUIDE.get(s_)
            if g:
                sites = [x for x in site_on.get(g, []) if x in u.columns]
                tumi = int(u.iloc[i][sites].sum()) if sites else None
                rows.append(dict(cell_id=cid[i], intervention_id=gid[g], assignment_method="sample name -> guide (inferred mapping)",
                                 assignment_evidence="experimental_group", evidence_level=site_level(tumi), assignment_confidence=np.nan,
                                 guide_umi=None, is_primary=True, is_ambiguous=False, raw_label=s_, source_file=rel(e["summary"]),
                                 src_on_target_t7_umi=tumi))
    ci = pd.DataFrame(rows)
    if len(ci):
        ci["guide_umi"] = ci.guide_umi.astype("Int64"); ci["src_on_target_t7_umi"] = ci.src_on_target_t7_umi.astype("Int64")
    else:
        ci = pd.DataFrame({c: pd.Series(dtype="object") for c in C.SCHEMA["tables"]["cell_interventions"]["columns"]})
        for c, t in (("assignment_confidence", "float64"), ("guide_umi", "Int64"), ("is_primary", "bool"), ("is_ambiguous", "bool")):
            ci[c] = ci[c].astype(t)

    line = summ["cell_type"].astype(str).values if "cell_type" in summ else None
    cells = pd.DataFrame({
        "cell_id": cid, "source_cell_id": cells_src, "dataset_id": ds, "sample_id": sample, "library_id": sample, "lane_id": None,
        "replicate_id": None, "batch_id": sample, "donor_id": None, "cell_line": line, "cell_type": None, "cell_type_source": None,
        "timepoint_value": np.nan, "timepoint_unit": None, "treatment": None, "dose": np.nan, "dose_unit": None,
        "condition_source": None, "has_rna": True, "has_atac": False, "has_adt": False,
        "qc_pass": pd.array([pd.NA] * len(cid), dtype="boolean"), "qc_reason": "cells in author tables; no QC flag provided",
        "assignment_state": st, "n_interventions": n_int, "source_file": rel(e["summary"]),
        "src_n_genes_detected": summ["n_genes_detected"].values.astype(np.int64), "src_total_umis": summ["total_umis"].values.astype(np.int64),
        "src_inferred_guides": summ["inferred_guides"].astype(str).values if "inferred_guides" in summ else None,
        "src_total_t7_umi": np.asarray(U.sum(1)).ravel().astype(np.int64)})
    variants = pd.DataFrame({c: pd.Series(dtype="object") for c in C.SCHEMA["tables"]["variants"]["columns"]})
    variants["pos_1based"] = variants["pos_1based"].astype("int64")
    fr = pd.DataFrame({"feature_id": fid, "source_feature_id": cols, "symbol_source": [None if c.startswith("ENSG") else c for c in cols],
                       "ensembl_id_versioned": [c if c.startswith("ENSG") else None for c in cols],
                       "ensembl_id": [c.split(".")[0] if c.startswith("ENSG") else None for c in cols],
                       "id_mapping_status": ["source_ensembl" if c.startswith("ENSG") else "not_attempted" for c in cols],
                       "assay_coverage": "whole_transcriptome", "feature_type_source": "gene (cellByGene column)",
                       "source_order": np.arange(len(cols), dtype=np.int64)})
    if key in ("remod10k", "remod500"):
        ctrl = [dict(control_group_id=f"{ds}:ctrl:no_guide:{s_}", dataset_id=ds, control_type="no_guide_detected",
                     control_intervention_ids=None, context_keys=f"sample_id={s_}; src_inferred_guides=no-guide",
                     eligible_intervention_scope="guides in the same sample",
                     matching_variables="sample_id", n_cells=int(((cells.src_inferred_guides == "no-guide") & (cells.sample_id == s_)).sum()),
                     compatibility_notes="'no-guide' = no T7 edit detected (labels appear derived from T7 detection), so may include edited cells below detection",
                     confounders="T7 detection sensitivity") for s_ in sorted(set(sample)) if s_ != "no_ki"]
        if "no_ki" in set(sample):
            ctrl.append(dict(control_group_id=f"{ds}:ctrl:no_ki", dataset_id=ds, control_type="untreated", control_intervention_ids=None,
                             context_keys="sample_id=no_ki", eligible_intervention_scope="all guides", matching_variables="none",
                             n_cells=int((cells.sample_id == "no_ki").sum()), compatibility_notes="sample labelled no_ki in source; exact treatment not described in tables",
                             confounders="separate sample"))
    else:
        ctrl = [dict(control_group_id=f"{ds}:ctrl:parental:{s_}", dataset_id=ds, control_type="untreated", control_intervention_ids=None,
                     context_keys=f"sample_id={s_}; cell_line={s_}", eligible_intervention_scope=f"guides edited in cell line {s_}",
                     matching_variables="cell_line", n_cells=int((cells.sample_id == s_).sum()),
                     compatibility_notes="sample named after the cell line only; assumed unedited parental control (inferred from name - verify)",
                     confounders="separate sample/library") for s_ in sorted(BENCH_PARENTAL & set(sample))]
    controls = pd.DataFrame(ctrl)
    tables = {
        "cells.parquet": C.write_parquet(cells, out / "cells.parquet", "cells"),
        "interventions.parquet": C.write_parquet(inter, out / "interventions.parquet", "interventions"),
        "cell_interventions.parquet": C.write_parquet(ci, out / "cell_interventions.parquet", "cell_interventions"),
        "variants.parquet": C.write_parquet(variants, out / "variants.parquet", "variants"),
        "features_rna.parquet": C.write_parquet(fr, out / "features_rna.parquet", "features_rna"),
        "controls.parquet": C.write_parquet(controls, out / "controls.parquet", "controls"),
        "edit_sites.parquet": C.write_parquet(es, out / "edit_sites.parquet"),
        "cell_edit_site_tables.parquet": C.write_parquet(ext, out / "cell_edit_site_tables.parquet"),
    }
    errs = ["rna: " + x for x in C.compare_stats(s_r.summary(), C.h5ad_matrix_stats(out / "rna.h5ad"))]
    errs += ["edit_sites: " + x for x in C.compare_stats(s_t.summary(), C.h5ad_matrix_stats(out / "edit_sites.h5ad"))]
    if len(ci) and set(ci.intervention_id) - set(inter.intervention_id):
        errs.append("cell_interventions reference unknown interventions")
    validation = {
        "dataset_id": ds, "schema_version": C.SCHEMA_VERSION, "subset_mode": False,
        "status": "validated" if not errs else "failed", "errors": errs,
        "matrix": {"rna_source": s_r.summary(), "edit_sites_source": s_t.summary()},
        "cells": int(len(cells)), "genes": int(len(cols)), "duplicate_gene_columns_suffixed": n_dup, "edit_sites": int(U.shape[1]),
        "labels": {"assignment_state": pd.Series(st).value_counts().to_dict(), "interventions": int(len(inter)),
                   "assignment_evidence_levels": ci.evidence_level.value_counts().to_dict() if len(ci) else {},
                   "cell_intervention_rows": int(len(ci)), "measured_alleles": 0, "evidence": "per row: site_detected if the cell has on-target T7 UMI for its guide, else unknown"},
        "other_t7_tables": extra_info, "quarantined_source_files": quarantined,
        "tables": tables, "runtime_s": T.s(), "peak_rss_gb": C.peak_rss_gb()}
    prov = C.provenance_lookup(root)
    dataset = {
        "dataset_id": ds, "schema_version": C.SCHEMA_VERSION, "source_accessions": ["GSE314191"],
        "contains": "GSE284207 (SubSeries, same samples; not counted separately)", "publication_reference": "PMID 40909645",
        "source_archive": C.source_record(root, "raw/Superbseq/GSE314191_RAW.tar", prov),
        "source_files": rels, "quarantined_source_files": {f: "truncated gzip at GEO source (size equals GEO filelist)" for f in quarantined},
        "modalities": {"rna": {"file": "rna.h5ad", "count_unit": "UMI", "count_unit_basis": "source column 'total_umis'",
                               "assay_coverage": "whole_transcriptome", "feature_ids": "source column names (symbols and Ensembl IDs mixed)"},
                       "edit_sites": {"file": "edit_sites.h5ad", "count_unit": "UMI", "semantics": "T7 UMI per hg38 edit site"}},
        "genome_build": "GRCh38", "genome_build_confidence": "stated_by_source", "genome_build_basis": "'hg38_' prefix in site names",
        "perturbation_semantics": {"intervention_type": "cas9_nuclease", "evidence_level": "site_detected",
                                   "remod_labels": "inferred_guides appear derived from T7 detection (not independent)",
                                   "benchreps_labels": "sample-name -> guide mapping is an inference (needs confirmation)"},
        "cell_genotypes": "absent - site detection is not an exact allele call", "environment": C.environment_info(root)}
    C.write_json(validation, out / "validation.json"); C.write_yaml(dataset, out / "dataset.yaml")
    C.log(f"{ds}: {validation['status']} errors={errs[:5]} ({T.s()} s)")
    return validation


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("root", type=Path); ap.add_argument("out_root", type=Path)
    ap.add_argument("--experiments", nargs="+", default=list(EXP))
    a = ap.parse_args()
    res = [convert_one(k, a.root, a.out_root) for k in a.experiments]
    sys.exit(0 if all(r["status"] == "validated" for r in res) else 1)


if __name__ == "__main__":
    main()
