"""Convert PEP-seq (GSE349414 + GSE349416) to schema v1.

Source facts (verified): raw-count h5ad, X CSR float32 integer-valued UMI, 1,200,369 x 18,132 (10x Flex
targeted probe panel); obs holds Cell Ranger guide calls; obsm['guide_counts'] DENSE float32
1,200,369 x 2,164 (never loaded whole - streamed to sparse); uns['guide_var'] = guide names in
feature_reference row order ('-k' suffix for duplicate names); obs guide names use '_gN' (N = k+1) and may
carry a different class/gene label for the same allele. All 1,533 designed REF bases match GRCh38
(metadata/reference/pepseq_ref_check_GRCh38.tsv). Guide identity and cassette fidelity (GSE349416) are
NOT per-cell genomic edit genotypes -> no cell_genotypes table.

Output: <OUT>/pepseq_gse349414/{rna.h5ad, guides.h5ad, cells.parquet, interventions.parquet, variants.parquet,
  cell_interventions.parquet, features_rna.parquet, controls.parquet, guide_alias_map.parquet,
  guide_cassette_fidelity.parquet, position_to_genes.parquet, dataset.yaml, validation.json}
Usage: python -I scripts/standardize/convert_pepseq.py <DATA_ROOT> <OUT_ROOT> [--max-rows N] [--step 20000]
"""
import argparse
import re
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).parent))
import common as C  # noqa: E402

DS = "pepseq_gse349414"
RAW = "raw/PEPseq"
H5 = f"{RAW}/GSE349414_PEPseq_HEK293T_PE7_singlecell_all_cells_raw_counts.h5ad"
QC_H5 = f"{RAW}/GSE349414_PEPseq_HEK293T_PE7_singlecell_QC_filtered_normalized.h5ad"
QC_CSV = "processed/PEPseq/GSE349414_QC_filtered_obs.csv.gz"
FR = f"{RAW}/GSE349414_feature_reference.csv.gz"
GDNA = f"{RAW}/GSE349416_guide_counts_by_sample.csv.gz"
REFCHK = "metadata/reference/pepseq_ref_check_GRCh38.tsv"
NAME_RE = r"^(?P<cls>[A-Za-z_]+?)_(?P<chrom>chr[0-9XYM]+)_(?P<pos>\d+)_(?P<ref>[ACGT]+)_(?P<alt>[ACGT]+)_(?P<gene>.+?)"


def read_cat(g):
    from anndata.io import read_elem
    return read_elem(g)


def qc_obs(root: Path) -> tuple[pd.DataFrame, str]:
    """Author QC membership + low_quality_guide, from the QC h5ad (TACC) or its locally extracted obs CSV."""
    if (root / QC_H5).exists():
        from anndata.io import read_elem
        with h5py.File(root / QC_H5, "r") as f:
            o = f["obs"]
            idx = read_elem(o[o.attrs["_index"]])
            low = read_elem(o["low_quality_guide"])
        return pd.DataFrame({"low_quality_guide": np.asarray(low, bool)}, index=pd.Index(idx).astype(str)), QC_H5
    d = pd.read_csv(root / QC_CSV, index_col=0, usecols=["Unnamed: 0", "low_quality_guide"])
    return d, QC_CSV


def convert(root: Path, out_root: Path, max_rows, step):
    from anndata.io import read_elem
    T = C.Timer()
    out = out_root / DS
    out.mkdir(parents=True, exist_ok=True)
    f = h5py.File(root / H5, "r")
    n_all, n_genes = (int(x) for x in f["X"].attrs["shape"])
    n = n_all if max_rows is None else min(max_rows, n_all)
    obs = read_elem(f["obs"])
    obs.index = obs.index.astype(str)
    obs = obs.iloc[:n]
    var = read_elem(f["var"])
    guide_var = read_elem(f["uns/guide_var"])
    gnames = guide_var.index.astype(str).to_numpy()
    fr = pd.read_csv(root / FR)

    # ---------------- guide name reconciliation ----------------
    base = pd.Series(gnames).str.replace(r"-\d+$", "", regex=True)
    if not (base.values == fr.name.values).all():
        raise ValueError("uns['guide_var'] order does not match feature_reference row order")
    gp = pd.Series(gnames).str.extract(NAME_RE + r"(?:-(?P<dup>\d+))?$")
    gp["k"] = gp.dup.fillna(0).astype(int) + 1
    gp["allele"] = gp.chrom + ":" + gp.pos + ":" + gp.ref + ">" + gp.alt
    gp["key"] = gp.allele + "#" + gp.k.astype(str)
    assert gp.cls.notna().all() and gp.key.is_unique
    cats = pd.Index(obs.guide_call.cat.categories.astype(str))
    singles = pd.Series([c for c in cats if "|" not in c])
    op = singles.str.extract(NAME_RE + r"_g(?P<g>\d+)$")
    op["obs_name"] = singles.values
    op["key"] = op.chrom + ":" + op.pos + ":" + op.ref + ">" + op.alt + "#" + op.g
    if op.cls.isna().any():
        raise ValueError(f"unparsed obs guide names: {op.obs_name[op.cls.isna()].tolist()[:5]}")
    key2g = dict(zip(gp.key, range(len(gnames))))
    op["gidx"] = op.key.map(key2g)
    if op.gidx.isna().any():
        raise ValueError(f"obs guide names without guide_var match: {op.obs_name[op.gidx.isna()].tolist()[:5]}")
    if not op.gidx.is_unique:
        raise ValueError("obs guide alias mapping is not one-to-one")
    alias = dict(zip(op.obs_name, op.gidx.astype(int)))
    inter_ids = np.array([f"{DS}:pegRNA:{g}" for g in gnames], dtype=object)

    # ---------------- identifiers ----------------
    src = obs.index.to_series()
    parts = src.str.extract(r"^(?P<lane>lane\d+)_(?P<sample>HEK_d\d+_rep\d+)_(?P<bc>.+)$")
    if parts.isna().any().any():
        raise ValueError("unexpected PEP-seq cell id format")
    lib = (parts.lane + "_" + parts["sample"]).values
    cell_ids = C.make_cell_ids(DS, lib, parts.bc.values)
    C.assert_unique(cell_ids, "cell_id")

    gene_ids = var["gene_ids"].astype(str)
    C.assert_unique(gene_ids, "var.gene_ids")
    rna_var = pd.DataFrame({"source_feature_id": var.index.astype(str), "symbol_source": var.index.astype(str)},
                           index=pd.Index(gene_ids.values, name="feature_id"))
    xobs = pd.DataFrame({"sample_id": pd.Categorical(parts["sample"].values), "library_id": pd.Categorical(lib),
                         "source_cell_id": src.values}, index=pd.Index(cell_ids, name="cell_id"))

    # ---------------- assignment rows (built before streaming so guide-matrix evidence can be attached) ----------------
    codes_all = obs.guide_call.cat.codes.to_numpy()
    calls = obs.guide_call.astype(str).to_numpy()
    umis = obs.guide_n_umis.astype(str).to_numpy()
    rows_c, rows_g, rows_u, rows_n, rows_raw = [], [], [], [], []
    for i in np.where(codes_all >= 0)[0]:
        names = calls[i].split("|"); us = umis[i].split("|")
        if len(us) != len(names):
            raise ValueError(f"guide_call/guide_n_umis length mismatch at row {i}")
        for nm, u in zip(names, us):
            rows_c.append(i); rows_g.append(alias[nm]); rows_u.append(int(u)); rows_n.append(len(names)); rows_raw.append(calls[i])
    rows_c, rows_g, rows_n, rows_u = np.array(rows_c, np.int64), np.array(rows_g, np.int64), np.array(rows_n), np.array(rows_u, np.int64)
    mat_val = np.full(len(rows_c), -1, np.int64)      # guide UMI found in obsm['guide_counts'] at the mapped column
    cell_tot = np.zeros(n, np.int64); cell_max = np.zeros(n, np.int64); cell_nmax = np.zeros(n, np.int64)

    # ---------------- stream X and guide_counts ----------------
    Xg = f["X"]
    indptr = Xg["indptr"][: n + 1]
    rstats, gstats = C.MatrixStats(), C.MatrixStats()
    w_rna = C.StreamingH5adWriter(out / "rna.h5ad", n_cols=n_genes)
    w_g = C.StreamingH5adWriter(out / "guides.h5ad", n_cols=len(gnames))
    codes = obs.guide_call.cat.codes.to_numpy()
    single_mask = obs.n_guides.to_numpy() == 1
    # empirical check of alias map: argmax guide column vs called guide, single-guide cells
    agree = np.zeros(len(gnames), np.int64); seen = np.zeros(len(gnames), np.int64)
    code2g = np.array([alias.get(c, -1) for c in cats], dtype=np.int64)
    GC = f["obsm/guide_counts"]
    try:
        for s in range(0, n, step):
            e = min(s + step, n)
            a, b = indptr[s], indptr[e]
            blk = sp.csr_matrix((Xg["data"][a:b], Xg["indices"][a:b], indptr[s:e + 1] - a), shape=(e - s, n_genes))
            w_rna.append(C.to_count_block(blk, rstats))
            dense = GC[s:e]
            gblk = sp.csr_matrix(dense)
            w_g.append(C.to_count_block(gblk, gstats))
            cell_tot[s:e] = dense.sum(1).astype(np.int64)
            mx = dense.max(1); cell_max[s:e] = mx.astype(np.int64)
            cell_nmax[s:e] = ((dense == mx[:, None]) & (mx[:, None] > 0)).sum(1)   # guides tied at the cell maximum
            lo, hi = np.searchsorted(rows_c, s), np.searchsorted(rows_c, e)
            mat_val[lo:hi] = dense[rows_c[lo:hi] - s, rows_g[lo:hi]].astype(np.int64)
            sm = single_mask[s:e] & (codes[s:e] >= 0)
            if sm.any():
                called = code2g[codes[s:e][sm]]
                am = dense[sm].argmax(1)
                np.add.at(seen, called, 1)
                np.add.at(agree, called[am == called], 1)
            del dense
            if (s // step) % 10 == 0:
                C.log(f"rows {e}/{n} ({T.s()} s)")
        uns = {"schema_version": C.SCHEMA_VERSION, "dataset_id": DS, "count_unit": "UMI",
               "assay_coverage": "targeted_probe_panel (10x Flex)",
               "X_semantics": "raw UMI counts; source float32 integer-valued, cast to int32 after verification"}
        w_rna.close(xobs, rna_var, uns=uns)
        gv = pd.DataFrame({"source_feature_id": gnames, "feature_reference_id": fr.id.values,
                           "feature_barcode_sequence": fr.sequence.values, "intervention_id": inter_ids},
                          index=pd.Index(gnames, name="feature_id"))
        w_g.close(xobs.copy(), gv, uns={"schema_version": C.SCHEMA_VERSION, "count_unit": "UMI",
                                        "X_semantics": "CRISPR guide-capture UMI counts per pegRNA (source obsm['guide_counts'], dense -> sparse)"})
    except BaseException:
        w_rna.abort(); w_g.abort(); f.close()
        raise
    f.close()
    C.log(f"matrices written ({T.s()} s)")

    # ---------------- cells ----------------
    qc, qc_src = qc_obs(root)
    in_qc = src.isin(qc.index).values
    low = src.map(qc.low_quality_guide).astype("boolean").values
    ng = obs.n_guides.to_numpy()
    state = np.where(ng == 0, "none", np.where(ng == 1, "single", "multiple"))
    cells = pd.DataFrame({
        "cell_id": cell_ids, "source_cell_id": src.values, "dataset_id": DS, "sample_id": parts["sample"].values,
        "library_id": lib, "lane_id": parts.lane.values, "replicate_id": obs.replicate.astype(str).values,
        "batch_id": parts.lane.values, "donor_id": None, "cell_line": "HEK293T-PE7", "cell_type": None,
        "cell_type_source": None, "timepoint_value": obs.timepoint.astype(float).values, "timepoint_unit": "day",
        "treatment": None, "dose": np.nan, "dose_unit": None,
        "condition_source": "obs.timepoint (days post-transduction)", "has_rna": True, "has_atac": False, "has_adt": False,
        "qc_pass": in_qc, "qc_reason": np.where(in_qc, "author QC pass (5,000-75,000 UMI, <=5% mito)", "not in author QC h5ad"),
        "assignment_state": state, "n_interventions": ng.astype(np.int64), "source_file": H5,
        "src_low_quality_guide": low, "src_author_analysis_set": in_qc & ~pd.array(low).fillna(True).to_numpy(bool),
        "src_guide_call": obs.guide_call.astype("string").values, "src_guide_n_umis": obs.guide_n_umis.astype("string").values,
        "src_perturbation_type": obs.perturbation_type.astype("string").values,
        "src_target_gene": obs.target_gene.astype("string").values, "src_total_counts": obs.total_counts.astype(float).values,
        "src_n_genes_by_counts": obs.n_genes_by_counts.astype(float).values, "src_pct_counts_mt": obs.pct_counts_mt.astype(float).values})

    # ---------------- variants (designed alleles) ----------------
    rc = pd.read_csv(root / REFCHK, sep="\t")
    rc["allele"] = rc.chrom + ":" + rc.pos.astype(str) + ":" + rc.ref + ">" + rc.alt
    ok = rc.set_index("allele").ref_matches_grch38
    al = gp.drop_duplicates("allele").copy()
    al["vid"] = DS + ":var:" + al.chrom + ":" + al.pos + ":" + al.ref + ":" + al.alt
    verified = al.allele.map(ok).fillna(False).astype(bool)
    vtype = np.where((al.ref.str.len() == 1) & (al.alt.str.len() == 1), "SNV",
                     np.where(al.ref.str.len() == al.alt.str.len(), "MNV", "indel"))
    variants = pd.DataFrame({
        "variant_id": al.vid.values, "dataset_id": DS, "source_variant_id": al.allele.values, "species": "Homo sapiens",
        "genome_build": "GRCh38", "genome_build_confidence": np.where(verified, "verified", "inferred"),
        "chrom": al.chrom.values, "pos_1based": al.pos.astype(np.int64).values, "ref": al.ref.values, "alt": al.alt.values,
        "variant_type": vtype, "target_gene": al.gene.values, "protein_change": None,
        "reference_validation": np.where(verified, "ref_base_matches", "not_validated"),
        "normalization_algorithm": "none needed (single-base substitution)",
        "cross_dataset_variant_key": np.where(verified, "GRCh38:" + al.chrom + ":" + al.pos + ":" + al.ref + ":" + al.alt, None),
        "evidence_of_design": "pegRNA design encoded in feature_reference name", "evidence_level": "design_only",
        "source_file": FR, "src_design_class": al.cls.values})
    allele2vid = dict(zip(al.allele, al.vid))

    # ---------------- interventions ----------------
    obs_by_g = op.set_index(op.gidx.astype(int))
    syn = gp.cls.eq("SYN_CONTROL")
    inter = pd.DataFrame({
        "intervention_id": inter_ids, "dataset_id": DS, "source_intervention_label": gnames,
        "intervention_type": "prime_editing", "target_granularity": "designed_nucleotide", "evidence_level": "design_only",
        "causal_design": "experimental_edit", "target_gene_source": gp.gene.values, "target_gene_ensembl": None,
        "guide_id": fr.id.values, "guide_spacer": None, "pegRNA_id": fr.id.values,
        "intended_variant_id": gp.allele.map(allele2vid).values, "protein_change": None, "construct_id": None,
        "is_control": syn.values, "control_type": np.where(syn, "position_matched_synonymous_edit", "none"),
        "protocol": "lentiviral pegRNA library, HEK293T-PE7, Flex scRNA + guide capture; per-cell edit outcome not measured",
        "publication_reference": "GEO GSE349414 (no PubMed ID at time of conversion)",
        "src_design_class": gp.cls.values, "src_obs_alias": obs_by_g.obs_name.reindex(range(len(gnames))).values,
        "src_obs_class": obs_by_g.cls.reindex(range(len(gnames))).values,
        "src_obs_gene": obs_by_g.gene.reindex(range(len(gnames))).values,
        "src_pegRNA_rank": gp.k.values.astype(np.int64)})

    # ---------------- cell_interventions ----------------
    ci = pd.DataFrame({
        "cell_id": cell_ids[rows_c], "intervention_id": inter_ids[rows_g],
        "assignment_method": "Cell Ranger protospacer call (obs.guide_call)", "assignment_evidence": "guide_detected",
        "evidence_level": "guide_detected", "assignment_confidence": np.nan, "guide_umi": rows_u,
        "is_primary": rows_n == 1, "is_ambiguous": rows_n > 1, "raw_label": rows_raw, "source_file": H5,
        "src_guide_umi_in_matrix": mat_val, "src_umi_matches_matrix": mat_val == rows_u,
        "src_called_umi_fraction_of_cell": np.where(cell_tot[rows_c] > 0, mat_val / np.maximum(cell_tot[rows_c], 1), np.nan),
        "src_cell_total_guide_umi": cell_tot[rows_c],
        "src_called_guide_has_max_umi": (mat_val == cell_max[rows_c]) & (mat_val > 0),
        "src_n_guides_tied_at_max": cell_nmax[rows_c],
        "src_n_guides_called": rows_n.astype(np.int64)})

    # ---------------- features / sidecars / controls ----------------
    feats = pd.DataFrame({"feature_id": gene_ids.values, "source_feature_id": var.index.astype(str),
                          "symbol_source": var.index.astype(str), "ensembl_id_versioned": gene_ids.values,
                          "ensembl_id": gene_ids.str.replace(r"\.\d+$", "", regex=True).values,
                          "id_mapping_status": "source_ensembl", "assay_coverage": "targeted_probe_panel",
                          "feature_type_source": var.feature_types.astype(str).values,
                          "source_order": np.arange(len(var), dtype=np.int64), "src_mt": var.mt.astype(bool).values})
    amap = pd.DataFrame({"intervention_id": inter_ids, "guide_var_name": gnames, "feature_reference_id": fr.id.values,
                         "obs_alias": inter.src_obs_alias.values, "allele": gp.allele.values, "pegRNA_rank": gp.k.values,
                         "single_guide_cells_checked": seen, "argmax_agrees": agree,
                         "argmax_agreement_frac": np.where(seen > 0, agree / np.maximum(seen, 1), np.nan)})
    gd = pd.read_csv(root / GDNA)
    gd_name = gd.sequence_name.str.replace(":", "_", regex=False)
    if not (gd_name.values == fr.name.values[gd.library_id.values]).all():
        raise ValueError("GSE349416 library_id does not index feature_reference rows")
    gd.insert(0, "intervention_id", inter_ids[gd.library_id.values])
    gd.columns = ["intervention_id"] + ["src_" + c.replace("-", "_") for c in gd.columns[1:]]
    with h5py.File(root / H5, "r") as f2:
        ptg = f2["uns/position_to_genes"]
        p2g = pd.DataFrame([(k, ";".join(x.decode() for x in ptg[k][()])) for k in ptg.keys()], columns=["site", "genes_within_1Mb"])
    # controls: one group per synonymous allele (matched PTC at the same position) + unassigned cells per library
    synal = gp[syn].drop_duplicates("allele")
    site_ptc = gp[gp.cls.eq("PTC_NMD")].assign(site=lambda d: d.chrom + ":" + d.pos).groupby("site").allele.apply(lambda s: ";".join(sorted(set(s))))
    syn_cells = ci[ci.is_primary].intervention_id.map(dict(zip(inter_ids, gp.allele))).value_counts()
    ctrl_rows = [dict(control_group_id=f"{DS}:ctrl:syn:{r.allele}", dataset_id=DS, control_type="position_matched_synonymous_edit",
                      control_intervention_ids=";".join(inter_ids[(gp.allele == r.allele).values]),
                      context_keys="same genomic position; library_id/timepoint/replicate as matching keys",
                      eligible_intervention_scope="designed alleles at the same position: " + site_ptc.get(r.chrom + ":" + r.pos, ""),
                      matching_variables="timepoint_value, replicate_id, lane_id", n_cells=int(syn_cells.get(r.allele, 0)),
                      compatibility_notes="synonymous pegRNA at the same site; also a prime-editing event (design only)",
                      confounders="editing efficiency per pegRNA unknown") for r in synal.itertuples()]
    for L in sorted(set(lib)):
        ctrl_rows.append(dict(control_group_id=f"{DS}:ctrl:no_guide:{L}", dataset_id=DS, control_type="no_guide_detected",
                              control_intervention_ids=None, context_keys=f"library_id={L}",
                              eligible_intervention_scope="all pegRNAs in the same library",
                              matching_variables="library_id (lane x sample)", n_cells=int(((state == "none") & (lib == L)).sum()),
                              compatibility_notes="no guide called; may still carry an undetected guide",
                              confounders="guide capture sensitivity"))
    controls = pd.DataFrame(ctrl_rows)

    tables = {
        "cells.parquet": C.write_parquet(cells, out / "cells.parquet", "cells"),
        "interventions.parquet": C.write_parquet(inter, out / "interventions.parquet", "interventions"),
        "variants.parquet": C.write_parquet(variants, out / "variants.parquet", "variants"),
        "cell_interventions.parquet": C.write_parquet(ci, out / "cell_interventions.parquet", "cell_interventions"),
        "features_rna.parquet": C.write_parquet(feats, out / "features_rna.parquet", "features_rna"),
        "controls.parquet": C.write_parquet(controls, out / "controls.parquet", "controls"),
        "guide_alias_map.parquet": C.write_parquet(amap, out / "guide_alias_map.parquet"),
        "guide_cassette_fidelity.parquet": C.write_parquet(gd, out / "guide_cassette_fidelity.parquet"),
        "position_to_genes.parquet": C.write_parquet(p2g, out / "position_to_genes.parquet"),
    }

    # ---------------- validation ----------------
    errs = []
    w_r, w_gs = C.h5ad_matrix_stats(out / "rna.h5ad"), C.h5ad_matrix_stats(out / "guides.h5ad")
    errs += ["rna: " + e for e in C.compare_stats(rstats.summary(), w_r)]
    errs += ["guides: " + e for e in C.compare_stats(gstats.summary(), w_gs)]
    if max_rows is None and (rstats.n_rows != n_all or rstats.nnz != int(indptr[-1])):
        errs.append("full conversion row/nnz mismatch vs source")
    if max_rows is None and int(in_qc.sum()) != len(qc):
        errs.append(f"QC cells found {int(in_qc.sum())} != QC table rows {len(qc)}")
    if set(ci.intervention_id) - set(inter.intervention_id):
        errs.append("cell_interventions reference unknown interventions")
    assigned = int((state != "none").sum())
    if ci.cell_id.nunique() != assigned:
        errs.append(f"cells with guide rows {ci.cell_id.nunique()} != cells with n_guides>0 {assigned}")
    umi_match = float((ci.src_umi_matches_matrix).mean()) if len(ci) else None
    if max_rows is None and umi_match is not None and umi_match < 0.99:
        errs.append(f"only {umi_match:.4f} of guide calls match the guide-count matrix at the mapped column (alias map suspect)")
    low_agree = amap[(amap.single_guide_cells_checked >= 20) & (amap.argmax_agreement_frac < 0.5)]
    validation = {
        "dataset_id": DS, "schema_version": C.SCHEMA_VERSION, "subset_mode": max_rows is not None,
        "status": "validated" if not errs else "failed", "errors": errs,
        "matrix": {"rna_source": rstats.summary(), "rna_written": w_r, "guides_source": gstats.summary(), "guides_written": w_gs},
        "joins": {"cells": int(n), "qc_table": qc_src, "qc_cells_in_scope": int(in_qc.sum()),
                  "author_analysis_set_in_scope": int(cells.src_author_analysis_set.sum()),
                  "obs_single_guide_names": int(len(op)), "obs_names_mapped": int(op.gidx.notna().sum()),
                  "gDNA_rows_mapped": int(len(gd))},
        "labels": {"assignment_state": pd.Series(state).value_counts().to_dict(),
                   "cell_intervention_rows": int(len(ci)), "ambiguous_rows": int(ci.is_ambiguous.sum()),
                   "pegRNAs": int(len(inter)), "designed_alleles": int(len(variants)),
                   "designed_alleles_ref_verified_GRCh38": int(verified.sum()),
                   "measured_per_cell_alleles": 0},
        "alias_map_check": {"call_umi_equals_matrix_value_frac": umi_match,
                            "single_guide_cells_checked": int(seen.sum()), "argmax_agreement": float(agree.sum() / max(seen.sum(), 1)),
                            "guides_with_>=20_cells_and_<50pct_agreement": low_agree.intervention_id.tolist()},
        "features": {"genes": int(len(feats)), "assay_coverage": "targeted_probe_panel"},
        "tables": tables, "runtime_s": T.s(), "peak_rss_gb": C.peak_rss_gb(),
    }
    prov = C.provenance_lookup(root)
    dataset = {
        "dataset_id": DS, "schema_version": C.SCHEMA_VERSION, "title": "PEP-seq prime-editing Perturb-seq, HEK293T-PE7",
        "source_accessions": ["GSE349414", "GSE349416"],
        "source_files": [C.source_record(root, x, prov) for x in (H5, FR, GDNA, qc_src, REFCHK)],
        "submitter_md5": {"raw_counts_h5ad": "77ef7ecdfeda9562d67d6a07d850ebb7", "qc_h5ad": "2459ec429f39631fc024121311db89a8"},
        "modalities": {"rna": {"file": "rna.h5ad", "count_unit": "UMI", "assay": "10x Flex (probe-based)",
                               "assay_coverage": "targeted_probe_panel", "n_features": int(n_genes)},
                       "guides": {"file": "guides.h5ad", "count_unit": "UMI", "note": "sparse copy of dense obsm['guide_counts']"}},
        "genome_build": "GRCh38", "genome_build_confidence": "verified",
        "genome_build_evidence": "all 1,533 designed REF bases equal GRCh38 at the stated 1-based positions (Ensembl REST)",
        "perturbation_semantics": {"intervention_type": "prime_editing", "target_granularity": "designed_nucleotide",
                                   "cell_level_evidence": "guide_detected", "per_cell_genotype": "not measured"},
        "cell_genotypes": "absent - guide calls and GSE349416 cassette fidelity are not genomic edit genotypes",
        "noncanonical_sources": {"qc_h5ad_X": "normalize_total+log1p (not used as counts)",
                                 "qc_h5ad_raw.X": "not used; canonical counts come from the raw-count h5ad"},
        "transformations": ["X float32 -> int32 after integer/nonnegative verification, values unchanged",
                            "obsm['guide_counts'] dense float32 -> sparse int32 guides.h5ad in row blocks",
                            "obs '_gN' guide aliases mapped to guide_var '-k' names by allele + rank (N = k + 1)",
                            "cell_id = dataset|lane_sample|barcode"],
        "filters": "none - all 1,200,369 called cells retained; qc_pass / src_author_analysis_set flag author subsets",
        "anomalies": ["obs guide names carry sQTL/Other classes and different target-gene IDs for some alleles (kept as src_obs_class / src_obs_gene)",
                      "argmax of guide counts disagrees with the Cell Ranger call for ~2.6% of single-guide cells (threshold-based calling)"],
        "environment": C.environment_info(root),
    }
    C.write_json(validation, out / "validation.json")
    C.write_yaml(dataset, out / "dataset.yaml")
    C.log(f"{DS}: {validation['status']} errors={errs[:5]} ({T.s()} s)")
    return validation


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root", type=Path)
    ap.add_argument("out_root", type=Path)
    ap.add_argument("--max-rows", type=int, default=None)
    ap.add_argument("--step", type=int, default=20_000)
    a = ap.parse_args()
    v = convert(a.root, a.out_root, a.max_rows, a.step)
    sys.exit(0 if v["status"] == "validated" else 1)


if __name__ == "__main__":
    main()
