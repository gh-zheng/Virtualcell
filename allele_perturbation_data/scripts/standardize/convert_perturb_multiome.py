"""Convert Perturb-multiome (GSE274113) to schema v1.

Source facts (verified): per replicate a 10x ARC h5 (Gene Expression + Peaks, features x cells CSC) and a
10x h5 with Gene Expression + 63 CRISPR guide features (CROP-seq); author metadata CSV with guide/target/
timepoint/cell type (every other line empty); GRCh38 stated in GEO sample records; peak sets differ per
replicate; GSM8443612 rep2 fragment file truncated at the GEO source (fragments are not used here).
GEO records do not state nuclease KO vs CRISPRi, so intervention_type = 'unknown' (gene-level target).

Output: <OUT>/perturb_multiome_gse274113/
  multiome/<rep>.h5mu   paired same-cell mod['rna'] (36,601 genes) + mod['atac'] (native replicate peaks)
  rna.h5ad              all replicates' RNA (identical gene list) - convenience copy of mod['rna'] blocks
  guides.h5ad           CRISPR guide UMI counts for all guide-library barcodes (incl. barcodes absent from ARC)
  cells.parquet, interventions.parquet, cell_interventions.parquet, features_rna.parquet,
  features_atac.parquet, controls.parquet, variants.parquet (empty), dataset.yaml, validation.json
Usage: python -I scripts/standardize/convert_perturb_multiome.py <DATA_ROOT> <OUT_ROOT> [--replicates rep9 rep10]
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

DS = "perturb_multiome_gse274113"
RAW = "raw/PerturbMultiome"


def read_10x(path: Path):
    with h5py.File(path, "r") as f:
        m = f["matrix"]
        shape = tuple(int(x) for x in m["shape"][:])
        X = sp.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=shape)
        dec = lambda k: np.array([x.decode() for x in m[k][:]])
        feats = pd.DataFrame({"id": dec("features/id"), "name": dec("features/name"),
                              "feature_type": dec("features/feature_type"), "genome": dec("features/genome")})
        bcs = dec("barcodes")
    return X.T.tocsr(), feats, bcs  # cells x features


def rep_number(r: str) -> int:
    return int(r[3:])


def convert(root: Path, out_root: Path, reps_sel):
    import anndata as ad
    import mudata as md
    md.set_options(pull_on_update=False)
    T = C.Timer()
    out = out_root / DS
    (out / "multiome").mkdir(parents=True, exist_ok=True)
    arc_files = {re.search(r"_(rep\d+)_", p.name).group(1): p for p in (root / RAW).glob("GSE274113_rep*_filtered_feature_bc_matrix.h5")}
    reps = sorted(arc_files, key=rep_number) if not reps_sel else reps_sel
    meta_rel = f"{RAW}/GSE274113_annotated_metadata.csv.gz"
    meta_raw = pd.read_csv(root / meta_rel, index_col=0, low_memory=False)
    blank = meta_raw.isna().all(axis=1) & meta_raw.index.isna()
    meta = meta_raw[~blank].copy()
    assert meta.index.notna().all() and meta.index.is_unique, "annotated metadata index"
    rep_tp = meta.groupby("replicate").Timepoint.agg(lambda s: s.unique().tolist())
    assert all(len(v) == 1 for v in rep_tp), "a replicate maps to >1 timepoint"
    rep_tp = rep_tp.map(lambda v: v[0])

    src_stats, wr_stats, cells_parts, ci_parts, guide_blocks, guide_obs, featatac_parts = {}, {}, [], [], [], [], []
    rna_writer, gene_ref, guide_names_ref = None, None, None
    rna_stats_all = C.MatrixStats()
    guide_stats_src = C.MatrixStats()       # guide-library source stream (guide features only), all barcodes
    rna_obs_all = []
    files_used = [meta_rel]
    try:
        for rep in reps:
            C.log(f"{rep}: reading ARC h5")
            arc_rel = str(arc_files[rep].relative_to(root)).replace("\\", "/")
            g_rel = f"{RAW}/GSE274113_filtered_feature_bc_matrix_{rep_number(rep)}.h5"
            ann_rel = next(str(p.relative_to(root)).replace("\\", "/") for p in (root / RAW).glob(f"GSM*_{rep}_atac_peak_annotation.tsv.gz"))
            files_used += [arc_rel, g_rel, ann_rel]
            X, feats, bcs = read_10x(root / arc_rel)
            is_g, is_p = (feats.feature_type == "Gene Expression").values, (feats.feature_type == "Peaks").values
            assert is_g.sum() + is_p.sum() == len(feats), "unexpected feature types in ARC h5"
            genes = feats[is_g].reset_index(drop=True)
            if gene_ref is None:
                gene_ref = genes
                rna_writer = C.StreamingH5adWriter(out / "rna.h5ad", n_cols=len(genes))
            assert genes.id.equals(gene_ref.id), f"{rep}: gene list differs from first replicate"
            cell_ids = C.make_cell_ids(DS, [rep] * len(bcs), bcs)
            C.assert_unique(cell_ids, f"{rep} cell_id")
            s_r, s_a = C.MatrixStats(), C.MatrixStats()
            Xr = C.to_count_block(X[:, is_g], s_r)
            Xa = C.to_count_block(X[:, is_p], s_a)
            del X
            rna_stats_all.update(Xr.astype(np.float64))
            rna_writer.append(Xr)
            rna_obs_all.append(cell_ids)
            peaks = feats[is_p].reset_index(drop=True)
            pk = peaks.id.str.extract(r"^(?P<chrom>[^:]+):(?P<start>\d+)-(?P<end>\d+)$")
            assert pk.notna().all().all(), f"{rep}: unparsable peak ids"
            fsid = f"{DS}:{rep}:peaks_native"
            atac_ids = (rep + ":" + peaks.id).values
            annot = pd.read_csv(root / ann_rel, sep="\t")
            annot["id"] = annot.chrom + ":" + annot.start.astype(str) + "-" + annot.end.astype(str)
            agg = annot.groupby("id").agg(gene=("gene", lambda s: ";".join(map(str, s))),
                                          distance=("distance", lambda s: ";".join(map(str, s))),
                                          peak_type=("peak_type", lambda s: ";".join(map(str, s))))
            fa = pd.DataFrame({"feature_id": atac_ids, "source_feature_id": peaks.id.values, "feature_space_id": fsid,
                               "chrom": pk.chrom.values, "start": pk.start.astype(np.int64).values,
                               "end": pk.end.astype(np.int64).values,
                               "coordinate_convention": "as in 10x Cell Ranger ARC features (chrom:start-end); not re-based",
                               "genome_build": "GRCh38", "genome_build_confidence": "stated_by_source",
                               "source_order": np.arange(len(peaks), dtype=np.int64),
                               "src_replicate": rep,
                               "src_peak_annotation_gene": agg.gene.reindex(peaks.id).values,
                               "src_peak_annotation_distance": agg.distance.reindex(peaks.id).values,
                               "src_peak_type": agg.peak_type.reindex(peaks.id).values})
            featatac_parts.append(fa)
            obs = pd.DataFrame({"sample_id": rep, "source_cell_id": bcs}, index=pd.Index(cell_ids, name="cell_id"))
            rna = ad.AnnData(X=Xr, obs=obs.copy(), var=pd.DataFrame({"source_feature_id": genes.id.values, "symbol_source": genes.name.values},
                                                                   index=pd.Index(genes.id.values, name="feature_id")))
            atac = ad.AnnData(X=Xa, obs=obs.copy(), var=pd.DataFrame({"source_feature_id": peaks.id.values, "feature_space_id": fsid},
                                                                    index=pd.Index(atac_ids, name="feature_id")))
            mdat = md.MuData({"rna": rna, "atac": atac})
            mdat.uns["schema_version"] = C.SCHEMA_VERSION
            mdat.uns["X_semantics"] = "raw counts: rna = UMI (Gene Expression), atac = Cell Ranger ARC peak counts (native replicate peaks)"
            h5mu = out / "multiome" / f"{rep}.h5mu"
            tmp = C.atomic_path(h5mu)
            mdat.write(tmp, compression="gzip")
            C.commit(tmp, h5mu)
            src_stats[rep] = {"rna": s_r.summary(), "atac": s_a.summary()}
            wr_stats[rep] = {"rna": C.h5ad_matrix_stats(h5mu, "mod/rna/X"), "atac": C.h5ad_matrix_stats(h5mu, "mod/atac/X")}

            # guide library (CROP-seq) - keep guide features only (its GEX duplicates the ARC GEX library run)
            G, gfeats, gbcs = read_10x(root / g_rel)
            is_crispr = (gfeats.feature_type == "CRISPR Guide Capture").values
            gnames = gfeats.name[is_crispr].values
            if guide_names_ref is None:
                guide_names_ref = gnames
            assert (gnames == guide_names_ref).all(), f"{rep}: guide feature list differs"
            guide_blocks.append(C.to_count_block(G[:, is_crispr], guide_stats_src))
            gcell = C.make_cell_ids(DS, [rep] * len(gbcs), gbcs)
            guide_obs.append(pd.DataFrame({"sample_id": rep, "source_cell_id": gbcs, "in_arc": np.isin(gcell, cell_ids)},
                                          index=pd.Index(gcell, name="cell_id")))

            # cells for this replicate (all ARC barcodes)
            key = rep + "_" + pd.Series(bcs)
            m = meta.reindex(key.values)
            ann = m["perturbation"].notna().values
            cells_parts.append(pd.DataFrame({
                "cell_id": cell_ids, "source_cell_id": bcs, "dataset_id": DS, "sample_id": rep, "library_id": rep,
                "lane_id": None, "replicate_id": rep, "batch_id": rep, "donor_id": None, "cell_line": None,
                "cell_type": m["new_CellType"].values, "cell_type_source": np.where(ann, "author new_CellType", None),
                "timepoint_value": float(rep_tp[rep].split()[1]), "timepoint_unit": "day",
                "treatment": None, "dose": np.nan, "dose_unit": None,
                "condition_source": "timepoint from replicate (each replicate has one Timepoint in author metadata)",
                "has_rna": True, "has_atac": True, "has_adt": False,
                "qc_pass": pd.array(np.where(ann, True, pd.NA), dtype="boolean"),
                "qc_reason": np.where(ann, "in author annotated metadata", "not in author annotated metadata (reason not provided by source)"),
                "assignment_state": np.where(ann, "single", "unknown"), "n_interventions": ann.astype(np.int64),
                "source_file": arc_rel,
                "src_in_author_metadata": ann, "src_perturbation": m["perturbation"].values,
                "src_perturbation_name": m["perturbation_name"].values, "src_target": m["target"].values,
                "src_new_CellType": m["new_CellType"].values, "src_annotation_simplified": m["annotation_simplified"].values,
                "src_nCount_RNA": m["nCount_RNA"].values, "src_nFeature_RNA": m["nFeature_RNA"].values,
                "src_nCount_atac": m["nCount_atac"].values, "src_nFeature_atac": m["nFeature_atac"].values}))
            gi = {g: i for i, g in enumerate(gnames)}
            gidx = pd.Series(np.arange(len(gbcs)), index=gcell)
            Gc = guide_blocks[-1].tocsr()
            sel = np.where(ann)[0]
            umi = []
            for i in sel:
                row = gidx.get(cell_ids[i])
                sp_ = m["perturbation"].iloc[i]
                umi.append(int(Gc[row, gi[sp_]]) if row is not None and sp_ in gi else None)
            ci_parts.append(pd.DataFrame({
                "cell_id": cell_ids[sel], "intervention_id": DS + ":guide:" + m["perturbation"].iloc[sel].values,
                "assignment_method": "author annotated metadata (perturbation column)", "assignment_evidence": "guide_detected",
                "evidence_level": "guide_detected", "assignment_confidence": np.nan,
                "guide_umi": pd.array(umi, dtype="Int64"), "is_primary": True, "is_ambiguous": False,
                "raw_label": m["perturbation_name"].iloc[sel].values, "source_file": meta_rel}))
            C.log(f"{rep}: {len(bcs)} cells, {len(peaks)} peaks, annotated {int(ann.sum())} ({T.s()} s)")
        all_ids = np.concatenate(rna_obs_all)
        rna_obs = pd.DataFrame({"sample_id": [c.split("|")[1] for c in all_ids]}, index=pd.Index(all_ids, name="cell_id"))
        rna_var = pd.DataFrame({"source_feature_id": gene_ref.id.values, "symbol_source": gene_ref.name.values},
                               index=pd.Index(gene_ref.id.values, name="feature_id"))
        rna_writer.close(rna_obs, rna_var, uns={"schema_version": C.SCHEMA_VERSION, "dataset_id": DS, "count_unit": "UMI",
                                                "note": "concatenation of multiome/<rep>.h5mu mod['rna'] in replicate order"})
    except BaseException:
        if rna_writer is not None:
            rna_writer.abort()
        raise

    # guides.h5ad
    gobs = pd.concat(guide_obs)
    gX = sp.vstack(guide_blocks).tocsr()
    gvar = pd.DataFrame({"source_feature_id": guide_names_ref, "guide_spacer": guide_names_ref},
                        index=pd.Index(guide_names_ref, name="feature_id"))
    gad = ad.AnnData(X=gX.astype(np.int32), obs=gobs, var=gvar)
    gad.uns["X_semantics"] = "raw CRISPR guide-capture UMI counts (CROP-seq), all guide-library barcodes"
    tmp = C.atomic_path(out / "guides.h5ad"); gad.write_h5ad(tmp, compression="gzip"); C.commit(tmp, out / "guides.h5ad")
    guides_written = C.h5ad_matrix_stats(out / "guides.h5ad")

    cells = pd.concat(cells_parts, ignore_index=True)
    C.assert_unique(cells.cell_id, "cell_id")
    ci = pd.concat(ci_parts, ignore_index=True)

    # interventions from author metadata (spacer -> name/target), checked to be a function
    gm = meta.groupby("perturbation").agg(name=("perturbation_name", "unique"), target=("target", "unique"))
    assert gm.name.map(len).eq(1).all() and gm.target.map(len).eq(1).all(), "spacer maps to >1 name/target"
    inter = pd.DataFrame({"spacer": gm.index, "name": gm.name.map(lambda v: v[0]).values, "target": gm.target.map(lambda v: v[0]).values})
    nt = inter.target.eq("NT")
    # authors label both true non-targeting (NT_*) and AAVS1 safe-harbor cutting guides as target 'NT'
    ctrl_type = np.where(~nt, "none", np.where(inter.name.str.upper().str.startswith("AAVS1"), "safe_harbor_targeting_guide", "non_targeting_guide"))
    inter_df = pd.DataFrame({
        "intervention_id": DS + ":guide:" + inter.spacer, "dataset_id": DS, "source_intervention_label": inter.name,
        "intervention_type": np.where(nt, "control", "unknown"), "target_granularity": np.where(nt, "none", "gene"),
        "evidence_level": "guide_detected", "causal_design": "unknown",
        "target_gene_source": np.where(nt, np.where(ctrl_type == "safe_harbor_targeting_guide", "AAVS1 (safe harbor)", None), inter.target),
        "target_gene_ensembl": None,
        "guide_id": inter.name, "guide_spacer": inter.spacer, "pegRNA_id": None, "intended_variant_id": None,
        "protein_change": None, "construct_id": None, "is_control": nt.values,
        "control_type": ctrl_type, "src_author_target": inter.target.values,
        "protocol": "CROP-seq guide in 10x Multiome; nuclease KO vs CRISPRi not stated in GEO records inspected",
        "publication_reference": "PMID 40179192",
        "src_guide_feature_present": inter.spacer.isin(guide_names_ref).values})
    feats_rna = pd.DataFrame({"feature_id": gene_ref.id.values, "source_feature_id": gene_ref.id.values,
                              "symbol_source": gene_ref.name.values, "ensembl_id_versioned": gene_ref.id.values,
                              "ensembl_id": gene_ref.id.str.replace(r"\.\d+$", "", regex=True).values,
                              "id_mapping_status": "source_ensembl", "assay_coverage": "whole_transcriptome",
                              "feature_type_source": "Gene Expression", "source_order": np.arange(len(gene_ref), dtype=np.int64)})
    feats_atac = pd.concat(featatac_parts, ignore_index=True)
    variants = pd.DataFrame({c: pd.Series(dtype="object") for c in C.SCHEMA["tables"]["variants"]["columns"]})
    variants["pos_1based"] = variants["pos_1based"].astype("int64")
    sp2ct = dict(zip(inter.spacer, ctrl_type))
    cells_ct = cells.src_perturbation.map(sp2ct)
    controls = pd.DataFrame([dict(
        control_group_id=f"{DS}:ctrl:{ct}:{rep}", dataset_id=DS, control_type=ct,
        control_intervention_ids=";".join(inter_df.intervention_id[inter_df.control_type == ct]),
        context_keys=f"replicate_id={rep}; timepoint_value={rep_tp[rep]}", eligible_intervention_scope="guides in the same replicate",
        matching_variables="replicate_id (implies timepoint); cell_type optional",
        n_cells=int(((cells_ct == ct) & (cells.replicate_id == rep)).sum()),
        compatibility_notes=("non-targeting guides (no genomic cut)" if ct == "non_targeting_guide" else
                             "AAVS1 safe-harbor guides: genomic cut at a neutral locus; author label 'NT'") +
                            "; same replicate/timepoint; differentiation state varies by cell",
        confounders="differentiation stage composition") for rep in reps
        for ct in ("non_targeting_guide", "safe_harbor_targeting_guide")])

    tables = {
        "cells.parquet": C.write_parquet(cells, out / "cells.parquet", "cells"),
        "interventions.parquet": C.write_parquet(inter_df, out / "interventions.parquet", "interventions"),
        "cell_interventions.parquet": C.write_parquet(ci, out / "cell_interventions.parquet", "cell_interventions"),
        "variants.parquet": C.write_parquet(variants, out / "variants.parquet", "variants"),
        "features_rna.parquet": C.write_parquet(feats_rna, out / "features_rna.parquet", "features_rna"),
        "features_atac.parquet": C.write_parquet(feats_atac, out / "features_atac.parquet", "features_atac"),
        "controls.parquet": C.write_parquet(controls, out / "controls.parquet", "controls"),
    }

    # ---------------- validation ----------------
    errs = []
    for rep in reps:
        for mod in ("rna", "atac"):
            errs += [f"{rep}/{mod}: {e}" for e in C.compare_stats(src_stats[rep][mod], wr_stats[rep][mod])]
    rna_written = C.h5ad_matrix_stats(out / "rna.h5ad")
    errs += [f"rna.h5ad: {e}" for e in C.compare_stats(rna_stats_all.summary(), rna_written)]
    errs += [f"guides.h5ad: {e}" for e in C.compare_stats(guide_stats_src.summary(), guides_written)]
    meta_in_scope = meta[meta.replicate.isin(reps)]
    meta_ids = C.make_cell_ids(DS, meta_in_scope.replicate.values, meta_in_scope.index.str.split("_", n=1).str[1].values)
    found = pd.Index(meta_ids).isin(cells.cell_id)
    if not found.all():
        errs.append(f"{int((~found).sum())} annotated metadata cells not found in ARC h5")
    if set(ci.intervention_id) - set(inter_df.intervention_id):
        errs.append("cell_interventions reference unknown interventions")
    g_missing = int(ci.guide_umi.isna().sum())
    validation = {
        "dataset_id": DS, "schema_version": C.SCHEMA_VERSION, "subset_mode": bool(reps_sel),
        "status": "validated" if not errs else "failed", "errors": errs,
        "matrix": {"per_replicate_source": src_stats, "per_replicate_written": wr_stats,
                   "rna_h5ad_source": rna_stats_all.summary(), "rna_h5ad_written": rna_written,
                   "guides_h5ad_source": guide_stats_src.summary(), "guides_h5ad_written": guides_written},
        "pairing": {"paired_same_cell_rna_atac": int(len(cells)), "rna_only": 0, "atac_only": 0,
                    "basis": "same 10x ARC barcode within replicate (one h5 holds both feature types)"},
        "joins": {"annotated_metadata_rows_raw": int(len(meta_raw)), "blank_rows_removed": int(blank.sum()),
                  "annotated_cells_in_scope": int(len(meta_in_scope)), "annotated_cells_found_in_arc": int(found.sum()),
                  "arc_cells": int(len(cells)), "guide_library_barcodes": int(len(gobs)),
                  "guide_barcodes_in_arc": int(gobs.in_arc.sum()), "guide_only_barcodes": int((~gobs.in_arc).sum()),
                  "guide_only_note": "guide-library barcodes without an ARC cell have no RNA/ATAC counts; they are kept only as guides.h5ad rows (obs.in_arc = False) and are not cells",
                  "arc_cells_without_guide_barcode": int(len(cells) - gobs.in_arc.sum()),
                  "assigned_cells_missing_guide_umi": g_missing},
        "labels": {"assignment_state": cells.assignment_state.value_counts().to_dict(),
                   "targets_incl_NT": int(inter.target.nunique()), "guides": int(len(inter_df)),
                   "cells_per_target": cells.src_target.value_counts().to_dict()},
        "features": {"genes": int(len(feats_rna)), "peaks_per_replicate": feats_atac.groupby("src_replicate").size().to_dict(),
                     "shared_peak_space": False},
        "anomalies": ["GSM8443612_rep2_atac_fragments.tsv.gz truncated at GEO source: fragment re-counting for rep2 quarantined; ARC peak counts used",
                      "annotated metadata has an empty line after every data line (removed only when entire row and index empty)",
                      "replicates 11 and 15 absent from GEO (not inferred)",
                      "137,604 annotated cells (not the 133,022 quoted in the task brief)"],
        "tables": tables, "runtime_s": T.s(), "peak_rss_gb": C.peak_rss_gb(),
    }
    prov = C.provenance_lookup(root)
    dataset = {
        "dataset_id": DS, "schema_version": C.SCHEMA_VERSION, "title": "Perturb-multiome TF perturbations in erythroid differentiation",
        "source_accessions": ["GSE274113"], "publication_reference": "PMID 40179192",
        "source_files": [C.source_record(root, f, prov) for f in files_used],
        "modalities": {
            "multiome": {"files": [f"multiome/{r}.h5mu" for r in reps], "paired_same_cell": True},
            "rna": {"count_unit": "UMI", "assay": "10x Multiome GEX", "assay_coverage": "whole_transcriptome", "feature_ids": "Ensembl (source)"},
            "atac": {"count_unit": "unknown", "count_unit_note": "Cell Ranger ARC peak count matrix values (cut-site/fragment counting rule not restated in GEO)",
                     "feature_space": "native per-replicate peaks, not harmonized", "genome_build": "GRCh38", "genome_build_confidence": "stated_by_source"},
            "guides": {"file": "guides.h5ad", "count_unit": "UMI", "note": "guide features only"}},
        "genome_build": "GRCh38", "genome_build_confidence": "stated_by_source",
        "perturbation_semantics": {"intervention_type": "unknown (gene-targeting CROP-seq guides; KO vs CRISPRi not stated)",
                                   "target_granularity": "gene", "evidence_level": "guide_detected (author assignment)"},
        "cell_genotypes": "absent", "variants": "empty by design",
        "fragments": {"location": "TACC only", "rep2": "quarantined: GEO source file truncated (no BGZF EOF; size 3,052,699,648 B)"},
        "transformations": ["10x CSC features x cells transposed to CSR cells x features; GEX and Peaks split by feature_type",
                            "values unchanged, cast to int32 after integer/nonnegative checks",
                            "cell_id = dataset|repN|barcode; ATAC feature_id = repN:<peak>"],
        "filters": "none - all ARC barcodes retained; author-annotated subset flagged (src_in_author_metadata)",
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
    ap.add_argument("--replicates", nargs="+", default=None)
    a = ap.parse_args()
    v = convert(a.root, a.out_root, a.replicates)
    sys.exit(0 if v["status"] == "validated" else 1)


if __name__ == "__main__":
    main()
