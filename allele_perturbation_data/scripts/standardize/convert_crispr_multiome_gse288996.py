"""Convert GSE288996 (CRISPR + RNA + ATAC in one cell; K562 DMSO/dasatinib, iPSC) to schema v1.

Source facts (verified): per sample a MatrixMarket matrix (cellranger-arc 2.0.1 header), FEATURES x CELLS,
holding Gene Expression + Peaks together; features.tsv (id, name, type, chrom, start, end); the 'ATAC' and
'GEX/RNA' matrix uploads are byte-identical copies (iPSC MD5 verified; all pairs same size); guide files hold
LIBRARY-LEVEL guide totals only -> no per-cell perturbation assignment exists in the processed files.

Output: <OUT>/crispr_multiome_gse288996/{multiome/<sample>.h5mu, cells.parquet, interventions.parquet (library
guide list), cell_interventions.parquet (empty by design), features_rna.parquet, features_atac.parquet,
controls.parquet, variants.parquet (empty), guide_library_totals.parquet, dataset.yaml, validation.json}
Usage: python -I scripts/standardize/convert_crispr_multiome_gse288996.py <DATA_ROOT> <OUT_ROOT> [--samples K562_DMSO_RNA_1 ...]
"""
import argparse
import gzip
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).parent))
import common as C  # noqa: E402

DS = "crispr_multiome_gse288996"
RAW = "raw/CAT_ATAC"
# sample key -> (matrix prefix, cell line, treatment, replicate, guide file)
SAMPLES = {
    "iPSC": ("GSM8780554_iPSC_GEX_", "iPSC", None, "1", "GSM8780555_iPSC_guideRNA.txt.gz"),
    "K562_DMSO_1": ("GSM8780566_K562_DMSO_RNA_1_", "K562", "DMSO", "1", "GSM8780562_K562_DMSO_guideRNA_1.txt.gz"),
    "K562_DMSO_2": ("GSM8780567_K562_DMSO_RNA_2_", "K562", "DMSO", "2", "GSM8780563_K562_DMSO_guideRNA_2.txt.gz"),
    "K562_Dasatinib_1": ("GSM8780564_K562_Dasatinib_RNA_1_", "K562", "dasatinib", "1", "GSM8780560_K562_Dasatinib_guideRNA_1.txt.gz"),
    "K562_Dasatinib_2": ("GSM8780565_K562_Dasatinib_RNA_2_", "K562", "dasatinib", "2", "GSM8780561_K562_Dasatinib_guideRNA_2.txt.gz"),
}
ATAC_BARCODES = {"iPSC": "GSM8780553_iPSC_ATAC_barcodes.tsv.gz", "K562_DMSO_1": "GSM8780558_K562_DMSO_ATAC_1_barcodes.tsv.gz",
                 "K562_DMSO_2": "GSM8780559_K562_DMSO_ATAC_2_barcodes.tsv.gz",
                 "K562_Dasatinib_1": "GSM8780556_K562_Dasatinib_ATAC_1_barcodes.tsv.gz",
                 "K562_Dasatinib_2": "GSM8780557_K562_Dasatinib_ATAC_2_barcodes.tsv.gz"}
# Author per-cell guide calls (K562 only), released by the authors in ucsf-lgr/catatac_public issue #1
# (https://github.com/user-attachments/files/24301189/guide_caller_calls.zip): per sample a boolean cells x guides
# data.frame (<S>_calls.rds; rownames = ARC barcodes, columns 'GENE-n') and per-guide UMI thresholds (<S>_thresholds.csv)
CALLS_ZIP = f"{RAW}/author_guide_calls/guide_caller_calls.zip"
CALLS_SAMPLE = {"DMSO1": "K562_DMSO_1", "DMSO2": "K562_DMSO_2", "DASA1": "K562_Dasatinib_1", "DASA2": "K562_Dasatinib_2"}
CALLS_METHOD = "author guide caller: per-guide UMI threshold per sample (guide_caller_calls.zip, ucsf-lgr/catatac_public issue #1)"


def read_author_calls(path: Path):
    """-> (long table of called guides, per-cell table, thresholds) from the authors' zip. Requires pyreadr."""
    import tempfile
    import zipfile
    import pyreadr
    long_rows, cell_rows, thr = [], [], []
    with zipfile.ZipFile(path) as z, tempfile.TemporaryDirectory() as td:
        for short, sample in CALLS_SAMPLE.items():
            member = f"guide_caller_calls/{short}/{short}_calls.rds"
            z.extract(member, td)
            df = next(iter(pyreadr.read_r(str(Path(td) / member)).values()))
            if not all(df[c].dtype == bool for c in df.columns):
                raise ValueError(f"{member}: expected boolean guide-call columns")
            M = df.to_numpy()
            gid = [c.replace("-", "_") for c in df.columns]
            n = M.sum(1)
            cell_rows.append(pd.DataFrame({"sample_id": sample, "barcode": df.index.astype(str), "n_called": n.astype(np.int64)}))
            r, c = np.nonzero(M)
            long_rows.append(pd.DataFrame({"sample_id": sample, "barcode": df.index.astype(str).values[r],
                                           "guide_id": np.asarray(gid)[c], "raw_label": df.columns.values[c],
                                           "n_called": n[r].astype(np.int64), "source_member": member}))
            t = pd.read_csv(z.open(f"guide_caller_calls/{short}/{short}_thresholds.csv"), sep="\t")
            t["sample_id"] = sample
            t["guide_id"] = t.guide_name.str.replace(".", "_", regex=False)
            t["threshold_umi"] = pd.to_numeric(t.threshold.astype(str).replace({"Inf": "inf"}), errors="coerce")
            t["threshold_is_inf"] = np.isinf(t.threshold_umi)
            t.loc[t.threshold_is_inf, "threshold_umi"] = np.nan
            thr.append(t[["sample_id", "guide_id", "guide_name", "threshold_umi", "threshold_is_inf"]])
    return pd.concat(long_rows, ignore_index=True), pd.concat(cell_rows, ignore_index=True), pd.concat(thr, ignore_index=True)


def parse_guides(path: Path) -> pd.DataFrame:
    tok = gzip.open(path, "rt").read().split()
    if len(tok) % 2:
        raise ValueError(f"{path.name}: odd token count")
    a, b = tok[0::2], tok[1::2]
    # orientation differs between files: K562 files are 'count name', the iPSC file is 'NAME_k=1<TAB>count'
    if all(x.isdigit() for x in a) and not all(x.isdigit() for x in b):
        cnt, name = a, b
    elif all(x.isdigit() for x in b) and not all(x.isdigit() for x in a):
        cnt, name = b, a
    else:
        raise ValueError(f"{path.name}: cannot tell guide names from counts")
    return pd.DataFrame({"guide_label": name, "library_umi_total": pd.to_numeric(cnt, errors="coerce")})


def convert(root: Path, out_root: Path, samples_sel):
    import anndata as ad
    import mudata as md
    md.set_options(pull_on_update=False)
    T = C.Timer()
    out = out_root / DS
    (out / "multiome").mkdir(parents=True, exist_ok=True)
    keys = samples_sel or list(SAMPLES)
    cells_parts, fr_parts, fa_parts, glib, stats, files = [], {}, [], [], {}, []
    gene_ref = None
    for k in keys:
        pre, line, treat, rep, gfile = SAMPLES[k]
        mrel, frel, brel = f"{RAW}/{pre}matrix.mtx.gz", f"{RAW}/{pre}features.tsv.gz", f"{RAW}/{pre}barcodes.tsv.gz"
        files += [mrel, frel, brel, f"{RAW}/{ATAC_BARCODES[k]}", f"{RAW}/{gfile}"]
        C.log(f"{k}: reading {mrel}")
        M = scipy.io.mmread(root / mrel)           # features x cells, integer
        X = sp.csr_matrix(M.T)
        del M
        feats = pd.read_csv(root / frel, sep="\t", header=None, names=["id", "name", "type", "chrom", "start", "end"])
        bcs = pd.read_csv(root / brel, header=None)[0].astype(str).values
        atac_bcs = pd.read_csv(root / f"{RAW}/{ATAC_BARCODES[k]}", header=None)[0].astype(str).values
        if not np.array_equal(bcs, atac_bcs):
            raise ValueError(f"{k}: RNA and ATAC barcode files differ")
        assert X.shape == (len(bcs), len(feats)), (X.shape, len(bcs), len(feats))
        is_g, is_p = (feats.type == "Gene Expression").values, (feats.type == "Peaks").values
        assert is_g.sum() + is_p.sum() == len(feats)
        genes, peaks = feats[is_g].reset_index(drop=True), feats[is_p].reset_index(drop=True)
        if gene_ref is None:
            gene_ref = genes
        assert genes.id.equals(gene_ref.id), f"{k}: gene list differs"
        s_r, s_a = C.MatrixStats(), C.MatrixStats()
        Xr, Xa = C.to_count_block(X[:, is_g], s_r), C.to_count_block(X[:, is_p], s_a)
        del X
        cid = C.make_cell_ids(DS, [k] * len(bcs), bcs)
        C.assert_unique(cid, "cell_id")
        fsid = f"{DS}:{k}:peaks_native"
        aid = (k + ":" + peaks.id).values
        obs = pd.DataFrame({"sample_id": k, "source_cell_id": bcs}, index=pd.Index(cid, name="cell_id"))
        rna = ad.AnnData(Xr, obs=obs.copy(), var=pd.DataFrame({"source_feature_id": genes.id.values, "symbol_source": genes.name.values},
                                                              index=pd.Index(genes.id.values, name="feature_id")))
        atac = ad.AnnData(Xa, obs=obs.copy(), var=pd.DataFrame({"source_feature_id": peaks.id.values, "feature_space_id": fsid},
                                                               index=pd.Index(aid, name="feature_id")))
        mdat = md.MuData({"rna": rna, "atac": atac})
        mdat.uns["schema_version"] = C.SCHEMA_VERSION
        mdat.uns["X_semantics"] = "raw counts: rna = UMI (Gene Expression), atac = Cell Ranger ARC peak counts (native sample peaks)"
        h5mu = out / "multiome" / f"{k}.h5mu"
        tmp = C.atomic_path(h5mu); mdat.write(tmp, compression="gzip"); C.commit(tmp, h5mu)
        stats[k] = {"source": {"rna": s_r.summary(), "atac": s_a.summary()},
                    "written": {"rna": C.h5ad_matrix_stats(h5mu, "mod/rna/X"), "atac": C.h5ad_matrix_stats(h5mu, "mod/atac/X")}}
        fa_parts.append(pd.DataFrame({
            "feature_id": aid, "source_feature_id": peaks.id.values, "feature_space_id": fsid, "chrom": peaks.chrom.astype(str).values,
            "start": peaks.start.astype(np.int64).values, "end": peaks.end.astype(np.int64).values,
            "coordinate_convention": "as in cellranger-arc features.tsv (start/end columns); not re-based",
            "genome_build": "GRCh38", "genome_build_confidence": "inferred",
            "source_order": np.arange(len(peaks), dtype=np.int64), "src_sample": k}))
        g = parse_guides(root / f"{RAW}/{gfile}")
        g["sample_id"] = k
        glib.append(g)
        cells_parts.append(pd.DataFrame({
            "cell_id": cid, "source_cell_id": bcs, "dataset_id": DS, "sample_id": k, "library_id": k, "lane_id": None,
            "replicate_id": rep, "batch_id": k, "donor_id": None, "cell_line": line, "cell_type": None, "cell_type_source": None,
            "timepoint_value": np.nan, "timepoint_unit": None, "treatment": treat, "dose": np.nan, "dose_unit": None,
            "condition_source": "GEO sample title" if treat else None, "has_rna": True, "has_atac": True, "has_adt": False,
            "qc_pass": pd.array([pd.NA] * len(bcs), dtype="boolean"),
            "qc_reason": "cells in cellranger-arc filtered matrix; no further author QC flag provided",
            "assignment_state": "unknown", "n_interventions": np.zeros(len(bcs), np.int64), "source_file": mrel}))
        C.log(f"{k}: {len(bcs)} cells, {len(peaks)} peaks ({T.s()} s)")

    cells = pd.concat(cells_parts, ignore_index=True)
    C.assert_unique(cells.cell_id, "cell_id")
    gl = pd.concat(glib, ignore_index=True)
    gl["guide_id"] = gl.guide_label.str.replace(r"=\d+$", "", regex=True)      # iPSC labels carry '=1'
    lib = gl.groupby("guide_id").agg(labels=("guide_label", lambda s: ";".join(sorted(set(s)))),
                                     samples=("sample_id", lambda s: ";".join(sorted(set(s))))).reset_index()
    is_ctrl = lib.guide_id.str.upper().str.startswith("NTC")
    tgt = lib.guide_id.str.rsplit("_", n=1).str[0]
    inter = pd.DataFrame({
        "intervention_id": DS + ":guide:" + lib.guide_id, "dataset_id": DS, "source_intervention_label": lib.labels,
        "intervention_type": np.where(is_ctrl, "control", "unknown"), "target_granularity": np.where(is_ctrl, "none", "gene"),
        "evidence_level": "unknown", "causal_design": "unknown",
        "target_gene_source": np.where(is_ctrl, None, tgt), "target_gene_ensembl": None, "guide_id": lib.guide_id,
        "guide_spacer": None, "pegRNA_id": None, "intended_variant_id": None, "protein_change": None, "construct_id": None,
        "is_control": is_ctrl.values, "control_type": np.where(is_ctrl, "non_targeting_guide", "none"),
        "protocol": "guide library (library-level totals only); technology not stated in processed files",
        "publication_reference": "PMID 41218606", "src_library_samples": lib.samples})
    names = lib.guide_id.tolist()
    gene_of = dict(zip(lib.guide_id, np.where(is_ctrl, None, tgt)))
    ci_cols = C.SCHEMA["tables"]["cell_interventions"]["columns"]
    ci = pd.DataFrame({c: pd.Series(dtype="object") for c in ci_cols})
    calls_report = {"source": "absent", "cells_in_author_calls": 0}
    thr = None
    cells["src_in_author_guide_calls"] = False
    if (root / CALLS_ZIP).exists() and set(CALLS_SAMPLE.values()) & set(keys):
        files.append(CALLS_ZIP)
        calls, call_cells, thr = read_author_calls(root / CALLS_ZIP)
        calls = calls[calls.sample_id.isin(keys)]; call_cells = call_cells[call_cells.sample_id.isin(keys)]
        thr = thr[thr.sample_id.isin(keys)].reset_index(drop=True)
        call_cells["cell_id"] = C.make_cell_ids(DS, call_cells.sample_id.values, call_cells.barcode.values)
        calls["cell_id"] = C.make_cell_ids(DS, calls.sample_id.values, calls.barcode.values)
        absent = call_cells[~call_cells.cell_id.isin(cells.cell_id)]
        miss_guides = sorted(set(calls.guide_id) - set(lib.guide_id))
        if miss_guides or len(absent) > 0.01 * len(call_cells):
            raise ValueError(f"author calls do not join: {len(absent)} barcodes not in matrices; guides not in library: {miss_guides}")
        # a few called barcodes are absent from the GEO filtered matrices: excluded (no counts exist), reported
        call_cells = call_cells[call_cells.cell_id.isin(cells.cell_id)]
        calls = calls[calls.cell_id.isin(cells.cell_id)]
        st = call_cells.set_index("cell_id").n_called
        state = np.select([st == 0, st == 1], ["none", "single"], "multiple")
        idx = cells.cell_id.map(pd.Series(np.arange(len(st)), index=st.index))
        inside = idx.notna().values
        cells.loc[inside, "assignment_state"] = state[idx[inside].astype(int)]
        cells.loc[inside, "n_interventions"] = st.values[idx[inside].astype(int)]
        cells.loc[inside, "src_in_author_guide_calls"] = True
        ci = pd.DataFrame({
            "cell_id": calls.cell_id.values, "intervention_id": DS + ":guide:" + calls.guide_id.values,
            "assignment_method": CALLS_METHOD, "assignment_evidence": "guide_detected", "evidence_level": "guide_detected",
            "assignment_confidence": np.nan, "guide_umi": pd.array([pd.NA] * len(calls), dtype="Int64"),
            "is_primary": (calls.n_called == 1).values, "is_ambiguous": (calls.n_called > 1).values,
            "raw_label": calls.raw_label.values, "source_file": CALLS_ZIP + ":" + calls.source_member.values})
        calls_report = {"source": CALLS_ZIP, "samples": sorted(set(call_cells.sample_id)),
                        "cells_in_author_calls": int(len(call_cells) + len(absent)),
                        "author_call_barcodes_not_in_geo_matrices": {
                            "n": int(len(absent)), "by_sample": absent.sample_id.value_counts().to_dict(),
                            "barcodes": absent.barcode.tolist(), "handling": "excluded: no count data exists for them"},
                        "cells_with_calls_joined": int(len(call_cells)),
                        "cells_in_matrices_not_in_calls": int((~cells.src_in_author_guide_calls & cells.sample_id.isin(set(call_cells.sample_id))).sum()),
                        "assignment_rows": int(len(ci)), "guides_called": int(calls.guide_id.nunique()),
                        "threshold_inf_guides": int(thr.threshold_is_inf.sum()),
                        "note": "iPSC has no author calls; its cells stay assignment_state=unknown"}
    for c, t in (("assignment_confidence", "float64"), ("guide_umi", "Int64"), ("is_primary", "bool"), ("is_ambiguous", "bool")):
        ci[c] = ci[c].astype(t)
    ci = ci[list(ci_cols)]
    variants = pd.DataFrame({c: pd.Series(dtype="object") for c in C.SCHEMA["tables"]["variants"]["columns"]})
    variants["pos_1based"] = variants["pos_1based"].astype("int64")
    feats_rna = pd.DataFrame({"feature_id": gene_ref.id.values, "source_feature_id": gene_ref.id.values,
                              "symbol_source": gene_ref.name.values, "ensembl_id_versioned": gene_ref.id.values,
                              "ensembl_id": gene_ref.id.str.replace(r"\.\d+$", "", regex=True).values,
                              "id_mapping_status": "source_ensembl", "assay_coverage": "whole_transcriptome",
                              "feature_type_source": "Gene Expression", "source_order": np.arange(len(gene_ref), dtype=np.int64)})
    feats_atac = pd.concat(fa_parts, ignore_index=True)
    controls = pd.DataFrame([dict(control_group_id=f"{DS}:ctrl:vehicle:K562_DMSO", dataset_id=DS, control_type="vehicle",
                                  control_intervention_ids=None, context_keys="cell_line=K562; treatment=DMSO",
                                  eligible_intervention_scope="drug condition comparison (dasatinib vs DMSO), not guide effects",
                                  matching_variables="replicate_id", n_cells=int((cells.treatment == "DMSO").sum()),
                                  compatibility_notes="treatment-level contrast; per-cell guides (K562) are in cell_interventions",
                                  confounders="guide composition differs between cells")])
    if len(ci):
        ntc = sorted(set(ci.intervention_id[ci.intervention_id.isin(inter.intervention_id[inter.is_control])]))
        ntc_cells = ci[ci.is_primary & ci.intervention_id.isin(ntc)].cell_id
        controls = pd.concat([controls, pd.DataFrame([dict(
            control_group_id=f"{DS}:ctrl:non_targeting:K562", dataset_id=DS, control_type="non_targeting_guide",
            control_intervention_ids=";".join(ntc), context_keys="cell_line=K562; sample_id; treatment",
            eligible_intervention_scope="K562 targeting guides in the same sample and treatment",
            matching_variables="sample_id, treatment", n_cells=int(ntc_cells.nunique()),
            compatibility_notes="cells whose only author call is an NTC guide (is_primary rows)",
            confounders="guide-capture sensitivity; multiplets excluded")])], ignore_index=True)
    gl_out = gl.assign(intervention_id=DS + ":guide:" + gl.guide_id)
    tables = {
        "cells.parquet": C.write_parquet(cells, out / "cells.parquet", "cells"),
        "interventions.parquet": C.write_parquet(inter, out / "interventions.parquet", "interventions"),
        "cell_interventions.parquet": C.write_parquet(ci, out / "cell_interventions.parquet", "cell_interventions"),
        "variants.parquet": C.write_parquet(variants, out / "variants.parquet", "variants"),
        "features_rna.parquet": C.write_parquet(feats_rna, out / "features_rna.parquet", "features_rna"),
        "features_atac.parquet": C.write_parquet(feats_atac, out / "features_atac.parquet", "features_atac"),
        "controls.parquet": C.write_parquet(controls, out / "controls.parquet", "controls"),
        "guide_library_totals.parquet": C.write_parquet(gl_out, out / "guide_library_totals.parquet"),
    }
    if thr is not None:
        tables["guide_call_thresholds.parquet"] = C.write_parquet(thr.assign(intervention_id=DS + ":guide:" + thr.guide_id),
                                                                  out / "guide_call_thresholds.parquet")
    errs = []
    if len(ci) and set(ci.intervention_id) - set(inter.intervention_id):
        errs.append("cell_interventions reference unknown interventions")
    for k, s in stats.items():
        for mod in ("rna", "atac"):
            errs += [f"{k}/{mod}: {e}" for e in C.compare_stats(s["source"][mod], s["written"][mod])]
    validation = {
        "dataset_id": DS, "schema_version": C.SCHEMA_VERSION, "subset_mode": bool(samples_sel),
        "status": "validated" if not errs else "failed", "errors": errs, "matrix": stats,
        "pairing": {"paired_same_cell_rna_atac": int(len(cells)), "rna_only": 0, "atac_only": 0,
                    "basis": "single combined cellranger-arc matrix per sample; RNA and ATAC barcode files identical"},
        "labels": {"assignment_state": cells.assignment_state.value_counts().to_dict(), "per_cell_assignments": int(len(ci)),
                   "author_calls": calls_report,
                   "library_guides": len(names), "library_target_genes": len({g for g in gene_of.values() if g}),
                   "guides_per_sample": gl.groupby("sample_id").size().to_dict()},
        "features": {"genes": int(len(feats_rna)), "peaks_per_sample": feats_atac.groupby("src_sample").size().to_dict(),
                     "shared_peak_space": False},
        "tables": tables, "runtime_s": T.s(), "peak_rss_gb": C.peak_rss_gb()}
    prov = C.provenance_lookup(root)
    dataset = {
        "dataset_id": DS, "schema_version": C.SCHEMA_VERSION, "title": "Single-cell CRISPR + RNA + ATAC (K562 DMSO/dasatinib, iPSC)",
        "source_accessions": ["GSE288996"], "publication_reference": "PMID 41218606",
        "source_files": [C.source_record(root, f, prov) for f in files],
        "modalities": {"multiome": {"files": [f"multiome/{k}.h5mu" for k in keys], "paired_same_cell": True},
                       "rna": {"count_unit": "UMI", "assay_coverage": "whole_transcriptome"},
                       "atac": {"count_unit": "unknown", "feature_space": "native per-sample peaks"}},
        "genome_build": "GRCh38", "genome_build_confidence": "inferred",
        "genome_build_evidence": "GRCh38-specific contig names (e.g. KI270713.1) in features.tsv; build not written in files",
        "perturbation_semantics": "GEO processed files hold library-level guide totals only. Per-cell K562 guide calls come from the "
                                  "authors' release (guide_caller_calls.zip; boolean calls + per-guide UMI thresholds per sample), "
                                  "joined by sample + ARC barcode; per-cell guide UMIs are not in that release (guide_umi null). "
                                  "iPSC has no per-cell calls (assignment_state unknown). Intervention technology (CRISPRi/a vs "
                                  "nuclease) not stated in the processed files: intervention_type left 'unknown'.",
        "cell_genotypes": "absent", "variants": "empty by design",
        "duplicate_uploads": "'ATAC_matrix' files are byte-identical to the RNA/GEX matrix files (iPSC MD5 verified); only RNA/GEX copies are read",
        "transformations": ["features x cells MatrixMarket transposed once to CSR; GEX and Peaks split by features.tsv type",
                            "cell_id = dataset|sample|barcode; ATAC feature_id = sample:<peak>"],
        "filters": "none", "environment": C.environment_info(root)}
    C.write_json(validation, out / "validation.json"); C.write_yaml(dataset, out / "dataset.yaml")
    C.log(f"{DS}: {validation['status']} errors={errs[:5]} ({T.s()} s)")
    return validation


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("root", type=Path); ap.add_argument("out_root", type=Path)
    ap.add_argument("--samples", nargs="+", default=None)
    a = ap.parse_args(); v = convert(a.root, a.out_root, a.samples)
    sys.exit(0 if v["status"] == "validated" else 1)


if __name__ == "__main__":
    main()
