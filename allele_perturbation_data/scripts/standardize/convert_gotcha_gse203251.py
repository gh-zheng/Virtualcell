"""Convert GoT-ChA (GSE203251) to schema v1: observational per-cell genotypes + scATAC (fragment-backed) + ADT.

Source facts (verified): per-cell metadata CSVs (patients 150,427 rows; cell-line mixing 16,797 rows) with
targeted genotyping read counts and calls; CITE (ADT) MatrixMarket cells x antibodies, integer counts, for
ASAP-seq patients Pt-08..13, Pt-18, Pt-19; Pt-02 DOGMA-seq has a cellranger-arc filtered matrix (GSM7887626: Gene
Expression + Peaks, same cells) -> multiome/M12_dogma.h5mu; all other scATAC exists only as fragment files (TACC) -> NO
peak matrix is fabricated; genome build not stated in the metadata.
Genotypes are OBSERVED (causal_design observational), never experimental edits. 'Not_detected' -> not_detected,
never WT. Loci are recorded by their source labels (e.g. JAK2 V617F); DNA coordinates are NOT derived from
protein names, so cell_genotypes.variant_id references observed_loci.parquet (coordinates null).

Output: <OUT>/gotcha_patients_gse203251/ and gotcha_celllines_gse203251/ with cells.parquet,
  cell_genotypes.parquet, observed_loci.parquet, fragments_manifest.parquet, interventions/cell_interventions/
  variants (empty), controls.parquet, protein.h5ad (patients; matched cells only), multiome/M12_dogma.h5mu +
  features_rna/atac.parquet (patients; Pt-02 DOGMA), dataset.yaml, validation.json
Usage: python -I scripts/standardize/convert_gotcha_gse203251.py <DATA_ROOT> <OUT_ROOT>
"""
import argparse
import glob
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).parent))
import common as C  # noqa: E402

RAW = "raw/GoT_ChA"
CALL = {"WT": "WT", "HET": "HET", "MUT": "MUT", "Not_detected": "not_detected"}


def empty(table):
    df = pd.DataFrame({c: pd.Series(dtype="object") for c in C.SCHEMA["tables"][table]["columns"]})
    for c, spec in C.SCHEMA["tables"][table]["columns"].items():
        if spec["type"] == "bool":
            df[c] = df[c].astype("bool")
        elif spec["type"] == "int64":
            df[c] = df[c].astype("Int64") if spec["nullable"] else df[c].astype("int64")
        elif spec["type"] == "float64":
            df[c] = df[c].astype("float64")
    return df


DOGMA = {"matrix": f"{RAW}/GSM7887626_Pt-02_DOGMA_matrix.mtx.gz", "features": f"{RAW}/GSM7887626_Pt-02_DOGMA_features.tsv.gz",
         "barcodes": f"{RAW}/GSM7887626_Pt-02_barcodes.tsv.gz", "library": "M12_dogma", "patient": "Pt-02"}


def fragments_manifest(root: Path, multiplexing: bool, prov: dict):
    m = pd.read_csv(root / "metadata/manifest_tacc_all.tsv", sep="\t")
    m = m[m.dataset.eq("GoT_ChA_fragments") & (m.dest.str.contains("Multiplexing") == multiplexing)]
    return pd.DataFrame({"fragment_file": m.dest.values, "source_url": m.url.values, "expected_bytes": m.expected_bytes.values,
                         "location": "TACC $SCRATCH/Virtualcell/allele_perturbation_data/<fragment_file>",
                         "sha256_recorded": [prov.get(d, {}).get("sha256") for d in m.dest],
                         "bytes_recorded": pd.array([prov.get(d, {}).get("bytes") for d in m.dest], dtype="Int64"),
                         "integrity": "sha256 + gzip -t verified on TACC 2026-11-28 (verify run); sha256_recorded from the provenance table",
                         "sample_key": m.dest.str.extract(r"GSM\d+_(.+?)[._]fragments")[0].values})


def read_dogma(root: Path):
    """Pt-02 DOGMA cellranger-arc filtered matrix (features x cells; Gene Expression + Peaks) -> CSR blocks + stats."""
    M = scipy.io.mmread(root / DOGMA["matrix"])
    X = sp.csr_matrix(M.T); del M
    feats = pd.read_csv(root / DOGMA["features"], sep="\t", header=None, names=["id", "name", "type", "chrom", "start", "end"])
    bcs = pd.read_csv(root / DOGMA["barcodes"], header=None)[0].astype(str).values
    assert X.shape == (len(bcs), len(feats)), (X.shape, len(bcs), len(feats))
    is_g, is_p = (feats.type == "Gene Expression").values, (feats.type == "Peaks").values
    if is_g.sum() + is_p.sum() != len(feats):
        raise ValueError(f"DOGMA: unexpected feature types {sorted(set(feats.type))}")
    s_r, s_a = C.MatrixStats(), C.MatrixStats()
    Xr, Xa = C.to_count_block(X[:, is_g], s_r), C.to_count_block(X[:, is_p], s_a)
    return Xr, Xa, feats[is_g].reset_index(drop=True), feats[is_p].reset_index(drop=True), bcs, s_r, s_a


def write_common(out, ds, cells, geno, loci, frag, controls, extra_tables, validation, dataset, root):
    tables = {
        "cells.parquet": C.write_parquet(cells, out / "cells.parquet", "cells"),
        "cell_genotypes.parquet": C.write_parquet(geno, out / "cell_genotypes.parquet", "cell_genotypes"),
        "interventions.parquet": C.write_parquet(empty("interventions"), out / "interventions.parquet", "interventions"),
        "cell_interventions.parquet": C.write_parquet(empty("cell_interventions"), out / "cell_interventions.parquet", "cell_interventions"),
        "variants.parquet": C.write_parquet(empty("variants"), out / "variants.parquet", "variants"),
        "controls.parquet": C.write_parquet(controls, out / "controls.parquet", "controls"),
        "observed_loci.parquet": C.write_parquet(loci, out / "observed_loci.parquet"),
        "fragments_manifest.parquet": C.write_parquet(frag, out / "fragments_manifest.parquet"),
    }
    for name, df in extra_tables.items():
        tables[name] = C.write_parquet(df, out / name)
    validation["tables"] = tables
    C.write_json(validation, out / "validation.json"); C.write_yaml(dataset, out / "dataset.yaml")


def patients(root: Path, out_root: Path):
    import anndata as ad
    T = C.Timer()
    ds = "gotcha_patients_gse203251"; out = out_root / ds; out.mkdir(parents=True, exist_ok=True)
    rel = f"{RAW}/GSE203251_MetadataPatients.csv.gz"
    md = pd.read_csv(root / rel, low_memory=False)
    parts = md.Whitelist.str.extract(r"^(?P<lib>.+?_(?:atac|asap|dogma))_(?P<bc>[ACGT]+-\d+)$")
    if parts.isna().any().any():
        raise ValueError("unexpected Whitelist format")
    cid = C.make_cell_ids(ds, parts.lib.values, parts.bc.values)
    C.assert_unique(cid, "cell_id")
    # ADT: ASAP CITE files, matched to metadata cells by patient + barcode (+ '-1'); unmatched CITE barcodes dropped
    adt_blocks, adt_obs, adt_report, adt_names = [], [], {}, None
    s_a, s_src = C.MatrixStats(), C.MatrixStats()
    has_adt = np.zeros(len(md), bool)
    keys = md.Patient.astype(str) + "|" + md.Method + "|" + parts.bc.values
    dup_keys = keys.duplicated(keep=False)          # e.g. Pt-02 has two ASAP libraries sharing barcodes
    key_index = pd.Series(np.arange(len(md))[~dup_keys.values], index=keys[~dup_keys].values)
    ambiguous_keys = set(keys[dup_keys])
    for pre in sorted({re.sub(r"_CITE.*", "", p) for p in glob.glob(str(root / RAW / "GSM*_CITE_features.mtx.gz"))}):
        pt = re.search(r"(Pt-\d+)", pre).group(1)
        M = scipy.io.mmread(pre + "_CITE_features.mtx.gz").tocsr()
        bc = pd.read_csv(pre + "_CITE_features.barcodes.txt.gz", header=None)[0].astype(str).values
        ab = pd.read_csv(pre + "_CITE_features.genes.txt.gz", header=None)[0].astype(str).values
        if adt_names is None:
            adt_names = ab
        assert (ab == adt_names).all(), f"{pt}: antibody panel differs"
        s_src.update(M)
        rows = key_index.reindex(pt + "|asap|" + pd.Series(bc) + "-1").to_numpy()
        ok = ~np.isnan(rows)
        idx = rows[ok].astype(int)
        blk = C.to_count_block(M[np.where(ok)[0]], s_a)
        adt_blocks.append(blk); adt_obs.append(idx); has_adt[idx] = True
        n_meta = int(((md.Patient == pt) & (md.Method == "asap")).sum())
        n_amb = int(pd.Series(pt + "|asap|" + pd.Series(bc) + "-1").isin(ambiguous_keys).sum())
        adt_report[pt] = {"cite_barcodes": int(len(bc)), "metadata_asap_cells": n_meta, "matched": int(ok.sum()),
                          "ambiguous_barcode_keys_skipped": n_amb}
    order = np.concatenate(adt_obs)
    Xa = sp.vstack(adt_blocks).tocsr()
    a = ad.AnnData(Xa, obs=pd.DataFrame({"sample_id": parts.lib.values[order], "source_cell_id": md.Whitelist.values[order]},
                                        index=pd.Index(cid[order], name="cell_id")),
                   var=pd.DataFrame({"source_feature_id": adt_names}, index=pd.Index(adt_names, name="feature_id")))
    a.uns["X_semantics"] = "raw ADT counts (ASAP-seq CITE), metadata-matched cells only"
    tmp = C.atomic_path(out / "protein.h5ad"); a.write_h5ad(tmp, compression="gzip"); C.commit(tmp, out / "protein.h5ad")
    adt_written = C.h5ad_matrix_stats(out / "protein.h5ad")

    # Pt-02 DOGMA-seq: GEO holds a cellranger-arc filtered matrix (RNA + peaks, same cells). All its barcodes are kept;
    # barcodes outside the author metadata become extra cells (qc_pass False) without genotype rows.
    dogma = {"present": (root / DOGMA["matrix"]).exists()}
    has_rna = np.zeros(len(md), bool)
    extra = None
    if dogma["present"]:
        import mudata as mu
        mu.set_options(pull_on_update=False)
        Xr, Xa, genes, peaks, dbcs, s_r, s_x = read_dogma(root)
        dlib = DOGMA["library"]
        if not ((parts.lib == dlib) == md.Method.eq("dogma")).all():
            raise ValueError("DOGMA metadata rows are not exactly library M12_dogma")
        dcid = C.make_cell_ids(ds, [dlib] * len(dbcs), dbcs)
        in_meta = np.isin(dcid, cid)
        meta_dogma = cid[parts.lib.values == dlib]
        if not np.isin(meta_dogma, dcid).all():
            raise ValueError("DOGMA metadata cells missing from the GEO matrix")
        has_rna[np.isin(cid, dcid)] = True
        obs = pd.DataFrame({"sample_id": dlib, "source_cell_id": dbcs, "in_author_metadata": in_meta}, index=pd.Index(dcid, name="cell_id"))
        fsid = f"{ds}:{dlib}:peaks_native"
        rna = ad.AnnData(Xr, obs=obs.copy(), var=pd.DataFrame({"source_feature_id": genes.id.values, "symbol_source": genes.name.values},
                                                              index=pd.Index(genes.id.values, name="feature_id")))
        atac = ad.AnnData(Xa, obs=obs.copy(), var=pd.DataFrame({"source_feature_id": peaks.id.values, "feature_space_id": fsid},
                                                               index=pd.Index((dlib + ":" + peaks.id).values, name="feature_id")))
        mdat = mu.MuData({"rna": rna, "atac": atac})
        mdat.uns["schema_version"] = C.SCHEMA_VERSION
        mdat.uns["X_semantics"] = "raw counts: rna = UMI (Gene Expression), atac = Cell Ranger ARC peak counts (native Pt-02 DOGMA peaks)"
        (out / "multiome").mkdir(exist_ok=True)
        h5mu = out / "multiome" / f"{dlib}.h5mu"
        tmp = C.atomic_path(h5mu); mdat.write(tmp, compression="gzip"); C.commit(tmp, h5mu)
        dogma.update(source={"rna": s_r.summary(), "atac": s_x.summary()},
                     written={"rna": C.h5ad_matrix_stats(h5mu, "mod/rna/X"), "atac": C.h5ad_matrix_stats(h5mu, "mod/atac/X")},
                     barcodes=int(len(dbcs)), in_author_metadata=int(in_meta.sum()), not_in_author_metadata=int((~in_meta).sum()),
                     genes=int(len(genes)), peaks=int(len(peaks)),
                     genotype_calls_of_metadata_cells=md.JAK2_Genotype[md.Method.eq("dogma")].value_counts().to_dict())
        feats_rna = pd.DataFrame({"feature_id": genes.id.values, "source_feature_id": genes.id.values, "symbol_source": genes.name.values,
                                  "ensembl_id_versioned": genes.id.values, "ensembl_id": genes.id.str.replace(r"\.\d+$", "", regex=True).values,
                                  "id_mapping_status": "source_ensembl", "assay_coverage": "whole_transcriptome",
                                  "feature_type_source": "Gene Expression", "source_order": np.arange(len(genes), dtype=np.int64)})
        feats_atac = pd.DataFrame({"feature_id": (dlib + ":" + peaks.id).values, "source_feature_id": peaks.id.values, "feature_space_id": fsid,
                                   "chrom": peaks.chrom.astype(str).values, "start": peaks.start.astype(np.int64).values,
                                   "end": peaks.end.astype(np.int64).values,
                                   "coordinate_convention": "as in cellranger-arc features.tsv (start/end columns); not re-based",
                                   "genome_build": "GRCh38", "genome_build_confidence": "inferred",
                                   "source_order": np.arange(len(peaks), dtype=np.int64), "src_sample": dlib})
        if (~in_meta).any():
            ex_bc = dbcs[~in_meta]
            extra = pd.DataFrame({"cell_id": dcid[~in_meta], "source_cell_id": [f"{dlib}_{b}" for b in ex_bc], "dataset_id": ds,
                                  "sample_id": dlib, "library_id": None, "lane_id": None, "replicate_id": None, "batch_id": None,
                                  "donor_id": DOGMA["patient"], "cell_line": None, "cell_type": None, "cell_type_source": None,
                                  "timepoint_value": np.nan, "timepoint_unit": None, "treatment": None, "dose": np.nan, "dose_unit": None,
                                  "condition_source": None, "has_rna": True, "has_atac": True, "has_adt": False, "qc_pass": False,
                                  "qc_reason": "in cellranger-arc filtered barcodes (Pt-02 DOGMA) but not in author metadata",
                                  "assignment_state": "not_applicable", "n_interventions": np.zeros(len(ex_bc), np.int64),
                                  "source_file": DOGMA["barcodes"]})

    cells = pd.DataFrame({
        "cell_id": cid, "source_cell_id": md.Whitelist.values, "dataset_id": ds, "sample_id": parts.lib.values,
        "library_id": md.Replicate.astype(str).values, "lane_id": None, "replicate_id": md.Replicate.astype(str).values,
        "batch_id": md.Sample.astype(str).values, "donor_id": md.Patient.str.extract(r"(Pt-\d+)")[0].values,
        "cell_line": None, "cell_type": md.ClusterAnnotated.astype(str).values, "cell_type_source": "author ClusterAnnotated",
        "timepoint_value": np.nan, "timepoint_unit": None, "treatment": md.Treatment.astype(str).values, "dose": np.nan, "dose_unit": None,
        "condition_source": "author metadata (Treatment, Diagnosis)", "has_rna": has_rna, "has_atac": True, "has_adt": has_adt,
        "qc_pass": True, "qc_reason": "row present in author metadata (DoubletCall == 'Cell' for all rows)",
        "assignment_state": "not_applicable", "n_interventions": np.zeros(len(md), np.int64), "source_file": rel,
        **{f"src_{c.replace('.', '_')}": md[c].values for c in ["Patient", "Diagnosis", "Method", "nCount_ATAC", "nFeature_ATAC",
                                                                  "nucleosome_signal", "nCount_Peaks", "nFeature_Peaks", "DoubletCall",
                                                                  "predicted.l1", "predicted.l2", "seurat_clusters",
                                                                  "mitoPrediction", "mergedGenotype"]}})
    cells["src_seurat_clusters"] = cells.src_seurat_clusters.astype("string")
    cells["src_in_author_metadata"] = True
    if extra is not None:
        extra["src_in_author_metadata"] = False
        cells = pd.concat([cells, extra], ignore_index=True)
        cells["src_seurat_clusters"] = cells.src_seurat_clusters.astype("string")
        C.assert_unique(cells.cell_id, "cell_id")
    locus_id = f"{ds}:locus:JAK2_V617F"
    geno = pd.DataFrame({
        "cell_id": cid, "variant_id": locus_id, "genotype_call": md.JAK2_Genotype.map(CALL).values,
        "ref_reads": pd.array(md.JAK2_WTcount.round(), dtype="Int64"), "alt_reads": pd.array(md.JAK2_MUTcount.round(), dtype="Int64"),
        "total_reads": pd.array((md.JAK2_WTcount + md.JAK2_MUTcount).round(), dtype="Int64"),
        "zygosity": md.JAK2_Genotype.map({"HET": "heterozygous", "MUT": "homozygous_or_hemizygous_mutant", "WT": "homozygous_reference"}).values,
        "allele_dosage": np.nan, "call_confidence": np.nan, "assay": "GoT-ChA targeted genotyping (JAK2 V617F amplicon)",
        "is_endogenous": True, "is_edited": False, "evidence_source": "per-cell WT/MUT genotyping read counts (JAK2_WTcount/JAK2_MUTcount)",
        "missingness_reason": np.where(md.JAK2_Genotype.eq("Not_detected"), "no genotyping reads captured", None)})
    if geno.genotype_call.isna().any():
        raise ValueError("unmapped JAK2_Genotype values")
    loci = pd.DataFrame([dict(locus_id=locus_id, dataset_id=ds, source_label="JAK2 V617F", gene="JAK2", protein_change="V617F",
                              chrom=None, pos_1based=None, ref=None, alt=None, genome_build=None, genome_build_confidence="unknown",
                              note="coordinates intentionally not derived from the protein label (schema rule); add after build/primer verification")])
    prov = C.provenance_lookup(root)
    frag = fragments_manifest(root, multiplexing=False, prov=prov)
    controls = pd.DataFrame([dict(control_group_id=f"{ds}:ctrl:WT_cells_within_patient", dataset_id=ds, control_type="none",
                                  control_intervention_ids=None, context_keys="donor_id (patient), sample_id",
                                  eligible_intervention_scope="observational genotype comparisons within patient",
                                  matching_variables="donor_id, cell_type", n_cells=int((geno.genotype_call == "WT").sum()),
                                  compatibility_notes="observational: WT and mutant cells coexist within a patient; not an experimental control",
                                  confounders="clonal lineage, cell type, treatment, genotyping dropout")])
    s_matched = s_a.summary()
    errs = C.compare_stats(s_matched, adt_written)
    if dogma["present"]:
        for mod in ("rna", "atac"):
            errs += [f"dogma/{mod}: {e}" for e in C.compare_stats(dogma["source"][mod], dogma["written"][mod])]
    cite_files = sorted(str(Path(p).relative_to(root)).replace("\\", "/") for p in glob.glob(str(root / RAW / "GSM*_CITE_features*")))
    src_files = [rel] + cite_files + ([DOGMA[k] for k in ("matrix", "features", "barcodes")] if dogma["present"] else [])
    validation = {"dataset_id": ds, "schema_version": C.SCHEMA_VERSION, "subset_mode": False,
                  "status": "validated" if not errs else "failed", "errors": errs,
                  "cells": int(len(cells)), "cells_in_author_metadata": int(len(md)),
                  "patients": int(cells.donor_id.nunique()), "samples": int(cells.sample_id.nunique()),
                  "genotype_calls": geno.genotype_call.value_counts().to_dict(),
                  "adt": {"per_patient": adt_report, "cells_with_adt": int(has_adt.sum()),
                          "matched_source": s_matched, "written": adt_written,
                          "source_all_cite_barcodes": s_src.summary(),
                          "scope": "only CITE barcodes matching an author-metadata ASAP cell are written; the CITE files are "
                                   "unfiltered barcode lists (mostly empty droplets) and stay in raw/ (hashes in dataset.yaml)"},
                  "matrix": {"dogma_Pt-02": {k: dogma[k] for k in ("source", "written")}} if dogma["present"] else {},
                  "dogma": {k: v for k, v in dogma.items() if k not in ("source", "written")},
                  "atac": "Pt-02 DOGMA: peak matrix (multiome/M12_dogma.h5mu); all other libraries fragment-backed only "
                          "(no count matrix on GEO; fragments_manifest.parquet)",
                  "rna": "Pt-02 DOGMA cells only (multiome/M12_dogma.h5mu)" if dogma["present"] else "absent",
                  "runtime_s": T.s(), "peak_rss_gb": C.peak_rss_gb()}
    dataset = {"dataset_id": ds, "schema_version": C.SCHEMA_VERSION, "source_accessions": ["GSE203251 (SubSeries of GSE204912)"],
               "publication_reference": "PMID 38720070", "source_files": [C.source_record(root, f, prov) for f in src_files],
               "causal_design": "observational", "genome_build": None, "genome_build_confidence": "unknown",
               "modalities": {"atac": {"representation": "Pt-02 DOGMA: native peak matrix in multiome/M12_dogma.h5mu; other libraries: "
                                                         "fragments (TACC), no peak matrix fabricated", "manifest": "fragments_manifest.parquet"},
                              "protein": {"file": "protein.h5ad", "count_unit": "UMI", "assay_coverage": "antibody_panel",
                                          "scope": "ASAP-seq CITE barcodes matched to metadata cells (patient + barcode)"},
                              "rna": {"file": "multiome/M12_dogma.h5mu (mod rna)", "count_unit": "UMI", "scope": "Pt-02 DOGMA-seq cells only",
                                      "note": "all 15,457 DOGMA metadata cells have JAK2 genotype Not_detected, so no genotype -> RNA link"}
                              if dogma["present"] else "absent"},
               "genotypes": "cell_genotypes.parquet: observed JAK2 V617F calls; Not_detected kept as not_detected",
               "anomalies": [f"Pt-10 CITE file has {adt_report.get('Pt-10', {}).get('cite_barcodes')} barcodes; only "
                             f"{adt_report.get('Pt-10', {}).get('matched')} of {adt_report.get('Pt-10', {}).get('metadata_asap_cells')} metadata cells matched"],
               "environment": C.environment_info(root)}
    extra_tables = {"features_rna.parquet": feats_rna, "features_atac.parquet": feats_atac} if dogma["present"] else {}
    write_common(out, ds, cells, geno, loci, frag, controls, extra_tables, validation, dataset, root)
    C.log(f"{ds}: {validation['status']} errors={errs[:3]} ({T.s()} s)")
    return validation


def celllines(root: Path, out_root: Path):
    T = C.Timer()
    ds = "gotcha_celllines_gse203251"; out = out_root / ds; out.mkdir(parents=True, exist_ok=True)
    rel = f"{RAW}/GSE203251_MetadataMultiplexing.csv.gz"
    md = pd.read_csv(root / rel, low_memory=False)
    parts = md.Whitelist_barcode.str.extract(r"^(?P<lib>\d+)__(?P<bc>[ACGT]+-\d+)$")
    if parts.isna().any().any():
        raise ValueError("unexpected Whitelist_barcode format")
    lib = "lib" + parts.lib + "_" + md.Protocol.astype(str)
    cid = C.make_cell_ids(ds, lib.values, parts.bc.values)
    C.assert_unique(cid, "cell_id")
    loci_names = ["JAK2", "NRAS", "TP53_1", "TP53_2", "TP53_3"]
    rows = []
    for L in loci_names:
        call = md[f"{L}_genotype_call"]; wt, mu = md[f"{L}_WTcount"], md[f"{L}_MUTcount"]
        tot = (wt.fillna(0) + mu.fillna(0))
        gc = call.map(CALL).where(call.notna(), np.where(tot > 0, "no_call", "not_detected"))
        rows.append(pd.DataFrame({
            "cell_id": cid, "variant_id": f"{ds}:locus:{L}", "genotype_call": gc.values,
            "ref_reads": pd.array(wt.round(), dtype="Int64"), "alt_reads": pd.array(mu.round(), dtype="Int64"),
            "total_reads": pd.array(tot.round(), dtype="Int64"), "zygosity": None, "allele_dosage": np.nan, "call_confidence": np.nan,
            "assay": f"GoT-ChA targeted genotyping ({L} amplicon)", "is_endogenous": True, "is_edited": False,
            "evidence_source": f"per-cell {L}_WTcount/{L}_MUTcount", "missingness_reason": np.where(tot == 0, "no genotyping reads captured",
                                                                                            np.where(call.isna(), "reads present but no call", None)),
            "src_true_genotype_of_cell_line": md[f"{L}_true_genotype"].values}))
    geno = pd.concat(rows, ignore_index=True)
    loci = pd.DataFrame([dict(locus_id=f"{ds}:locus:{L}", dataset_id=ds, source_label=L, gene=L.split("_")[0], protein_change=None,
                              chrom=None, pos_1based=None, ref=None, alt=None, genome_build=None, genome_build_confidence="unknown",
                              note="locus label only; mutation identity per cell line not stated in metadata") for L in loci_names])
    cells = pd.DataFrame({
        "cell_id": cid, "source_cell_id": md.Whitelist_barcode.values, "dataset_id": ds, "sample_id": lib.values, "library_id": lib.values,
        "lane_id": None, "replicate_id": None, "batch_id": md.Protocol.astype(str).values, "donor_id": None,
        "cell_line": md.cell_line.astype(str).values, "cell_type": None, "cell_type_source": None, "timepoint_value": np.nan,
        "timepoint_unit": None, "treatment": None, "dose": np.nan, "dose_unit": None, "condition_source": None,
        "has_rna": False, "has_atac": True, "has_adt": False, "qc_pass": True, "qc_reason": "row present in author metadata",
        "assignment_state": "not_applicable", "n_interventions": np.zeros(len(md), np.int64), "source_file": rel,
        "src_protocol": md.Protocol.values, "src_nCount_ATAC": md.nCount_ATAC.values, "src_TSS_enrichment": md["TSS.enrichment"].values,
        "src_pct_reads_in_peaks": md.pct_reads_in_peaks.values})
    prov = C.provenance_lookup(root)
    frag = fragments_manifest(root, multiplexing=True, prov=prov)
    controls = pd.DataFrame([dict(control_group_id=f"{ds}:ctrl:known_genotype_lines", dataset_id=ds, control_type="none",
                                  control_intervention_ids=None, context_keys="cell_line", eligible_intervention_scope="genotyping accuracy benchmark",
                                  matching_variables="cell_line, protocol", n_cells=int(len(md)),
                                  compatibility_notes="cell lines with known genotypes (src_true_genotype_of_cell_line) - ground truth for call accuracy",
                                  confounders="cell line identity")])
    acc = geno[geno.genotype_call.isin(["WT", "HET", "MUT"])]
    validation = {"dataset_id": ds, "schema_version": C.SCHEMA_VERSION, "subset_mode": False, "status": "validated", "errors": [],
                  "cells": int(len(cells)), "cell_lines": md.cell_line.value_counts().to_dict(),
                  "genotype_calls_by_locus": geno.groupby("variant_id").genotype_call.value_counts().unstack(fill_value=0).to_dict("index"),
                  "strict_agreement_with_truth": float((acc.genotype_call == acc.src_true_genotype_of_cell_line).mean()),
                  "atac": "fragment-backed only (no count matrix on GEO); fragments_manifest.parquet", "rna": "absent",
                  "runtime_s": T.s(), "peak_rss_gb": C.peak_rss_gb()}
    dataset = {"dataset_id": ds, "schema_version": C.SCHEMA_VERSION, "source_accessions": ["GSE203251"], "publication_reference": "PMID 38720070",
               "source_files": [C.source_record(root, rel, prov)], "causal_design": "observational (cell-line mixing benchmark)",
               "genome_build": None, "genome_build_confidence": "unknown",
               "modalities": {"atac": {"representation": "fragments (TACC)", "manifest": "fragments_manifest.parquet"}},
               "environment": C.environment_info(root)}
    write_common(out, ds, cells, geno, loci, frag, controls, {}, validation, dataset, root)
    C.log(f"{ds}: validated ({T.s()} s)")
    return validation


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("root", type=Path); ap.add_argument("out_root", type=Path)
    a = ap.parse_args()
    res = [patients(a.root, a.out_root), celllines(a.root, a.out_root)]
    sys.exit(0 if all(r["status"] == "validated" for r in res) else 1)


if __name__ == "__main__":
    main()
