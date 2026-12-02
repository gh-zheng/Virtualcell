"""Convert GSE215253 (Martin-Rufino et al. 2023) 10x matrices to schema v1, one output per experiment.

Experiments (separate datasets): GATA1 base-editing Perturb-seq (28 replicate h5), HbF base-editing (8),
CD33 perturb-seq GEX + antibody (2), mouse transplant GEX + antibody (1).
Source facts (verified): Cell Ranger HDF5 v3, features x cells CSC; GRCh38 in the 'genome' field; guide
features are named by their 20-nt spacer; no per-cell guide calls and no guide->edit table on GEO.

Guide assignment = documented HEURISTIC (not the authors' calls): top guide UMI >= MIN_UMI and top guide
>= MIN_FRAC of the cell's guide UMIs -> unambiguous primary assignment; cells with guide UMIs that fail are
kept with their top guide as an ambiguous row; assignment_confidence = top-guide UMI fraction.
GATA1 guides are placed on GRCh38 by exact spacer match to the chrX GATA1 window
(metadata/reference/GRCh38_chrX_48766000_48806000.txt). Intended edits are NOT assigned (variants empty)
until the paper's supplementary guide->edit table is obtained and validated.

Output: <OUT>/<dataset_id>/{rna.h5ad, guides.h5ad | protein.h5ad, cells.parquet, interventions.parquet,
        cell_interventions.parquet, variants.parquet (empty), features_rna.parquet, controls.parquet, dataset.yaml, validation.json}
Usage: python -I scripts/standardize/convert_gata1_gse215253.py <DATA_ROOT> <OUT_ROOT> [--experiments gata1 hbf cd33 mouse] [--max-files N]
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

RAW = "raw/Jorge_GATA1"
MIN_UMI, MIN_FRAC = 5, 0.8
REF_FILE, REF_START = "metadata/reference/GRCh38_chrX_48766000_48806000.txt", 48766000
GATA1_GENE = (48783122, 48794311)  # Ensembl GRCh38 GATA1 gene span
# spacers identical to GSE274113 non-targeting guides NT_1/2/3 (sequence identity, verified in audits)
KNOWN_NT = {"ACGGAGGCTAAGCGTCGCAA": "NT_1", "CGCTTCCGCGGCCCGTTCAA": "NT_2", "ATCGTTTCCGCTTAACGGCG": "NT_3"}
EXPERIMENTS = {
    "gata1": ("gata1_be_gse215253", r"GSE215253_perturb_BE_seq_GATA1_rep(\d+)_filtered_feature_bc_matrix\.h5", "base_editing"),
    "hbf": ("hbf_be_gse215253", r"GSE215253_perturb_BE_seq_HbF_rep(\d+)_filtered_feature_bc_matrix\.h5", "base_editing"),
    "cd33": ("cd33_gse215253", r"GSE215253_perturb_seq_CD33_gex_rep(\d+)_filtered_feature_bc_matrix\.h5", None),
    "mouse": ("mouse_transplant_gse215253", r"GSE215253_mouse_transplant_filtered_feature_bc_matrix\.h5", None),
}
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))


HBF_REF = "metadata/reference/GRCh38_chr11_5254577_5255253.txt"
HBF_REF_START = 5254577


def parse_hbf_designs(root: Path, spacers, names) -> dict:
    """Parse HbF guide feature names: '<pos><REF>_<ALT>[_<pos><REF>_<ALT>...]', '<pos>_no_edit', 'non_targ_<k>'.

    The chromosome is not written in the names. chr11 (GRCh38) is accepted only because every REF base matches
    the GRCh38 chr11 sequence at the stated position AND the spacer lies within 10 bp of the edit (checked here)."""
    ref = (root / HBF_REF).read_text().strip().upper()
    out = {}
    for sp_, nm in zip(spacers, names):
        if nm.startswith("non_targ"):
            out[sp_] = {"kind": "non_targeting", "label": nm}
            continue
        m = re.fullmatch(r"(\d+)_no_edit", nm)
        if m:
            out[sp_] = {"kind": "no_edit", "pos": int(m.group(1)), "event_id": None}
            continue
        comps = re.findall(r"(\d+)([ACGT])_([ACGT])", nm)
        if not comps or "_".join(f"{p}{r}_{a}" for p, r, a in comps) != nm:
            out[sp_] = {"kind": "unparsed", "label": nm, "event_id": None}
            continue
        cs = [(int(p), r, a, ref[int(p) - HBF_REF_START] == r) for p, r, a in comps]
        hits = [mm.start() + HBF_REF_START for mm in re.finditer(f"(?={sp_})", ref)]
        hits += [mm.start() + HBF_REF_START for mm in re.finditer(f"(?={rc(sp_)})", ref)]
        near = bool(hits) and min(abs(h + 10 - cs[0][0]) for h in hits) <= 10
        eid = ("hbf_be_gse215253:event:" + nm) if len(cs) > 1 else f"hbf_be_gse215253:var:chr11:{cs[0][0]}:{cs[0][1]}:{cs[0][2]}"
        out[sp_] = {"kind": "edit", "components": cs, "spacer_near_edit": near, "label": nm, "event_id": eid}
    return out


def design_tables(ds: str, design: dict):
    """variants.parquet rows (one per SNV component) + allele_events.parquet (compound designs)."""
    comp_rows, ev_rows = {}, {}
    for sp_, dz in design.items():
        if dz["kind"] != "edit":
            continue
        vids = []
        for pos, r, a, ok in dz["components"]:
            vid = f"{ds}:var:chr11:{pos}:{r}:{a}"
            vids.append(vid)
            verified = ok and dz["spacer_near_edit"]
            comp_rows[vid] = dict(
                variant_id=vid, dataset_id=ds, source_variant_id=f"{pos}{r}_{a}", species="Homo sapiens",
                genome_build="GRCh38", genome_build_confidence="verified" if verified else "inferred",
                chrom="chr11", pos_1based=pos, ref=r, alt=a, variant_type="SNV", target_gene=None, protein_change=None,
                reference_validation="ref_base_matches" if ok else "ref_base_mismatch",
                normalization_algorithm="none needed (single-base substitution)",
                cross_dataset_variant_key=f"GRCh38:chr11:{pos}:{r}:{a}" if verified else None,
                evidence_of_design="author guide feature name (intended base-editing outcome); chromosome verified by REF base + spacer position",
                evidence_level="design_only", source_file="10x feature names (HbF h5)")
        if len(vids) > 1:
            ev_rows[dz["event_id"]] = dict(allele_event_id=dz["event_id"], dataset_id=ds, source_label=dz["label"],
                                           component_variant_ids=";".join(vids), n_components=len(vids),
                                           event_type="compound_base_edit_design", evidence_level="design_only")
    v = pd.DataFrame(list(comp_rows.values()))
    v["pos_1based"] = v.pos_1based.astype("int64")
    e = pd.DataFrame(list(ev_rows.values())) if ev_rows else pd.DataFrame(columns=["allele_event_id"])
    return v, e


def same_study_nontargeting(root: Path) -> dict:
    """spacer -> 'non_targ_k' from the HbF h5 feature names (same GEO series / paper)."""
    p = root / RAW / "GSE215253_perturb_BE_seq_HbF_rep1_filtered_feature_bc_matrix.h5"
    if not p.exists():
        return {}
    with h5py.File(p, "r") as f:
        m = f["matrix"]
        ids = [x.decode() for x in m["features/id"][:]]
        nms = [x.decode() for x in m["features/name"][:]]
    return {i: n for i, n in zip(ids, nms) if n.startswith("non_targ")}


def read_10x(path):
    with h5py.File(path, "r") as f:
        m = f["matrix"]
        X = sp.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=tuple(m["shape"][:])).T.tocsr()
        d = lambda k: np.array([x.decode() for x in m[k][:]])
        feats = pd.DataFrame({"id": d("features/id"), "name": d("features/name"), "type": d("features/feature_type"),
                              "genome": d("features/genome")})
        return X, feats, d("barcodes")


def convert_one(key, root: Path, out_root: Path, max_files):
    import anndata as ad
    T = C.Timer()
    ds, pat, itype = EXPERIMENTS[key]
    out = out_root / ds
    out.mkdir(parents=True, exist_ok=True)
    files = sorted([p for p in (root / RAW).glob("*.h5") if re.fullmatch(pat, p.name)],
                   key=lambda p: int(re.fullmatch(pat, p.name).group(1)) if re.fullmatch(pat, p.name).groups() else 0)
    if max_files:
        files = files[:max_files]
    ref = (root / REF_FILE).read_text().strip().upper() if key == "gata1" else None
    gene_ref, guide_ref, adt_ref = None, None, None
    guide_names = None
    w = None
    s_r, s_g, s_a = C.MatrixStats(), C.MatrixStats(), C.MatrixStats()
    g_blocks, a_blocks, obs_ids, cells_parts, ci_parts, rels = [], [], [], [], [], []
    try:
        for p in files:
            m_ = re.fullmatch(pat, p.name)
            rep = f"rep{m_.group(1)}" if m_.groups() else "rep1"
            rel = str(p.relative_to(root)).replace("\\", "/"); rels.append(rel)
            X, feats, bcs = read_10x(p)
            types = set(feats.type)
            assert types <= {"Gene Expression", "CRISPR Guide Capture", "Antibody Capture"}, types
            is_g = (feats.type == "Gene Expression").values
            genes = feats[is_g].reset_index(drop=True)
            if gene_ref is None:
                gene_ref = genes
                w = C.StreamingH5adWriter(out / "rna.h5ad", n_cols=len(genes))
            assert genes.id.equals(gene_ref.id), f"{rep}: gene list differs"
            w.append(C.to_count_block(X[:, is_g], s_r))
            cid = C.make_cell_ids(ds, [rep] * len(bcs), bcs)
            obs_ids.append(pd.DataFrame({"sample_id": rep, "source_cell_id": bcs}, index=pd.Index(cid, name="cell_id")))
            state = np.full(len(bcs), "not_applicable", dtype=object)
            n_int = np.zeros(len(bcs), np.int64)
            is_c = (feats.type == "CRISPR Guide Capture").values
            if is_c.any():
                gn = feats.id[is_c].values                    # unique feature id (= spacer)
                if guide_ref is None:
                    guide_ref = gn
                    guide_names = feats.name[is_c].values
                    assert pd.Index(guide_ref).is_unique, "guide feature ids not unique"
                assert (gn == guide_ref).all(), f"{rep}: guide list differs"
                Gb = C.to_count_block(X[:, is_c], s_g); g_blocks.append(Gb)
                Gd = Gb.toarray()
                tot = Gd.sum(1); top = Gd.argmax(1); topv = Gd.max(1)
                srt = np.sort(Gd, 1); second = srt[:, -2] if Gd.shape[1] > 1 else np.zeros(len(bcs))
                frac = np.where(tot > 0, topv / np.maximum(tot, 1), np.nan)
                ok = (topv >= MIN_UMI) & (topv >= MIN_FRAC * np.maximum(tot, 1))
                has = tot > 0
                state = np.where(ok, "single", np.where(has, "unknown", "none")).astype(object)
                n_int = has.astype(np.int64)
                sel = np.where(has)[0]
                ci_parts.append(pd.DataFrame({
                    "cell_id": cid[sel], "intervention_id": ds + ":guide:" + guide_ref[top[sel]],
                    "assignment_method": f"heuristic: top guide >= {MIN_UMI} UMI and >= {MIN_FRAC:.0%} of cell guide UMIs",
                    "assignment_evidence": "guide_detected", "evidence_level": "guide_detected",
                    "assignment_confidence": frac[sel], "guide_umi": topv[sel].astype(np.int64),
                    "is_primary": ok[sel], "is_ambiguous": ~ok[sel], "raw_label": guide_names[top[sel]], "source_file": rel,
                    "src_total_guide_umi": tot[sel].astype(np.int64), "src_second_guide_umi": second[sel].astype(np.int64),
                    "src_n_guides_detected": (Gd[sel] > 0).sum(1).astype(np.int64)}))
            is_a = (feats.type == "Antibody Capture").values
            if is_a.any():
                an = feats.name[is_a].values
                if adt_ref is None:
                    adt_ref = an
                a_blocks.append(C.to_count_block(X[:, is_a], s_a))
            umis = np.asarray(X[:, is_g].sum(1)).ravel()
            cells_parts.append(pd.DataFrame({
                "cell_id": cid, "source_cell_id": bcs, "dataset_id": ds, "sample_id": rep, "library_id": rep, "lane_id": None,
                "replicate_id": rep, "batch_id": rep, "donor_id": None, "cell_line": None, "cell_type": None, "cell_type_source": None,
                "timepoint_value": np.nan, "timepoint_unit": None, "treatment": None, "dose": np.nan, "dose_unit": None,
                "condition_source": None, "has_rna": True, "has_atac": False, "has_adt": bool(is_a.any()),
                "qc_pass": pd.array([pd.NA] * len(bcs), dtype="boolean"),
                "qc_reason": "Cell Ranger filtered barcodes; no author QC flag on GEO",
                "assignment_state": state, "n_interventions": n_int, "source_file": rel,
                "src_total_umi_gex": umis.astype(np.int64)}))
            C.log(f"{ds} {rep}: {len(bcs)} cells ({T.s()} s)")
        obs = pd.concat(obs_ids)
        C.assert_unique(obs.index, "cell_id")
        w.close(obs, pd.DataFrame({"source_feature_id": gene_ref.id.values, "symbol_source": gene_ref.name.values},
                                  index=pd.Index(gene_ref.id.values, name="feature_id")),
                uns={"schema_version": C.SCHEMA_VERSION, "dataset_id": ds, "count_unit": "UMI"})
    except BaseException:
        if w is not None:
            w.abort()
        raise
    written = {"rna": C.h5ad_matrix_stats(out / "rna.h5ad")}
    side = {}
    if g_blocks:
        g = ad.AnnData(sp.vstack(g_blocks).tocsr(), obs=obs.copy(),
                       var=pd.DataFrame({"guide_spacer": guide_ref, "source_feature_name": guide_names}, index=pd.Index(guide_ref, name="feature_id")))
        tmp = C.atomic_path(out / "guides.h5ad"); g.write_h5ad(tmp, compression="gzip"); C.commit(tmp, out / "guides.h5ad")
        written["guides"] = C.h5ad_matrix_stats(out / "guides.h5ad"); side["guides"] = s_g.summary()
    if a_blocks:
        a = ad.AnnData(sp.vstack(a_blocks).tocsr(), obs=obs.copy(),
                       var=pd.DataFrame({"source_feature_id": adt_ref}, index=pd.Index(adt_ref, name="feature_id")))
        tmp = C.atomic_path(out / "protein.h5ad"); a.write_h5ad(tmp, compression="gzip"); C.commit(tmp, out / "protein.h5ad")
        written["protein"] = C.h5ad_matrix_stats(out / "protein.h5ad"); side["protein"] = s_a.summary()

    cells = pd.concat(cells_parts, ignore_index=True)
    # HbF: guide feature names encode the authors' intended base-edit outcome at chr11 positions
    design = parse_hbf_designs(root, guide_ref, guide_names) if key == "hbf" else None
    study_nt = same_study_nontargeting(root)
    # interventions
    rows = []
    for sp_ in (guide_ref if guide_ref is not None else []):
        hits = []
        if ref is not None:
            hits = [(m.start(), "+") for m in re.finditer(f"(?={sp_})", ref)] + [(m.start(), "-") for m in re.finditer(f"(?={rc(sp_)})", ref)]
        pos = REF_START + hits[0][0] if len(hits) == 1 else None
        in_gene = pos is not None and GATA1_GENE[0] <= pos <= GATA1_GENE[1]
        nt = study_nt.get(sp_) or KNOWN_NT.get(sp_)
        dz = design.get(sp_) if design else None
        if dz and dz["kind"] == "non_targeting":
            nt = dz["label"]
        if nt:
            gran, ctrl, tg = "none", "non_targeting_guide", None
        elif dz and dz["kind"] in ("edit", "no_edit"):
            gran, ctrl, tg = ("designed_nucleotide" if dz["kind"] == "edit" else "locus"), "none", None
        elif key == "gata1" and in_gene:
            gran, ctrl, tg = "locus", "none", "GATA1"
        else:
            gran, ctrl, tg = "unknown", "none", None
        rows.append(dict(intervention_id=f"{ds}:guide:{sp_}", dataset_id=ds, source_intervention_label=sp_,
                         intervention_type="control" if nt else itype, target_granularity=gran,
                         evidence_level="guide_detected", causal_design="experimental_edit" if not nt else "unknown",
                         target_gene_source=tg, target_gene_ensembl=None, guide_id=sp_, guide_spacer=sp_, pegRNA_id=None,
                         intended_variant_id=(dz or {}).get("event_id"), protein_change=None, construct_id=None,
                         is_control=bool(nt), control_type=ctrl,
                         protocol=("base-editing guide; intended outcome from author guide feature name" if dz else
                                   "base-editing guide (spacer); intended edit not on GEO - requires paper supplement"),
                         publication_reference="PMID 37137305",
                         src_grch38_hits_in_gata1_window=len(hits), src_grch38_pos_1based=pos,
                         src_strand=hits[0][1] if len(hits) == 1 else None,
                         src_control_evidence=(("author feature name " + nt) if dz and dz["kind"] == "non_targeting"
                                               else f"spacer named {nt} in HbF h5 of the same study" if sp_ in study_nt
                                               else f"spacer identical to GSE274113 {nt}" if nt else None),
                         src_feature_name=guide_names[list(guide_ref).index(sp_)],
                         src_design_kind=(dz or {}).get("kind")))
    inter = pd.DataFrame(rows) if rows else pd.DataFrame({c: pd.Series(dtype="object") for c in C.SCHEMA["tables"]["interventions"]["columns"]})
    if rows:
        inter["src_grch38_pos_1based"] = inter.src_grch38_pos_1based.astype("Int64")
    ci = pd.concat(ci_parts, ignore_index=True) if ci_parts else pd.DataFrame(
        {c: pd.Series(dtype="object") for c in C.SCHEMA["tables"]["cell_interventions"]["columns"]})
    if not ci_parts:
        for c, t in (("assignment_confidence", "float64"), ("guide_umi", "Int64"), ("is_primary", "bool"), ("is_ambiguous", "bool")):
            ci[c] = ci[c].astype(t)
    if design:
        variants, events = design_tables(ds, design)
    else:
        variants = pd.DataFrame({c: pd.Series(dtype="object") for c in C.SCHEMA["tables"]["variants"]["columns"]})
        variants["pos_1based"] = variants["pos_1based"].astype("int64")
        events = None
    feats_rna = pd.DataFrame({"feature_id": gene_ref.id.values, "source_feature_id": gene_ref.id.values, "symbol_source": gene_ref.name.values,
                              "ensembl_id_versioned": gene_ref.id.values, "ensembl_id": gene_ref.id.str.replace(r"\.\d+$", "", regex=True).values,
                              "id_mapping_status": "source_ensembl", "assay_coverage": "whole_transcriptome",
                              "feature_type_source": "Gene Expression", "source_order": np.arange(len(gene_ref), dtype=np.int64)})
    ctrl_ids = inter.intervention_id[inter.is_control].tolist() if rows else []
    primary = ci[ci.is_primary] if len(ci) else ci
    controls = pd.DataFrame([dict(
        control_group_id=f"{ds}:ctrl:non_targeting", dataset_id=ds, control_type="non_targeting_guide",
        control_intervention_ids=";".join(ctrl_ids) if ctrl_ids else None, context_keys="replicate_id",
        eligible_intervention_scope="guides of this experiment", matching_variables="replicate_id",
        n_cells=int(primary.intervention_id.isin(ctrl_ids).sum()) if len(primary) else 0,
        compatibility_notes="non-targeting identity from author 'non_targ_k' feature names (HbF h5, same study); 3 also equal GSE274113 NT_1-3",
        confounders="heuristic assignment")]) if ctrl_ids else pd.DataFrame(
        {c: pd.Series(dtype="object") for c in C.SCHEMA["tables"]["controls"]["columns"]}).astype({"n_cells": "int64"})
    tables = {
        "cells.parquet": C.write_parquet(cells, out / "cells.parquet", "cells"),
        "interventions.parquet": C.write_parquet(inter, out / "interventions.parquet", "interventions"),
        "cell_interventions.parquet": C.write_parquet(ci, out / "cell_interventions.parquet", "cell_interventions"),
        "variants.parquet": C.write_parquet(variants, out / "variants.parquet", "variants"),
        "features_rna.parquet": C.write_parquet(feats_rna, out / "features_rna.parquet", "features_rna"),
        "controls.parquet": C.write_parquet(controls, out / "controls.parquet", "controls"),
    }
    if events is not None:
        tables["allele_events.parquet"] = C.write_parquet(events, out / "allele_events.parquet")
    errs = ["rna: " + e for e in C.compare_stats(s_r.summary(), written["rna"])]
    for k_, sst in side.items():
        errs += [f"{k_}: {e}" for e in C.compare_stats(sst, written[k_])]
    if len(ci) and set(ci.intervention_id) - set(inter.intervention_id):
        errs.append("cell_interventions reference unknown interventions")
    validation = {
        "dataset_id": ds, "schema_version": C.SCHEMA_VERSION, "subset_mode": bool(max_files),
        "status": "validated" if not errs else "failed", "errors": errs,
        "matrix": {"rna_source": s_r.summary(), "written": written, "sidecar_source": side},
        "files": len(files), "cells": int(len(cells)),
        "labels": {"assignment_state": cells.assignment_state.value_counts().to_dict(),
                   "assignment_rule": f"top >= {MIN_UMI} UMI and >= {MIN_FRAC:.0%} of cell guide UMIs (heuristic)",
                   "interventions": int(len(inter)),
                   "target_granularity": inter.target_granularity.value_counts().to_dict() if rows else {},
                   "controls_identified": ctrl_ids,
                   "designed_variant_components": int(len(variants)),
                   "designed_allele_events": int(len(events)) if events is not None else 0,
                   "design_ref_bases_verified": int((variants.reference_validation == "ref_base_matches").sum()) if len(variants) else 0,
                   "measured_alleles": 0},
        "tables": tables, "runtime_s": T.s(), "peak_rss_gb": C.peak_rss_gb()}
    prov = C.provenance_lookup(root)
    dataset = {
        "dataset_id": ds, "schema_version": C.SCHEMA_VERSION, "source_accessions": ["GSE215253"],
        "publication_reference": "Martin-Rufino et al. 2023 Cell, PMID 37137305",
        "source_files": [C.source_record(root, r, prov) for r in rels] + ([C.source_record(root, REF_FILE, prov)] if ref else [])
                        + ([C.source_record(root, HBF_REF, prov)] if ds.startswith("hbf") and (root / HBF_REF).exists() else []),
        "modalities": {"rna": {"file": "rna.h5ad", "count_unit": "UMI", "assay_coverage": "whole_transcriptome"},
                       **({"guides": {"file": "guides.h5ad", "count_unit": "UMI"}} if g_blocks else {}),
                       **({"protein": {"file": "protein.h5ad", "count_unit": "UMI", "assay_coverage": "antibody_panel"}} if a_blocks else {})},
        "genome_build": "GRCh38", "genome_build_confidence": "stated_by_source",
        "guide_assignment": {"method": "heuristic", "min_top_umi": MIN_UMI, "min_top_fraction": MIN_FRAC,
                             "note": "not the authors' calls; ambiguous cells kept with is_ambiguous=true"},
        "perturbation_semantics": {"intervention_type": itype or "none (no guides in this experiment)",
                                   "target_granularity": "locus for GATA1-window guides; intended nucleotide edits pending supplement"},
        "pending": ["guide -> intended edit table from the paper supplement (then variants.parquet with design_only evidence)"],
        "cell_genotypes": "absent", "environment": C.environment_info(root)}
    C.write_json(validation, out / "validation.json"); C.write_yaml(dataset, out / "dataset.yaml")
    C.log(f"{ds}: {validation['status']} errors={errs[:5]} ({T.s()} s)")
    return validation


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("root", type=Path); ap.add_argument("out_root", type=Path)
    ap.add_argument("--experiments", nargs="+", default=list(EXPERIMENTS)); ap.add_argument("--max-files", type=int, default=None)
    a = ap.parse_args()
    res = [convert_one(k, a.root, a.out_root, a.max_files) for k in a.experiments]
    sys.exit(0 if all(r["status"] == "validated" for r in res) else 1)


if __name__ == "__main__":
    main()
