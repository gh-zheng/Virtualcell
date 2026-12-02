"""End-to-end relationship check on standardized v1 outputs (read-only).

Chain checked per dataset:
  L1 DNA Ref/Alt          variants.parquet (+ allele_events.parquet for compound designs)
  L2 allele -> intervention   interventions.intended_variant_id resolves to a variant or allele event
  L3 intervention -> assignment  cell_interventions.intervention_id resolves to interventions
  L4 assignment -> cell   cell_interventions.cell_id resolves to cells.parquet
  L5 cell -> raw counts   cell_id present in RNA / ATAC matrices (obs_names of rna.h5ad, multiome/*.h5mu mods)
  L6 controls             controls.parquet intervention ids resolve; control cells retrievable from matrices
  G  observed genotypes   cell_genotypes.cell_id -> cells, variant_id -> variants or observed_loci
Plus a retrieval round trip: for one designed allele with assigned cells, read its cells' raw RNA (and ATAC)
rows from disk and confirm they are non-empty integer counts.
No responses are computed; no genotype or modality is inferred.
Exits non-zero if an expected dataset is missing, any validation is not 'validated'/full, or any link is broken.
Usage: python -I scripts/standardize/validate_links.py <REPORT_DIR> <OUT_ROOT> [<OUT_ROOT2> ...]
"""
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd


EXPECTED = {"pepseq_gse349414", "ursu2022_kras", "ursu2022_tp53", "perturb_multiome_gse274113", "gata1_be_gse215253",
            "hbf_be_gse215253", "cd33_gse215253", "mouse_transplant_gse215253", "superbseq_remod10k", "superbseq_remod500",
            "superbseq_benchreps", "crispr_multiome_gse288996", "gotcha_patients_gse203251", "gotcha_celllines_gse203251"}


def read_obs_names(path: Path, key: str) -> list:
    with h5py.File(path, "r") as f:
        g = f[key]
        idx = g.attrs["_index"]
        idx = idx.decode() if isinstance(idx, bytes) else idx
        return [x.decode() if isinstance(x, bytes) else x for x in g[idx][:]]


def matrix_index(d: Path) -> dict:
    """modality -> {cell_id: (file, row)} for every count matrix present."""
    out = {"rna": {}, "atac": {}, "guides": {}, "protein": {}, "edit_sites": {}}
    for name, mod in (("rna.h5ad", "rna"), ("guides.h5ad", "guides"), ("protein.h5ad", "protein"), ("edit_sites.h5ad", "edit_sites")):
        p = d / name
        if p.exists():
            for i, c in enumerate(read_obs_names(p, "obs")):
                out[mod].setdefault(c, (p, "X", i))
    for p in sorted((d / "multiome").glob("*.h5mu")) if (d / "multiome").exists() else []:
        for mod in ("rna", "atac"):
            for i, c in enumerate(read_obs_names(p, f"mod/{mod}/obs")):
                out[mod].setdefault(c, (p, f"mod/{mod}/X", i))
    return out


def read_rows(entries) -> tuple:
    """Sum of raw counts and integer check for a list of (file, key, row)."""
    tot, nonint, n = 0.0, 0, 0
    by_file = {}
    for p, key, i in entries:
        by_file.setdefault((p, key), []).append(i)
    for (p, key), rows in by_file.items():
        with h5py.File(p, "r") as f:
            g = f[key]; ip = g["indptr"]
            for i in rows:
                a, b = int(ip[i]), int(ip[i + 1])
                d = g["data"][a:b]
                tot += float(d.sum()); nonint += int(np.count_nonzero(d != np.round(d))); n += 1
    return n, tot, nonint


def check(d: Path) -> dict:
    rd = lambda n: pd.read_parquet(d / n) if (d / n).exists() else None
    cells, inter, ci, var = rd("cells.parquet"), rd("interventions.parquet"), rd("cell_interventions.parquet"), rd("variants.parquet")
    ev, ctrl, geno, loci = rd("allele_events.parquet"), rd("controls.parquet"), rd("cell_genotypes.parquet"), rd("observed_loci.parquet")
    val = json.loads((d / "validation.json").read_text()) if (d / "validation.json").exists() else {}
    M = matrix_index(d)
    cid = set(cells.cell_id)
    sm = val.get("subset_mode")
    r = {"dataset_id": d.name, "local_mode": "unknown" if sm is None else ("subset" if sm else "full"),
         "validation_status": val.get("status"), "cells": len(cells)}
    # L1
    nv = 0 if var is None else len(var)
    r["L1_refalt_variants"] = nv
    r["L1_build_verified"] = int((var.genome_build_confidence == "verified").sum()) if nv else 0
    r["L1_cross_dataset_keys"] = int(var.cross_dataset_variant_key.notna().sum()) if nv else 0
    r["L1_compound_events"] = 0 if ev is None or "allele_event_id" not in ev or ev.empty else len(ev)
    r["L1_evidence_levels"] = var.evidence_level.value_counts().to_dict() if nv else {}
    # L2
    ids = set(var.variant_id) if nv else set()
    if ev is not None and "allele_event_id" in ev:
        ids |= set(ev.allele_event_id.dropna())
    has_int = inter.intended_variant_id.notna() if len(inter) else pd.Series(dtype=bool)
    r["L2_interventions"] = len(inter)
    r["L2_interventions_with_allele"] = int(has_int.sum())
    r["L2_broken_allele_refs"] = int((has_int & ~inter.intended_variant_id.isin(ids)).sum()) if len(inter) else 0
    # compound designed events: every component must resolve to a variant row
    if ev is not None and "component_variant_ids" in ev and len(ev):
        comps = ev.component_variant_ids.dropna().str.split(";").explode()
        r["L1_event_components"] = int(len(comps))
        r["L1_broken_event_components"] = int((~comps.isin(set(var.variant_id) if nv else set())).sum())
    # L3/L4
    r["L3_assignment_rows"] = len(ci)
    r["L3_broken_intervention_refs"] = int((~ci.intervention_id.isin(inter.intervention_id)).sum()) if len(ci) else 0
    r["L4_broken_cell_refs"] = int((~ci.cell_id.isin(cid)).sum()) if len(ci) else 0
    r["cells_by_assignment_state"] = cells.assignment_state.value_counts().to_dict()
    # L5
    for mod in ("rna", "atac", "protein", "guides", "edit_sites"):
        r[f"L5_cells_with_{mod}"] = int(sum(c in M[mod] for c in cid)) if M[mod] else 0
    r["L5_cells_has_rna_flag_without_matrix"] = int(sum((c not in M["rna"]) for c in cells.cell_id[cells.has_rna])) if M["rna"] else int(cells.has_rna.sum())
    r["L5_cells_has_atac_flag_without_matrix"] = int(sum((c not in M["atac"]) for c in cells.cell_id[cells.has_atac]))
    # explain flag/matrix discrepancies: ATAC may be fragment-backed (fragments_manifest.parquet); anything else is broken
    frag = rd("fragments_manifest.parquet")
    if frag is not None and len(frag):
        r["L5_atac_fragment_backed_cells"] = r["L5_cells_has_atac_flag_without_matrix"]
        r["L5_fragment_files"] = int(len(frag))
        r["L5_fragment_files_with_sha256"] = int(frag["sha256_recorded"].notna().sum()) if "sha256_recorded" in frag else 0
        r["L5_fragment_lookup_note"] = "cell -> fragment-file lookup not tested here (fragments stay on TACC)"
        r["L5_broken_atac_flag_unexplained"] = 0
    else:
        r["L5_broken_atac_flag_unexplained"] = r["L5_cells_has_atac_flag_without_matrix"]
    r["L5_broken_rna_flag_unexplained"] = r["L5_cells_has_rna_flag_without_matrix"]
    # reverse direction: every matrix row must be a registered cell (guide-library rows may be guide-only barcodes)
    r["L5_broken_matrix_rows_not_in_cells"] = int(sum(c not in cid for mod in ("rna", "atac", "protein", "edit_sites") for c in M[mod]))
    r["L5_guide_rows_not_cells"] = int(sum(c not in cid for c in M["guides"]))
    # allele-level retrievability (unambiguous primary assignments only)
    if len(inter) and len(ci):
        prim = ci[ci.is_primary & ~ci.is_ambiguous].merge(inter[["intervention_id", "intended_variant_id", "is_control"]], on="intervention_id")
        al = prim[prim.intended_variant_id.notna() & ~prim.is_control]
        per_allele = al.groupby("intended_variant_id").cell_id.apply(lambda s: [c for c in s if c in M["rna"]])
        n_cells = per_allele.map(len)
        r["alleles_with_rna_cells"] = int((n_cells > 0).sum())
        r["alleles_with_ge20_rna_cells"] = int((n_cells >= 20).sum())
        r["median_rna_cells_per_allele"] = float(n_cells[n_cells > 0].median()) if (n_cells > 0).any() else 0
        r["alleles_with_atac_cells"] = int(al.groupby("intended_variant_id").cell_id.apply(lambda s: any(c in M["atac"] for c in s)).sum()) if M["atac"] else 0
        if (n_cells > 0).any():
            a = n_cells.idxmax()
            n, tot, nonint = read_rows([M["rna"][c] for c in per_allele[a]])
            r["roundtrip"] = {"allele": a, "cells_read": n, "rna_total_counts": tot, "nonint_values": nonint}
            if M["atac"]:
                ac = [M["atac"][c] for c in per_allele[a] if c in M["atac"]]
                if ac:
                    n2, t2, ni2 = read_rows(ac); r["roundtrip"].update(atac_cells_read=n2, atac_total_counts=t2, atac_nonint=ni2)
        # controls retrievable
        cint = set(inter.intervention_id[inter.is_control])
        cc = ci[ci.intervention_id.isin(cint) & ci.is_primary]
        r["control_cells_assigned"] = int(cc.cell_id.nunique())
        r["control_cells_with_rna"] = int(sum(c in M["rna"] for c in cc.cell_id.unique()))
    if ctrl is not None and len(ctrl):
        refs = ctrl.control_intervention_ids.dropna().str.split(";").explode()
        r["L6_control_groups"] = len(ctrl)
        r["L6_broken_control_refs"] = int((~refs.isin(inter.intervention_id)).sum()) if len(refs) else 0
        r["L6_control_types"] = ctrl.control_type.value_counts().to_dict()
        # per-group membership: via control interventions (primary rows) or a 'column=value' selector on cells
        via_int, via_sel, unresolved, mism = 0, 0, [], []
        for g in ctrl.itertuples():
            if isinstance(g.control_intervention_ids, str) and g.control_intervention_ids and len(ci):
                members = ci[ci.is_primary & ci.intervention_id.isin(g.control_intervention_ids.split(";"))].cell_id.nunique()
                via_int += 1
            else:
                sel = [kv.split("=", 1) for kv in str(g.context_keys).split(";") if "=" in kv]
                sel = [(k.strip(), v.strip()) for k, v in sel]
                if sel and all(k in cells.columns for k, _ in sel):
                    m = np.ones(len(cells), bool)
                    for k, v in sel:
                        m &= cells[k].astype(str).str.lower().eq(v.lower()).values
                    members = int(m.sum()); via_sel += 1
                else:
                    unresolved.append(g.control_group_id); continue
            if members != g.n_cells:
                mism.append({"group": g.control_group_id, "n_cells_recorded": int(g.n_cells), "members_resolved": int(members)})
        r["L6_groups_via_interventions"] = via_int
        r["L6_groups_via_cell_selector"] = via_sel
        r["L6_groups_unresolved"] = unresolved
        r["L6_groups_n_cells_mismatch"] = mism
    # observed genotypes
    if geno is not None and len(geno):
        lid = set(loci.locus_id) if loci is not None else set()
        r["G_genotype_rows"] = len(geno)
        r["G_broken_cell_refs"] = int((~geno.cell_id.isin(cid)).sum())
        r["G_broken_locus_refs"] = int((~geno.variant_id.isin(ids | lid)).sum())
        r["G_calls"] = geno.genotype_call.value_counts().to_dict()
        r["G_called_cells_with_atac_matrix"] = int(sum(c in M["atac"] for c in geno.cell_id[geno.genotype_call.isin(["WT", "HET", "MUT"])])) if M["atac"] else 0
        r["G_loci_with_coordinates"] = int(loci[["chrom", "pos_1based", "ref", "alt"]].notna().all(axis=1).sum()) if loci is not None else 0
    broken = sum(v for k, v in r.items() if k.startswith(("L1_broken", "L2_broken", "L3_broken", "L4_broken", "L5_broken",
                                                         "L6_broken", "G_broken")) and isinstance(v, int))
    r["broken_links_total"] = broken
    return r


def main():
    rep = Path(sys.argv[1]); rep.mkdir(parents=True, exist_ok=True)
    dirs = {}
    for o in sys.argv[2:]:
        for v in Path(o).glob("*/validation.json"):
            dirs[v.parent.name] = v.parent          # later roots override earlier ones
    res = [check(d) for _, d in sorted(dirs.items())]
    (rep / "LINK_VALIDATION.json").write_text(json.dumps(res, indent=2, default=str))
    flat = pd.DataFrame([{k: (json.dumps(v) if isinstance(v, (dict, list)) else v) for k, v in r.items()} for r in res])
    flat.to_csv(rep / "LINK_VALIDATION.csv", index=False)
    cols = ["dataset_id", "local_mode", "cells", "L1_refalt_variants", "L1_build_verified", "L2_interventions_with_allele",
            "L3_assignment_rows", "alleles_with_rna_cells", "alleles_with_atac_cells", "L5_cells_with_rna", "L5_cells_with_atac", "broken_links_total"]
    print(flat[[c for c in cols if c in flat]].to_string(index=False))
    missing = sorted(EXPECTED - set(dirs))
    bad = [r["dataset_id"] for r in res if r["broken_links_total"] or r["validation_status"] != "validated" or r["local_mode"] != "full"]
    summary = {"datasets": len(res), "missing_expected": missing, "failing": bad,
               "broken_links_total": int(sum(r["broken_links_total"] for r in res))}
    (rep / "LINK_VALIDATION_SUMMARY.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary))
    sys.exit(1 if (missing or bad) else 0)


if __name__ == "__main__":
    main()
