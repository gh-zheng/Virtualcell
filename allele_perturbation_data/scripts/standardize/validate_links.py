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
Usage: python -I scripts/standardize/validate_links.py <REPORT_DIR> <OUT_ROOT> [<OUT_ROOT2> ...]
"""
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd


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
    r = {"dataset_id": d.name, "local_mode": "subset" if val.get("subset_mode") else "full", "cells": len(cells)}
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
    # observed genotypes
    if geno is not None and len(geno):
        lid = set(loci.locus_id) if loci is not None else set()
        r["G_genotype_rows"] = len(geno)
        r["G_broken_cell_refs"] = int((~geno.cell_id.isin(cid)).sum())
        r["G_broken_locus_refs"] = int((~geno.variant_id.isin(ids | lid)).sum())
        r["G_calls"] = geno.genotype_call.value_counts().to_dict()
        r["G_called_cells_with_atac_matrix"] = int(sum(c in M["atac"] for c in geno.cell_id[geno.genotype_call.isin(["WT", "HET", "MUT"])])) if M["atac"] else 0
        r["G_loci_with_coordinates"] = int(loci[["chrom", "pos_1based", "ref", "alt"]].notna().all(axis=1).sum()) if loci is not None else 0
    broken = sum(v for k, v in r.items() if k.startswith(("L2_broken", "L3_broken", "L4_broken", "L6_broken", "G_broken")) and isinstance(v, int))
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
    flat = pd.DataFrame([{k: (json.dumps(v) if isinstance(v, dict) else v) for k, v in r.items()} for r in res])
    flat.to_csv(rep / "LINK_VALIDATION.csv", index=False)
    cols = ["dataset_id", "local_mode", "cells", "L1_refalt_variants", "L1_build_verified", "L2_interventions_with_allele",
            "L3_assignment_rows", "alleles_with_rna_cells", "alleles_with_atac_cells", "L5_cells_with_rna", "L5_cells_with_atac", "broken_links_total"]
    print(flat[[c for c in cols if c in flat]].to_string(index=False))


if __name__ == "__main__":
    main()
