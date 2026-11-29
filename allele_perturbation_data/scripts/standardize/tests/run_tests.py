"""Self-contained tests for the v1 standardization code (no pytest needed, no real data needed).

Builds small synthetic fixtures in a temporary directory:
  * common: cell-id encoding, schema validation (good + deliberately bad tables), integer/negative guards,
    streaming h5ad writer round trip incl. empty rows, matrix-stat comparison, atomic writes
  * Ursu: synthetic row-sorted cells x genes MatrixMarket + variants2cell (tab) with WT / synonymous /
    substitution / multiple / unassigned cells, run through convert_ursu.convert() end to end
  * Ursu: an UNSORTED MatrixMarket must be refused (fail closed)
Usage: python -I scripts/standardize/tests/run_tests.py
"""
import gzip
import json
import sys
import tempfile
import traceback
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import common as C  # noqa: E402

RESULTS = []


def test(fn):
    try:
        fn()
        RESULTS.append((fn.__name__, "PASS", ""))
    except Exception as e:  # noqa: BLE001
        RESULTS.append((fn.__name__, "FAIL", f"{type(e).__name__}: {e}\n{traceback.format_exc(limit=3)}"))
    return fn


@test
def test_cell_id_encoding():
    ids = C.make_cell_ids("ds", ["s|1", "s%2"], ["AAAC-1", "B|C"])
    assert list(ids) == ["ds|s%7C1|AAAC-1", "ds|s%252|B%7CC"], ids
    try:
        C.assert_unique(["a", "a"], "x")
        raise AssertionError("duplicate not detected")
    except ValueError:
        pass


@test
def test_schema_validation_catches_errors():
    good = pd.DataFrame({"control_group_id": ["g1"], "dataset_id": ["d"], "control_type": ["wt_orf"],
                         "control_intervention_ids": [None], "context_keys": ["k"], "eligible_intervention_scope": ["s"],
                         "matching_variables": ["m"], "n_cells": np.array([3], dtype=np.int64),
                         "compatibility_notes": [None], "confounders": [None]})
    assert C.validate_table(good, "controls") == [], C.validate_table(good, "controls")
    bad = good.assign(control_type="invented", extra=1)
    bad = pd.concat([bad, bad])
    errs = " ".join(C.validate_table(bad, "controls"))
    assert "outside enum" in errs and "src_" in errs and "primary key" in errs, errs
    assert any("missing column" in e for e in C.validate_table(good.drop(columns="n_cells"), "controls"))


@test
def test_count_guards():
    ok = C.to_count_block(sp.csr_matrix(np.array([[0, 2.0], [3.0, 0]])))
    assert ok.dtype == np.int32 and ok.sum() == 5
    for bad in (np.array([[0.5, 0]]), np.array([[-1.0, 0]])):
        try:
            C.to_count_block(sp.csr_matrix(bad))
            raise AssertionError("bad block accepted")
        except ValueError:
            pass


@test
def test_streaming_writer_roundtrip_with_empty_rows():
    import anndata as ad
    rng = np.random.default_rng(0)
    M = sp.random(53, 17, density=0.2, format="csr", random_state=1)
    M.data = np.round(M.data * 10) + 1
    M = M.tolil(); M[5, :] = 0; M[52, :] = 0; M = M.tocsr()   # empty rows incl. last
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "x.h5ad"
        st = C.MatrixStats()
        w = C.StreamingH5adWriter(p, n_cols=17)
        for s in (0, 20, 40):
            w.append(C.to_count_block(M[s:s + 20], st))
        obs = pd.DataFrame(index=[f"c{i}" for i in range(53)]); var = pd.DataFrame(index=[f"g{j}" for j in range(17)])
        w.close(obs, var)
        assert not (Path(td) / "x.h5ad.tmp").exists()
        a = ad.read_h5ad(p)
        assert a.shape == (53, 17) and (a.X != M).nnz == 0 and a.X.dtype == np.int32
        assert C.compare_stats(st.summary(), C.h5ad_matrix_stats(p)) == []
        st2 = st.summary(); st2["total_count"] += 1
        assert C.compare_stats(st2, C.h5ad_matrix_stats(p)), "stat mismatch not detected"


def _write_mtx(path, M, shuffle=False):
    coo = M.tocoo()
    rows = np.stack([coo.row + 1, coo.col + 1, coo.data.astype(int)], 1)
    rows = rows[np.lexsort((rows[:, 1], rows[:, 0]))]
    if shuffle:
        rows = rows[::-1]
    with gzip.open(path, "wt") as fh:
        fh.write("%%MatrixMarket matrix coordinate integer general\n%\n")
        fh.write(f"{M.shape[0]} {M.shape[1]} {len(rows)}\n")
        for r in rows:
            fh.write(f"{r[0]} {r[1]} {r[2]}\n")


def _ursu_fixture(root: Path, gene="KRAS", shuffle=False):
    d = root / "raw/Ursu_KRAS_TP53"; d.mkdir(parents=True)
    n, g = 12, 9
    M = sp.random(n, g, density=0.4, format="csr", random_state=3); M.data = np.round(M.data * 20) + 1
    M = M.tolil(); M[n - 1, :] = 0; M = M.tocsr()
    pre = d / f"GSE161824_A549_{gene}"
    _write_mtx(Path(f"{pre}.rawcounts.matrix.mtx.gz"), M, shuffle)
    cells = [f"AAAC{i:04d}-1-{i % 2}" for i in range(n)]
    pd.Series(cells).to_csv(f"{pre}.rawcounts.cells.csv.gz", header=False, index=False)
    pd.Series([f"G{j}" for j in range(g - 1)] + ["G0"]).to_csv(f"{pre}.rawcounts.genes.csv.gz", header=False, index=False)  # dup symbol
    labels = ["WT", "T50T", "G12D", "AG59GV"]
    lab = ["WT", "T50T", "G12D", "G12D", "AG59GV", "multiple", "unassigned", "WT", "G12D", "multiple", "unassigned", "T50T"]
    det = [l if l != "multiple" else "G12D,T50T" for l in lab]
    v = pd.DataFrame({"batch": [i % 2 for i in range(n)], "n_counts": np.arange(n) * 100.0})
    for L in labels:
        v[L] = [(2.0 if (l == L or (l == "multiple" and L in ("G12D", "T50T"))) else 0.0) for l in lab]
    v["variant"] = lab; v["variant.detailed_multi"] = det; v["cell"] = cells
    v.to_csv(f"{pre}.variants2cell.csv.gz", sep="\t", index=False)
    pd.Series(cells[:8]).to_csv(f"{pre}.processed.cells.csv.gz", header=False, index=False)
    pd.DataFrame({"cell": cells[:8], "percent_mito": 0.01, "n_counts_original": 1.0, "louvain": 0, "phase.multi": "G1"}).to_csv(
        f"{pre}.processed.cells.metadata.csv.gz", index=False)
    return M


@test
def test_ursu_end_to_end():
    import anndata as ad
    import convert_ursu as U
    with tempfile.TemporaryDirectory() as td:
        root, out = Path(td) / "data", Path(td) / "out"
        M = _ursu_fixture(root)
        v = U.convert("KRAS", root, out, None)
        assert v["status"] == "validated", v["errors"]
        o = out / "ursu2022_kras"
        a = ad.read_h5ad(o / "rna.h5ad")
        assert (a.X != M).nnz == 0 and a.shape == M.shape and a.var_names.is_unique
        ci = pd.read_parquet(o / "cell_interventions.parquet")
        cells = pd.read_parquet(o / "cells.parquet")
        assert cells.assignment_state.value_counts().to_dict() == {"single": 8, "multiple": 2, "none": 2}
        assert len(ci) == 8 + 2 * 2 and ci.is_ambiguous.sum() == 4
        inter = pd.read_parquet(o / "interventions.parquet").set_index("source_intervention_label")
        assert inter.loc["WT", "control_type"] == "wt_orf" and inter.loc["T50T", "control_type"] == "synonymous_orf"
        assert inter.loc["AG59GV", "src_label_class"] == "multi_substitution_construct"
        assert (inter.intervention_type == "orf_overexpression").all()
        assert len(pd.read_parquet(o / "variants.parquet")) == 0
        assert json.loads((o / "validation.json").read_text())["features"]["duplicated_symbols_suffixed"] == 2


@test
def test_ursu_unsorted_mtx_refused():
    import convert_ursu as U
    with tempfile.TemporaryDirectory() as td:
        root, out = Path(td) / "data", Path(td) / "out"
        _ursu_fixture(root, shuffle=True)
        try:
            U.convert("KRAS", root, out, None)
            raise AssertionError("unsorted input accepted")
        except RuntimeError as e:
            assert "not row-sorted" in str(e)
        assert not (out / "ursu2022_kras" / "rna.h5ad").exists(), "partial output left behind"


@test
def test_gse288996_guide_file_orientation():
    import convert_crispr_multiome_gse288996 as G
    with tempfile.TemporaryDirectory() as td:
        a, b = Path(td) / "a.txt.gz", Path(td) / "b.txt.gz"
        with gzip.open(a, "wt") as fh:
            fh.write("693817 ADNP_1\n346442 ADNP_2\n")          # K562 layout: count name
        with gzip.open(b, "wt") as fh:
            fh.write("GATA5_1=1\t428555\nNTCTL_1=1\t311483\n")  # iPSC layout: name count
        da, db = G.parse_guides(a), G.parse_guides(b)
        assert da.guide_label.tolist() == ["ADNP_1", "ADNP_2"] and da.library_umi_total.tolist() == [693817, 346442]
        assert db.guide_label.tolist() == ["GATA5_1=1", "NTCTL_1=1"] and db.library_umi_total.tolist() == [428555, 311483]


@test
def test_hbf_design_name_parsing():
    import convert_gata1_gse215253 as G
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        (root / "metadata/reference").mkdir(parents=True)
        ref = list("A" * 400)
        ref[5254783 - G.HBF_REF_START] = "T"                  # REF base for the single edit
        ref[5254772 - G.HBF_REF_START] = "A"; ref[5254773 - G.HBF_REF_START] = "A"
        spacer = "CCCCCGGGGGTTTTTCCCCC"
        start = 5254783 - G.HBF_REF_START - 10
        ref[start:start + 20] = list(spacer); ref[5254783 - G.HBF_REF_START] = spacer[10]
        (root / G.HBF_REF).write_text("".join(ref))
        d = G.parse_hbf_designs(root, [spacer, "S2", "S3", "S4"],
                                [f"5254783{spacer[10]}_C", "5254772A_G_5254773A_G", "5254775_no_edit", "non_targ_1"])
        assert d[spacer]["kind"] == "edit" and d[spacer]["components"][0][3] and d[spacer]["spacer_near_edit"]
        assert d["S2"]["kind"] == "edit" and len(d["S2"]["components"]) == 2 and d["S2"]["event_id"].endswith("event:5254772A_G_5254773A_G")
        assert d["S3"]["kind"] == "no_edit" and d["S4"]["kind"] == "non_targeting"
        v, e = G.design_tables("hbf_be_gse215253", d)
        assert len(v) == 3 and len(e) == 1
        # S2 has no spacer match in the window -> not verified, no cross-dataset key
        s2 = v[v.source_variant_id == "5254772A_G"].iloc[0]
        assert s2.genome_build_confidence == "inferred" and s2.cross_dataset_variant_key is None


if __name__ == "__main__":
    for name, status, msg in RESULTS:
        print(f"{status}  {name}" + (f"\n{msg}" if msg else ""))
    n_fail = sum(s == "FAIL" for _, s, _ in RESULTS)
    print(f"\n{len(RESULTS) - n_fail}/{len(RESULTS)} passed")
    sys.exit(1 if n_fail else 0)
