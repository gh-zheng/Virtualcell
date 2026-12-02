"""Shared utilities for the v1 raw-count standardization.

Design rules implemented here (see reports/standardization_v1/SCHEMA_V1.md):
  * canonical X = CSR, cells x features, nonnegative integer dtype, raw counts
  * all outputs are written to '<path>.tmp' and atomically renamed (idempotent re-runs)
  * matrix invariants (shape, nnz, sums, row/col-sum hashes, integer, nonnegative) are computed
    while streaming the source and recomputed from the written file
  * relational tables are validated against schema_v1.json before writing
"""
from __future__ import annotations

import hashlib
import json
import os
import platform
import subprocess
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

SCHEMA_PATH = Path(__file__).with_name("schema_v1.json")
SCHEMA = json.loads(SCHEMA_PATH.read_text())
SCHEMA_VERSION = SCHEMA["schema_version"]
COUNT_DTYPE = np.int32
INT32_MAX = np.iinfo(np.int32).max


# ----------------------------------------------------------------------------- identifiers
def enc(component) -> str:
    """Percent-encode the characters reserved by the cell_id format."""
    return str(component).replace("%", "%25").replace("|", "%7C")


def make_cell_ids(dataset_id: str, sample_ids, barcodes) -> np.ndarray:
    s = pd.Series(sample_ids, dtype="string").map(enc)
    b = pd.Series(barcodes, dtype="string").map(enc)
    return (enc(dataset_id) + "|" + s + "|" + b).to_numpy(dtype=object)


def assert_unique(values, what: str):
    v = pd.Index(values)
    if not v.is_unique:
        dup = v[v.duplicated()].unique()[:5].tolist()
        raise ValueError(f"{what} not unique; examples: {dup}")


# ----------------------------------------------------------------------------- schema
_PD_KIND = {"string": ("O", "U", "S", "string"), "int64": ("i", "u"), "float64": ("f", "i", "u"), "bool": ("b",)}


def validate_table(df: pd.DataFrame, table: str) -> list[str]:
    """Return a list of schema violations (empty list = valid)."""
    spec = SCHEMA["tables"][table]
    errs = []
    cols = spec["columns"]
    for c, cs in cols.items():
        if c not in df.columns:
            errs.append(f"{table}: missing column {c}")
            continue
        s = df[c]
        if not cs["nullable"] and s.isna().any():
            errs.append(f"{table}.{c}: {int(s.isna().sum())} nulls in non-nullable column")
        nn = s.dropna()
        kind = str(s.dtype) if str(s.dtype) == "string" else s.dtype.kind
        ok_kinds = _PD_KIND[cs["type"]]
        if len(nn) and kind not in ok_kinds and not (cs["type"] == "bool" and str(s.dtype) == "boolean") \
                and not (cs["type"] in ("int64", "float64") and str(s.dtype) in ("Int64", "Float64")):
            errs.append(f"{table}.{c}: dtype {s.dtype} incompatible with {cs['type']}")
        allowed = SCHEMA["enums"][cs["enum"]] if "enum" in cs else cs.get("enum_values")
        if allowed is not None and len(nn):
            bad = set(nn.astype(str).unique()) - set(allowed)
            if bad:
                errs.append(f"{table}.{c}: values outside enum: {sorted(bad)[:5]}")
    extra = [c for c in df.columns if c not in cols and not c.startswith("src_")]
    if extra:
        errs.append(f"{table}: non-schema columns without 'src_' prefix: {extra}")
    pk = spec["primary_key"]
    if all(k in df.columns for k in pk) and df.duplicated(pk).any():
        errs.append(f"{table}: primary key {pk} not unique ({int(df.duplicated(pk).sum())} duplicates)")
    return errs


def order_columns(df: pd.DataFrame, table: str) -> pd.DataFrame:
    cols = list(SCHEMA["tables"][table]["columns"])
    return df[[c for c in cols if c in df.columns] + sorted(c for c in df.columns if c not in cols)]


# ----------------------------------------------------------------------------- atomic writes
def atomic_path(path: Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    return path.with_name(path.name + ".tmp")


def commit(tmp: Path, final: Path):
    os.replace(tmp, final)


def write_parquet(df: pd.DataFrame, path: Path, table: str | None = None) -> dict:
    if table:
        df = order_columns(df, table)
        errs = validate_table(df, table)
        if errs:
            raise ValueError("schema validation failed:\n  " + "\n  ".join(errs))
    tmp = atomic_path(path)
    df.to_parquet(tmp, index=False, compression="zstd")
    commit(tmp, Path(path))
    return {"file": Path(path).name, "rows": int(len(df)), "columns": int(df.shape[1])}


def write_json(obj, path: Path):
    tmp = atomic_path(path)
    tmp.write_text(json.dumps(obj, indent=2, default=_json_default))
    commit(tmp, Path(path))


def write_yaml(obj, path: Path):
    import yaml
    tmp = atomic_path(path)
    tmp.write_text(yaml.safe_dump(json.loads(json.dumps(obj, default=_json_default)), sort_keys=False, allow_unicode=True))
    commit(tmp, Path(path))


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, (np.ndarray,)):
        return o.tolist()
    if isinstance(o, Path):
        return str(o)
    return str(o)


# ----------------------------------------------------------------------------- matrix invariants
@dataclass
class MatrixStats:
    n_rows: int = 0
    n_cols: int = 0
    nnz: int = 0
    total: int = 0
    max_value: float = 0.0
    nonint_values: int = 0
    negative_values: int = 0
    explicit_zeros: int = 0
    row_sums: list = field(default_factory=list)
    col_sums: np.ndarray | None = None

    def update(self, block: sp.csr_matrix):
        """Accumulate statistics from a CSR row block (source values, before casting)."""
        d = block.data
        self.n_rows += block.shape[0]
        self.n_cols = block.shape[1]
        self.nnz += int(block.nnz)
        if d.size:
            self.max_value = max(self.max_value, float(d.max()))
            self.nonint_values += int(np.count_nonzero(d != np.round(d)))
            self.negative_values += int(np.count_nonzero(d < 0))
            self.explicit_zeros += int(np.count_nonzero(d == 0))
        rs = np.asarray(block.sum(axis=1), dtype=np.float64).ravel()
        self.row_sums.append(rs)
        cs = np.bincount(block.indices, weights=d.astype(np.float64), minlength=block.shape[1])
        self.col_sums = cs if self.col_sums is None else self.col_sums + cs
        self.total += int(round(float(rs.sum())))

    def summary(self) -> dict:
        rs = np.concatenate(self.row_sums) if self.row_sums else np.zeros(0)
        cs = self.col_sums if self.col_sums is not None else np.zeros(0)
        return {
            "shape": [int(self.n_rows), int(self.n_cols)],
            "nnz": int(self.nnz),
            "total_count": int(self.total),
            "max_value": float(self.max_value),
            "nonint_values": int(self.nonint_values),
            "negative_values": int(self.negative_values),
            "explicit_zeros": int(self.explicit_zeros),
            "row_sums_sha256": sha_int(rs),
            "col_sums_sha256": sha_int(cs),
        }


def sha_int(a: np.ndarray) -> str:
    return hashlib.sha256(np.round(np.asarray(a, dtype=np.float64)).astype(np.int64).tobytes()).hexdigest()


def to_count_block(block: sp.csr_matrix, stats: MatrixStats | None = None) -> sp.csr_matrix:
    """Validate a source CSR block (integer, nonnegative), record stats, cast to COUNT_DTYPE."""
    block = sp.csr_matrix(block)
    if stats is not None:
        stats.update(block)
    d = block.data
    if d.size:
        if np.any(d < 0):
            raise ValueError("negative values in source block: not raw counts")
        if np.any(d != np.round(d)):
            raise ValueError("non-integer values in source block: not raw counts")
        if d.max() > INT32_MAX:
            raise ValueError("count exceeds int32 range")
    out = sp.csr_matrix((d.astype(COUNT_DTYPE), block.indices.astype(np.int32), block.indptr.astype(np.int64)),
                        shape=block.shape)
    out.sort_indices()
    return out


# ----------------------------------------------------------------------------- streaming h5ad writer
class StreamingH5adWriter:
    """Write a CSR count matrix to .h5ad row-block by row-block (constant memory), then obs/var.

    The file follows the AnnData on-disk spec (encoding-type 'anndata', X 'csr_matrix'), and is
    written to '<path>.tmp' and renamed on close() only if everything succeeded.
    """

    def __init__(self, path: Path, n_cols: int, compression="gzip", chunk=1_000_000):
        self.final = Path(path)
        self.tmp = atomic_path(self.final)
        if self.tmp.exists():
            self.tmp.unlink()
        self.f = h5py.File(self.tmp, "w")
        self.n_cols = n_cols
        self.n_rows = 0
        self.nnz = 0
        g = self.f.create_group("X")
        g.attrs["encoding-type"] = "csr_matrix"
        g.attrs["encoding-version"] = "0.1.0"
        kw = dict(compression=compression, chunks=(chunk,), maxshape=(None,))
        self.data = g.create_dataset("data", shape=(0,), dtype=COUNT_DTYPE, **kw)
        self.indices = g.create_dataset("indices", shape=(0,), dtype=np.int32, **kw)
        self.indptr = [np.zeros(1, dtype=np.int64)]

    def append(self, block: sp.csr_matrix):
        assert block.shape[1] == self.n_cols, (block.shape, self.n_cols)
        n = block.nnz
        if n:
            self.data.resize((self.nnz + n,))
            self.indices.resize((self.nnz + n,))
            self.data[self.nnz:] = block.data
            self.indices[self.nnz:] = block.indices
        self.indptr.append(block.indptr[1:].astype(np.int64) + self.nnz)
        self.nnz += n
        self.n_rows += block.shape[0]

    def close(self, obs: pd.DataFrame, var: pd.DataFrame, uns: dict | None = None):
        from anndata.io import write_elem
        assert len(obs) == self.n_rows, (len(obs), self.n_rows)
        assert len(var) == self.n_cols, (len(var), self.n_cols)
        g = self.f["X"]
        g.create_dataset("indptr", data=np.concatenate(self.indptr), compression="gzip")
        g.attrs["shape"] = np.array([self.n_rows, self.n_cols], dtype=np.int64)
        write_elem(self.f, "obs", obs)
        write_elem(self.f, "var", var)
        for k in ("obsm", "varm", "obsp", "varp", "layers"):
            write_elem(self.f, k, {})
        write_elem(self.f, "uns", uns or {})
        self.f.attrs["encoding-type"] = "anndata"
        self.f.attrs["encoding-version"] = "0.1.0"
        self.f.close()
        commit(self.tmp, self.final)

    def abort(self):
        try:
            self.f.close()
        finally:
            if self.tmp.exists():
                self.tmp.unlink()


def h5ad_matrix_stats(path: Path, key: str = "X", step: int = 50_000) -> dict:
    """Recompute invariants from a written .h5ad / .h5mu CSR matrix (streamed, constant memory)."""
    st = MatrixStats()
    with h5py.File(path, "r") as f:
        g = f[key]
        enc_type = g.attrs["encoding-type"]
        if isinstance(enc_type, bytes):
            enc_type = enc_type.decode()
        assert enc_type == "csr_matrix", f"{path}:{key} is {enc_type}, expected csr_matrix"
        shape = tuple(int(x) for x in g.attrs["shape"])
        indptr = g["indptr"][:]
        dtype = g["data"].dtype
        for s in range(0, shape[0], step):
            e = min(s + step, shape[0])
            a, b = indptr[s], indptr[e]
            blk = sp.csr_matrix((g["data"][a:b], g["indices"][a:b], indptr[s:e + 1] - a), shape=(e - s, shape[1]))
            st.update(blk)
        if shape[0] == 0:
            st.n_cols = shape[1]
    out = st.summary()
    out["dtype"] = str(dtype)
    return out


def compare_stats(source: dict, written: dict) -> list[str]:
    keys = ["shape", "nnz", "total_count", "row_sums_sha256", "col_sums_sha256"]
    errs = [f"{k}: source={source[k]} written={written[k]}" for k in keys if source[k] != written[k]]
    if written["nonint_values"] or written["negative_values"]:
        errs.append("written matrix has non-integer or negative values")
    if written.get("dtype") not in ("int32", "int64"):
        errs.append(f"written dtype {written.get('dtype')} is not an integer type")
    return errs


# ----------------------------------------------------------------------------- provenance
def file_sha256(path: Path, block=1 << 22) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(block), b""):
            h.update(b)
    return h.hexdigest()


def provenance_lookup(root: Path) -> dict:
    """sha256 / size / url per source file from the existing download provenance tables."""
    rows = []
    for p in [root / "metadata/download_provenance.tsv", root / "metadata/tacc_provenance.tsv"]:
        if p.exists():
            rows.append(pd.read_csv(p, sep="\t", dtype=str))
    if not rows:
        return {}
    df = pd.concat(rows).drop_duplicates("dest", keep="last")
    return {r.dest: {"url": r.url, "bytes": int(r.actual_bytes), "sha256": r.sha256} for r in df.itertuples()}


def source_record(root: Path, rel: str, prov: dict) -> dict:
    p = root / rel
    rec = {"path": rel, "bytes": p.stat().st_size if p.exists() else None}
    if rel in prov:
        rec.update(url=prov[rel]["url"], sha256_recorded=prov[rel]["sha256"],
                   size_matches_provenance=rec["bytes"] == prov[rel]["bytes"])
    elif p.exists() and rec["bytes"] < (2 << 30):
        rec["sha256_computed"] = file_sha256(p)        # file not in the download provenance tables: hash it here
    return rec


def environment_info(root: Path) -> dict:
    from importlib.metadata import version as _v
    try:
        commit_id = subprocess.run(["git", "-C", str(root), "rev-parse", "HEAD"], capture_output=True, text=True,
                                   timeout=10).stdout.strip() or None
        dirty = bool(subprocess.run(["git", "-C", str(root), "status", "--porcelain", "--", "scripts/standardize"],
                                    capture_output=True, text=True, timeout=10).stdout.strip())
    except Exception:
        commit_id, dirty = None, None
    return {"python": sys.version.split()[0], "platform": platform.platform(), "host": platform.node(),
            **{pkg: _v(pkg) for pkg in ("numpy", "pandas", "scipy", "anndata", "h5py", "mudata", "pyarrow")},
            "code_commit": commit_id, "standardize_code_uncommitted_changes": dirty,
            "run_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}


def peak_rss_gb() -> float | None:
    try:
        import resource  # POSIX only
        r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return round(r / 1024 / 1024, 2) if sys.platform != "darwin" else round(r / 1024 ** 3, 2)
    except Exception:
        try:
            import psutil
            return round(psutil.Process().memory_info().peak_wset / 1024 ** 3, 2)
        except Exception:
            return None


class Timer:
    def __init__(self):
        self.t0 = time.time()

    def s(self) -> float:
        return round(time.time() - self.t0, 1)


def log(msg: str):
    print(time.strftime("[%H:%M:%S] ") + msg, flush=True)
