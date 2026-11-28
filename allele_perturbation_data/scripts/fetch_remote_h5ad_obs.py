"""Read only the .obs table of a remote (HTTP-served) .h5ad via HTTP range requests.
Avoids downloading multi-GB files when only per-cell metadata is needed.
Usage: python -I scripts/fetch_remote_h5ad_obs.py <url> <out.csv.gz> [col1,col2,...]
"""
import sys, fsspec, h5py
from anndata.io import read_elem  # anndata >= 0.11
url, out = sys.argv[1], sys.argv[2]
cols = sys.argv[3].split(",") if len(sys.argv) > 3 else None
with fsspec.open(url, "rb", block_size=2**22, cache_type="blockcache") as f, h5py.File(f, "r") as h:
    o = h["obs"]
    keep = cols or [k for k in o.attrs["column-order"]]
    import pandas as pd
    idx = read_elem(o[o.attrs["_index"]])
    df = pd.DataFrame({k: read_elem(o[k]) for k in keep}, index=idx)
df.to_csv(out, compression="gzip")
print(out, df.shape)
