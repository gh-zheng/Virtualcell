"""Fetch GRCh38 reference bases for designed alleles from the Ensembl REST API (GRCh38 assembly).

Used to test whether PEP-seq designed coordinates/REF bases are consistent with GRCh38 before any
cross-dataset variant key is assigned. Writes metadata/reference/pepseq_ref_check_GRCh38.tsv.
Usage: python -I scripts/standardize/fetch_ref_bases_grch38.py <DATA_ROOT>
"""
import sys, json, time, urllib.request
from pathlib import Path
import pandas as pd

root = Path(sys.argv[1])
fr = pd.read_csv(root / "raw/PEPseq/GSE349414_feature_reference.csv.gz")
p = fr["name"].str.extract(r"^(?P<cls>[A-Za-z_]+?)_(?P<chrom>chr[0-9XYM]+)_(?P<pos>\d+)_(?P<ref>[ACGT]+)_(?P<alt>[ACGT]+)_(?P<gene>.+)$")
al = p.drop_duplicates(["chrom", "pos", "ref", "alt"]).copy()
al["pos"] = al.pos.astype(int); al["end"] = al.pos + al.ref.str.len() - 1
al["region"] = al.chrom.str[3:] + ":" + al.pos.astype(str) + ".." + al.end.astype(str) + ":1"
out = {}
regions = sorted(set(al.region))
for i in range(0, len(regions), 50):
    body = json.dumps({"regions": regions[i:i + 50]}).encode()
    req = urllib.request.Request("https://rest.ensembl.org/sequence/region/human", data=body,
                                 headers={"Content-Type": "application/json", "Accept": "application/json",
                                          "User-Agent": "allele-data-standardization/1.0"})
    for attempt in range(5):
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                for rec in json.load(r):
                    out[rec["query"]] = rec["seq"].upper()
            break
        except Exception as e:
            time.sleep(3 * (attempt + 1))
    time.sleep(0.4)
al["grch38_ref"] = al.region.map(out)
al["ref_matches_grch38"] = al.grch38_ref == al.ref
al["alt_differs_from_ref"] = al.alt != al.ref
dst = root / "metadata/reference/pepseq_ref_check_GRCh38.tsv"
al[["cls", "chrom", "pos", "ref", "alt", "gene", "region", "grch38_ref", "ref_matches_grch38", "alt_differs_from_ref"]].to_csv(dst, sep="\t", index=False)
print(f"alleles={len(al)} fetched={al.grch38_ref.notna().sum()} ref_match={int(al.ref_matches_grch38.sum())} "
      f"alt!=ref={int(al.alt_differs_from_ref.sum())} -> {dst}")
