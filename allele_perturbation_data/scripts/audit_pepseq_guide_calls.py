"""PEP-seq guide-call consistency audit over ALL cells (streams the dense obsm['guide_counts']).

For every cell with exactly one Cell Ranger guide call (obs.n_guides == 1):
  * mapped column  = alias rule (obs '_gN' -> guide_var '-k', N = k+1), see standardize/convert_pepseq.py
  * umi_match      = guide_counts[cell, mapped column] == obs.guide_n_umis   (direct test of the alias map)
  * argmax_agrees  = argmax of the cell's guide UMIs is the called guide
  * called_frac    = called guide UMIs / all guide UMIs in the cell
Per guide: background presence (cells with >=1 UMI of that guide), total UMIs, and for disagreeing cells
the most frequent argmax guide.
Outputs: audits/PEPseq_guide_call_audit.csv (per guide), audits/PEPseq_guide_call_audit.json
Usage: python -I scripts/audit_pepseq_guide_calls.py <DATA_ROOT> [--step 20000]
"""
import argparse, json, re, sys
from pathlib import Path
import h5py, numpy as np, pandas as pd
from anndata.io import read_elem

ap = argparse.ArgumentParser(); ap.add_argument("root", type=Path); ap.add_argument("--step", type=int, default=20000)
a = ap.parse_args(); root = a.root
H5 = root / "raw/PEPseq/GSE349414_PEPseq_HEK293T_PE7_singlecell_all_cells_raw_counts.h5ad"
NAME = r"^(?P<cls>[A-Za-z_]+?)_(?P<chrom>chr[0-9XYM]+)_(?P<pos>\d+)_(?P<ref>[ACGT]+)_(?P<alt>[ACGT]+)_(?P<gene>.+?)"
f = h5py.File(H5, "r")
gv = read_elem(f["uns/guide_var"]).index.astype(str).to_numpy()
gp = pd.Series(gv).str.extract(NAME + r"(?:-(?P<dup>\d+))?$")
gp["key"] = gp.chrom + ":" + gp.pos + ":" + gp.ref + ">" + gp.alt + "#" + (gp.dup.fillna(0).astype(int) + 1).astype(str)
cats = np.array([x.decode() for x in f["obs/guide_call/categories"][:]])
codes = f["obs/guide_call/codes"][:]
ucats = np.array([x.decode() for x in f["obs/guide_n_umis/categories"][:]]); ucodes = f["obs/guide_n_umis/codes"][:]
ng = read_elem(f["obs/n_guides"])
op = pd.Series(cats).str.extract(NAME + r"_g(?P<g>\d+)$")
key = op.chrom + ":" + op.pos + ":" + op.ref + ">" + op.alt + "#" + op.g
k2g = dict(zip(gp.key, range(len(gv))))
code2g = key.map(k2g).fillna(-1).astype(int).to_numpy()          # -1 for multi-guide categories
code2u = np.array([int(u) if "|" not in u else -1 for u in ucats])
n = len(codes); G = len(gv)
single = (ng == 1) & (codes >= 0)
called_all = np.where(single, code2g[np.maximum(codes, 0)], -1)
called_umi_all = np.where(single, code2u[np.maximum(ucodes, 0)], -1)

presence = np.zeros(G, np.int64); tot_umi = np.zeros(G, np.int64)
seen = np.zeros(G, np.int64); match = np.zeros(G, np.int64); agree = np.zeros(G, np.int64)
frac_sum = np.zeros(G); dis_pairs = []
cal_umi = {g: [] for g in range(G)}
GC = f["obsm/guide_counts"]
for s in range(0, n, a.step):
    e = min(s + a.step, n)
    D = GC[s:e]
    presence += (D > 0).sum(0); tot_umi += D.sum(0).astype(np.int64)
    sm = single[s:e]
    if sm.any():
        rows = np.where(sm)[0]; cg = called_all[s:e][sm]; cu = called_umi_all[s:e][sm]
        val = D[rows, cg]; am = D[rows].argmax(1); tot = D[rows].sum(1)
        np.add.at(seen, cg, 1); np.add.at(match, cg[val == cu], 1); np.add.at(agree, cg[am == cg], 1)
        np.add.at(frac_sum, cg, np.where(tot > 0, val / np.maximum(tot, 1), 0))
        d = am != cg
        dis_pairs.append(np.stack([cg[d], am[d], val[d].astype(np.int64), D[rows[d], am[d]].astype(np.int64)], 1))
        for g_, v_ in zip(cg, val): cal_umi[g_].append(v_)
    if (s // a.step) % 10 == 0: print(f"rows {e}/{n}", flush=True)
f.close()
dp = pd.DataFrame(np.concatenate(dis_pairs), columns=["called", "argmax", "called_umi", "argmax_umi"])
top = dp.groupby("called").argmax.agg(lambda s: s.value_counts().index[0]) if len(dp) else pd.Series(dtype=int)
topfrac = dp.groupby("called").argmax.agg(lambda s: s.value_counts(normalize=True).iloc[0]) if len(dp) else pd.Series(dtype=float)
med_dis = dp.groupby("called")[["called_umi", "argmax_umi"]].median()
t = pd.DataFrame({"guide_var_name": gv, "design_class": gp.cls, "single_guide_cells": seen,
                  "umi_matches_obs_call": match, "umi_match_frac": np.where(seen > 0, match / np.maximum(seen, 1), np.nan),
                  "argmax_agrees": agree, "argmax_agreement_frac": np.where(seen > 0, agree / np.maximum(seen, 1), np.nan),
                  "mean_called_umi_fraction": np.where(seen > 0, frac_sum / np.maximum(seen, 1), np.nan),
                  "median_called_umi": [float(np.median(cal_umi[g])) if cal_umi[g] else np.nan for g in range(G)],
                  "cells_with_any_umi": presence, "total_umi_all_cells": tot_umi,
                  "background_presence_frac_all_cells": presence / n})
t["top_disagreeing_argmax_guide"] = [gv[top[g]] if g in top.index else None for g in range(G)]
t["top_disagreeing_argmax_share"] = [float(topfrac[g]) if g in topfrac.index else np.nan for g in range(G)]
t["median_called_umi_when_disagree"] = med_dis.called_umi.reindex(range(G)).values
t["median_argmax_umi_when_disagree"] = med_dis.argmax_umi.reindex(range(G)).values
out = root / "audits"; t.to_csv(out / "PEPseq_guide_call_audit.csv", index=False)
flag = t[(t.single_guide_cells >= 20) & (t.argmax_agreement_frac < 0.5)].sort_values("argmax_agreement_frac")
argmax_hubs = dp.argmax.value_counts().head(10)
summ = {"cells": int(n), "single_guide_cells": int(single.sum()),
        "umi_match_overall": float(match.sum() / seen.sum()), "argmax_agreement_overall": float(agree.sum() / seen.sum()),
        "guides_with_umi_match_lt_0.99": int(((t.umi_match_frac < 0.99) & (t.single_guide_cells > 0)).sum()),
        "guides_flagged_argmax_lt_0.5_ge20cells": flag.guide_var_name.tolist(),
        "flagged_detail": flag[["guide_var_name", "single_guide_cells", "umi_match_frac", "argmax_agreement_frac",
                                "median_called_umi", "top_disagreeing_argmax_guide", "top_disagreeing_argmax_share",
                                "median_called_umi_when_disagree", "median_argmax_umi_when_disagree"]].to_dict("records"),
        "most_common_argmax_guides_in_disagreements": {gv[k]: int(v) for k, v in argmax_hubs.items()},
        "background_presence_of_those_guides": {gv[k]: float(t.background_presence_frac_all_cells[k]) for k in argmax_hubs.index}}
(out / "PEPseq_guide_call_audit.json").write_text(json.dumps(summ, indent=2, default=float))
print(json.dumps({k: v for k, v in summ.items() if k != "flagged_detail"}, indent=1, default=float))
print(flag.to_string())
