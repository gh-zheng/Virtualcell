"""Post-hoc robustness summary for the Ursu audit (reads audits/Ursu_*_variant_response.csv).

Pseudobulk L2 distance shrinks with cell count, and the authors' processed set caps variants at
1,000 cells, so the half-split reproducibility (r of logFC in even vs odd 10x channels) is used as
the primary evidence of a real, variant-specific transcriptional effect. Synonymous ORFs give the null.
Run: python -I scripts/audit_ursu_posthoc.py <DATA_ROOT>
"""
import sys, json
from pathlib import Path
import pandas as pd

root = Path(sys.argv[1]); A = root / "audits"
summ = json.loads((A / "Ursu_summary.json").read_text())
for s in summ:
    gene = s["dataset"].split("_")[1]
    t = pd.read_csv(A / f"Ursu_{gene}_variant_response.csv"); v = t[t.variant_label != "WT"]
    syn, mis = v[v.label_class == "synonymous"], v[v.label_class == "missense_or_other"]
    thr = syn.half_split_logFC_r.quantile(0.95)
    s.update(
        processed_cells_capped_at_1000_per_variant=int((v.cells_qc >= 1000).sum()),
        spearman_L2_vs_cells=round(float(v[["logFC_L2_vs_WT", "cells_qc"]].corr("spearman").iloc[0, 1]), 3),
        syn_half_split_r_95pct=round(float(thr), 4),
        missense_half_split_r_above_syn95=int((mis.half_split_logFC_r > thr).sum()),
        missense_half_split_r_gt_0_3=int((mis.half_split_logFC_r > 0.3).sum()),
        top5_by_half_split_r=mis.nlargest(5, "half_split_logFC_r").variant_label.tolist(),
    )
(A / "Ursu_summary.json").write_text(json.dumps(summ, indent=2, default=int))
for s in summ:
    print(s["dataset"], {k: s[k] for k in ("missense_or_other_labels", "missense_half_split_r_above_syn95",
                                          "missense_half_split_r_gt_0_3", "syn_half_split_r_95pct", "top5_by_half_split_r")})
