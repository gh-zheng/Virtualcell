"""Audit GoT-ChA (GSE203251) processed metadata: per-cell measured somatic genotypes + scATAC.

Inputs : raw/GoT_ChA/GSE203251_MetadataPatients.csv.gz, GSE203251_MetadataMultiplexing.csv.gz
Outputs: audits/GoT_ChA_*.csv, appended rows for the shared summary tables.
Run    : python -I scripts/audit_gotcha.py <DATA_ROOT>
"""
import sys, json
from pathlib import Path
import pandas as pd

root = Path(sys.argv[1] if len(sys.argv) > 1 else ".")
raw, out = root / "raw/GoT_ChA", root / "audits"
out.mkdir(exist_ok=True)

pt = pd.read_csv(raw / "GSE203251_MetadataPatients.csv.gz", low_memory=False)
mx = pd.read_csv(raw / "GSE203251_MetadataMultiplexing.csv.gz", low_memory=False)

# ---- 1. Cell-line mixing benchmark: genotype call vs known cell-line genotype ----
rows = []
for loc in ["JAK2", "NRAS", "TP53_1", "TP53_2", "TP53_3"]:
    for proto, d in mx.groupby("Protocol"):
        call, true = d[f"{loc}_genotype_call"], d[f"{loc}_true_genotype"]
        called = call.notna()
        # HET call on a homozygous-MUT line or MUT call on a HET line are both "mutant-detected";
        # strict = exact label match, mutant_presence = (MUT|HET) vs WT agreement
        strict = (call[called] == true[called]).mean()
        pres = ((call[called] != "WT") == (true[called] != "WT")).mean()
        rows.append(dict(locus=loc, protocol=proto, cells=len(d), cells_called=int(called.sum()),
                         call_rate=round(called.mean(), 4), strict_accuracy=round(strict, 4),
                         mutant_presence_accuracy=round(pres, 4)))
bench = pd.DataFrame(rows)
bench.to_csv(out / "GoT_ChA_genotyping_benchmark.csv", index=False)

# ---- 2. Patient samples: JAK2 V617F genotype coverage ----
pt["has_RNA_same_cell"] = pt["Method"].eq("dogma")  # DOGMA-seq = ATAC+RNA+protein; asap = ATAC+protein
g = pt.groupby(["Patient", "Diagnosis", "Treatment", "Method"]).agg(
    cells=("Whitelist", "size"),
    jak2_genotyped=("JAK2_Genotype", lambda s: (s != "Not_detected").sum()),
    jak2_MUT=("JAK2_Genotype", lambda s: (s == "MUT").sum()),
    jak2_HET=("JAK2_Genotype", lambda s: (s == "HET").sum()),
    jak2_WT=("JAK2_Genotype", lambda s: (s == "WT").sum()),
    merged_genotyped=("mergedGenotype", lambda s: (s != "Not_detected").sum()),
    median_nCount_ATAC=("nCount_ATAC", "median"),
).reset_index()
g["jak2_genotyping_rate"] = (g.jak2_genotyped / g.cells).round(4)
g.to_csv(out / "GoT_ChA_patient_genotype_coverage.csv", index=False)

ct = pd.crosstab(pt["ClusterAnnotated"], pt["mergedGenotype"])
ct.to_csv(out / "GoT_ChA_celltype_by_genotype.csv")

summary = dict(
    dataset="GoT_ChA", accession="GSE203251",
    patient_cells=len(pt), patients=pt["Patient"].str.extract(r"(Pt-\d+)")[0].nunique(),
    patient_samples=pt["Sample"].nunique(), methods=pt["Method"].value_counts().to_dict(),
    dogma_cells_with_RNA_modality=int(pt.has_RNA_same_cell.sum()),
    jak2_genotype_counts=pt["JAK2_Genotype"].value_counts().to_dict(),
    merged_genotype_counts=pt["mergedGenotype"].value_counts().to_dict(),
    jak2_genotyping_rate=round((pt.JAK2_Genotype != "Not_detected").mean(), 4),
    median_nCount_ATAC=float(pt.nCount_ATAC.median()),
    median_nFeature_Peaks=float(pt.nFeature_Peaks.median()),
    multiplex_cells=len(mx), multiplex_cell_lines=mx["cell_line"].value_counts().to_dict(),
)
(out / "GoT_ChA_summary.json").write_text(json.dumps(summary, indent=2, default=int))
print(bench.to_string(index=False)); print(json.dumps(summary, indent=1, default=int))
