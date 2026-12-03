# TACC 全量重跑结果（代码 627fb5f）

- 运行时间：2026-12-02（UTC 03:39–06:02），Stampede3，allocation TG-BIO250244
- 代码：`627fb5f Close standardization review gaps before archiving`，TACC checkout 干净
- 输出：`$SCRATCH/Virtualcell/allele_perturbation_data/standardized/v1/`（14 个数据集）
- 报告：`$SCRATCH/std_v1_reports/reports/standardization_v1/`（已拷回本地本目录的 6 个 CSV/JSON）

## 1. 结论

**全部通过。** 9 个 Slurm 作业全部 `COMPLETED 0:0`。14 个数据集全部 `validated`、全量（subset=False）、0 错误，而且全部由 627fb5f 生成（上一轮遗留的 2f277e8 结果已被替换）。链接检查：14/14 数据集，缺失 0、失败 0、**断链 0**。

## 2. 作业

| 作业 | Job ID | 耗时 | 峰值内存 |
|---|---|---|---|
| 测试 | 3783282 | 3:48 | — |
| Ursu KRAS/TP53 | 3783283 | 14:02 | 2.4 GB |
| Perturb-multiome | 3783284 | 21:58 | 4.4 GB |
| PEP-seq | 3783285 | 36:22 | 7.1 GB |
| GATA1 / HbF / CD33 / mouse | 3783286 | 12:26 | 1.3 GB |
| Superb-seq ×3 | 3783287 | 12:28 | 0.9 GB |
| GSE288996 | 3783288 | 7:31 | 4.7 GB |
| GoT-ChA ×2 | 3783289 | 6:12 | 2.6 GB |
| 链接检查 | 3783290 | 2:00 | — |

## 3. 每个数据集的链接计数

Ref/Alt → intervention → assignment → cell → matrix

| 数据集 | 细胞 | 分配行 | intervention | 带等位基因 | Ref/Alt 变体 | RNA | ATAC | guide | 编辑位点 | 蛋白 | 断链 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| pepseq_gse349414 | 1,200,369 | 1,258,578 | 2,164 | 2,164 | 1,533 | 1,200,369 | — | 1,200,369 | — | — | 0 |
| gata1_be_gse215253 | 299,638 | 172,047 | 524 | 0 | 0 | 299,638 | — | 299,638 | — | — | 0 |
| hbf_be_gse215253 | 76,961 | 38,048 | 134 | 91 | 92 | 76,961 | — | 76,961 | — | — | 0 |
| ursu2022_tp53 | 162,314 | 183,206 | 99 | 0 | 0 | 162,314 | — | — | — | — | 0 |
| ursu2022_kras | 150,044 | 128,926 | 98 | 0 | 0 | 150,044 | — | — | — | — | 0 |
| perturb_multiome_gse274113 | 152,715 | 137,604 | 63 | 0 | 0 | 152,715 | 152,715 | 151,168 | — | — | 0 |
| gotcha_patients_gse203251 | 153,149 | 0 | 0 | 0 | 0 | 18,179 | 18,179（矩阵）+134,970（fragments） | — | — | 37,703 | 0 |
| gotcha_celllines_gse203251 | 16,797 | 0 | 0 | 0 | 0 | — | 16,797（仅 fragments） | — | — | — | 0 |
| crispr_multiome_gse288996 | 61,906 | 43,349 | 60 | 0 | 0 | 61,906 | 61,906 | — | — | — | 0 |
| superbseq_benchreps | 24,714 | 16,239 | 6 | 0 | 0 | 24,714 | — | — | 24,714 | — | 0 |
| superbseq_remod10k | 9,500 | 7,170 | 7 | 0 | 0 | 9,500 | — | — | 9,500 | — | 0 |
| superbseq_remod500 | 583 | 530 | 7 | 0 | 0 | 583 | — | — | 583 | — | 0 |
| cd33_gse215253 | 15,269 | 0 | 0 | 0 | 0 | 15,269 | — | — | — | 15,269 | 0 |
| mouse_transplant_gse215253 | 7,968 | 0 | 0 | 0 | 0 | 7,968 | — | — | — | 7,968 | 0 |

## 4. 这次修复在全量数据上的结果

- **GSE288996 作者 guide 分配：** 33,241 个 K562 细胞接上了作者的 calls，共 43,349 行。
  - assignment_state：single 11,928，multiple 12,817，none 8,496，unknown 28,665。unknown 是 iPSC 和没有 call 的细胞。
  - 有 14 个作者 call 的条形码不在 GEO 矩阵里，已排除并记录。
  - NTC 对照组可以解析。
- **GoT-ChA Pt-02 DOGMA：** 18,179 个细胞同时有 RNA 和 ATAC，矩阵是 36,601 基因 × 133,109 peak。
  - 其中 2,722 个条形码不在作者 metadata 里，标为 qc_pass=False。
  - 作者 metadata 里的 15,457 个 DOGMA 细胞，JAK2 全部是 Not_detected，所以**这个样本没有基因型→RNA 的链接**。
- **GoT-ChA fragments：** 33 个 fragments 文件全部带 sha256（patients 31 个，celllines 2 个）。本地测试时这个数是 0，TACC 上已补齐。
- **Perturb-multiome guide 矩阵：** 和源数据对比一致，共 187,495 个条形码。
  - 151,168 个对应到 ARC 细胞。
  - 36,327 个只有 guide，没有 RNA/ATAC，单独计数，不算断链。
  - 1,547 个 ARC 细胞没有 guide 条形码。
- **Superb-seq 证据标签：** 按每行区分。该 guide 的 on-target T7 UMI > 0 时为 `site_detected`，否则为 `unknown`。

  | 数据集 | site_detected | unknown |
  |---|---|---|
  | remod10k | 5,598 | 1,572 |
  | remod500 | 426 | 104 |
  | benchreps | 2,529 | 13,710 |

  no-guide 对照组现在只选 no-guide 细胞，3 个数据集各 3 组全部可以解析。
- **PEP-seq：** 1,533/1,533 个设计等位基因的 REF 碱基已在 GRCh38 上核实。共 2,164 个 pegRNA。
  - 分配行：single 728,069，multiple 207,615，none 264,685。
  - 530,509 行标为 ambiguous。
  - 对照组：488 组通过 intervention 解析，36 组通过细胞选择器解析。
- **HbF：** 82 个复合事件组件，0 断。

## 5. 已知限制（不影响通过，但会写进归档说明）

1. **GoT-ChA 两个观察性对照组无法按成员解析：** `WT_cells_within_patient` 和 `known_genotype_lines`。它们是按基因型定义的，没有 intervention，也没有简单的列选择器。L6 报为 unresolved，但不算断链。
2. **GATA1 的 guide→编辑对应表不在 GEO 上**，所以 524 个 intervention 都没有等位基因。需要论文补充材料才能补上。
3. **GSE288996 和 Perturb-multiome 的扰动方式（KO 还是 CRISPRi）在处理后的文件里没有写明**，标为 unknown。
4. **Superb-seq 有 2 个 GEO 源文件本身是截断的，已隔离：** remod10k 的 cellByT7Allele 和 remod500 的 t7cleaned。
5. **CD33 和 mouse_transplant 没有 guide**，只有 RNA 和 1 个抗体。
6. **Ursu KRAS/TP53 是 ORF 过表达**，不是内源编辑。

## 6. 数据量（TACC 上，未压缩）

| 内容 | 大小 |
|---|---|
| `standardized/v1`（14 个数据集） | **26 GB**（PEP-seq 12 GB，Perturb-multiome 5.8 GB，GATA1 3.1 GB，其余都在 1.4 GB 以下） |
| `raw/` | **123 GB**（PerturbMultiome 47，GoT_ChA 38，PEPseq 20，CAT_ATAC 14，Ursu 3.3，GATA1 2.1，Superbseq 0.4） |
| metadata + reports | < 1 MB |

`raw/` 大部分已经是 .gz，再压缩基本不会变小。`standardized/v1` 用 zstd 压缩后能小多少，要实际压过才知道。

`$SCRATCH` 会按 TACC 政策定期清理，建议尽快归档。

## 7. 决定（2026-12-03 更新）

- 压缩包**不含 raw**，采用 tar + zstd，内容：standardized/v1、报告、metadata、slurm 日志、代码和 SHA-256 清单（选项 A）。
- 本目录 5 个 md 报告已按本次结果更新，并已提交。
- 等 F 盘接上后下载，并在 F 盘上核对 SHA-256。
- 第 5 节的已知限制照原样写进归档说明。

以下是当时列出的待决定事项，留作记录：

1. **压缩包里要不要放 raw？**
   - A（推荐）：只放 standardized/v1 + 报告 + slurm 日志 + manifests/provenance + metadata/reference + SHA-256 清单，约 26 GB 以内。raw 都能按 manifest 从 GEO/GitHub 重新下载。
   - B：加上 raw，约 150 GB。下载到 F 盘要很久。
   - C：A 打一个包，raw 单独打一个包，分开下载。
2. **压缩格式：** `tar + zstd`（推荐，快）还是 `tar.gz`（Windows 自带工具更容易打开）？
3. **F 盘：** 接上之后告诉我。我先确认剩余空间，再用 scp 下载，然后在 F 盘上核对 SHA-256。
4. **本地报告要不要更新并提交？** 本目录下 5 个 md（VALIDATION_SUMMARY、LINK_VALIDATION_REPORT、TACC_EXECUTION_REPORT、FULL_STANDARDIZATION_REPORT、DATA_VOLUME_AND_STORAGE_PLAN）还是修复前的数字，CSV/JSON 已换成本次结果。我可以按本文件更新这 5 个 md，你确认后再 commit。
5. **第 5 节的已知限制能不能接受？** 尤其是 GoT-ChA 观察性对照组 unresolved 这一条，接受的话就照原样归档。
