---
name: rna-intake-and-analysis
description: 核验一份人源单细胞 RNA 原始计数，生成可审阅参数预览，并使用已配置的本地 Cell Workbench 运行真实分析。
version: 1.0.0
---

# 单细胞 RNA 输入与计算

使用 `backend.skills` 中的 `verify_rna`、`plan_rna` 和 `run_rna`。单文库路径处理一份人源 Gene Expression 文库。多文库由 backend.rna_batch 逐份预检，随后按共同基因对齐，见 [联合聚类](../../docs/联合聚类.md)。输入为 10x 风格 H5，或分别登记的 `matrix`、`features` 和 `barcodes` 三个 MEX 文件。MEX 支持明文和 gzip。多模态容器、H5AD、任意 ZIP 和外部链接都不在本工作流范围内。没有参考组装字段时，请依据样本记录明确物种。

## 规则与证据

| 规则 | 所核验的范围 | 来源 |
| --- | --- | --- |
| `rna.input.format.v1` | 核对稀疏矩阵维度、索引、原始计数、细胞与特征标识、上传物理文件及 SHA-256 | [10x H5 格式](https://www.10xgenomics.com/support/software/cell-ranger/7.2/analysis/outputs/cr-outputs-h5-matrices)、[10x MEX 格式](https://www.10xgenomics.com/support/software/cell-ranger/8.0/analysis/cr-outputs-mex-matrices) |
| `rna.qc.pbmc_start.v1` | 检出基因数和线粒体比例的 PBMC 起始参数。正式分析前结合样本分布和组织背景 | [Scanpy PBMC 3k 示例](https://scanpy-tutorials.readthedocs.io/en/latest/pbmc3k.html)、[Luecken 与 Theis，2019](https://doi.org/10.15252/msb.20188746) |
| `rna.graph.leiden.v1` | 采用 Leiden 划分近邻图，结合 marker 和独立证据复核细胞身份 | [Traag 等，2019](https://doi.org/10.1038/s41598-019-41695-z) |

示例 QC 配置为 `min_genes=200`、`max_genes=2500`、`max_mt_pct=5.0`，这些数字来自 PBMC 示例流程。`resolution=0.55` 属于本试点配置。基因过滤阈值为每基因至少 3 个细胞，特征上限为 1,800 个高变基因，近邻数 15，PCA 分量上限 30，随机种子 17。参数预览绑定有序文件校验值和实际数值。`exploratory` 默认保留待定标签。仅在样本确为 PBMC 时显式选择 `pbmc` 参考 marker 配置。

## 实际执行

本地部署配置指定可信 `runner.py` 和兼容 Python 运行时。上传副本进入本机暂存目录，校验值必须与已预检数据一致。只有工作进程完成且产物、细胞数、簇计数及有效参数一致时，才标记 `actual_analysis=true`。报告、UMAP、审计、marker 表和可用的 H5AD 保存在本地运行目录。保留原预检、参数和执行收据便于追溯。

单文库试点尚未计算环境 RNA、双细胞或跨供者稳定性。UMAP 和 marker 初筛应结合后续复核解读。 [单细胞 RNA 分析最佳实践](https://doi.org/10.15252/msb.20188746)
