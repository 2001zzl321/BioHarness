---
name: rna-evidence-review
description: 使用本地 RNA 审计和固定公开规则核对计算结果与候选结论，供人工决定批准归档或修订重跑。
version: 1.0.0
---

# RNA 结果复核

从通过验证的运行收据读取实际输入细胞数、保留细胞数、基因数、簇数、未定标签数和采用参数。核对边界、聚类和 marker 相关结论时，引用 `backend.skills.evidence_catalog()` 中固定的证据编号和来源。预检通过和参数预览通过分别代表格式核验与方案一致性。实际分析阶段必须提供 `actual_analysis=true` 的本地收据。

外部模型只可读取经界面授权的聚合复核证据和公开规则。用户上传矩阵、细胞条形码、样本名、原始计数、绝对路径及本地工作日志留在本机。以固定审查规则生成具体意见，注明缺少的数据。只有人工批准可开启正式归档。

单次 Leiden 图分群的可信度需结合样本构成、marker 的支持与冲突，以及重复分析或独立验证。PBMC 示例的 QC 值适合作为本试点起点。对其他组织先复核基因检出、文库深度和线粒体比例分布。

- [Luecken 与 Theis，单细胞 RNA 分析最佳实践](https://doi.org/10.15252/msb.20188746)
- [Scanpy PBMC 3k 示例](https://scanpy-tutorials.readthedocs.io/en/latest/pbmc3k.html)
- [Leiden 原始论文](https://doi.org/10.1038/s41598-019-41695-z)
