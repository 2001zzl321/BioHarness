# 单细胞 RNA 最小闭环

每次读取一条样本记录和一份计数矩阵，从输入检查运行到中文审查报告。默认配置针对人类 PBMC 示例。换组织时，修改阈值及 marker 面板，并独立复核标签。

## 运行公开示例

使用 Python 3.12，在解压后的目录执行以下命令。切换到 analysis/scrna_mvp 目录。仓库提供 MEX 示例和对应清单。

```text
python -m pip install -r requirements.txt
python run.py --samples samples.csv --out demo_run
```

打开 `demo_run/report.html`。每次执行使用新目录。`audit.json` 保存状态、版本、配置与计数文件校验值。`qc_cells.tsv` 记录输入细胞的过滤情况。`cells.tsv`、`clusters.tsv` 和 `marker_evidence.tsv` 保存标签与依据。`annotated.h5ad` 的 `X` 为归一化后对数表达，`layers['counts']` 保留通过 QC 的原始计数。`ranked_markers.tsv` 是对现有簇的描述性差异标记。

输入支持 10x Gene Expression H5，或携带原始整数计数的 H5AD。H5AD 有 `counts` 层时优先使用它。样本表需要 `sample_id` 和 `counts_path`，路径以样本表所在目录为准。`reference` 和 `source` 随结果保存。细胞 ID 必须唯一。重名基因需要唯一的 `gene_ids` 来区分。默认使用两个计算线程，可通过 `SCRNA_THREADS` 调整。

报告中的 `Unknown` 表示候选标记证据不足、候选之间接近或簇太小。报告可标记 `WARN` 并照常交付这些细胞。退出码为 `0` 时基础流程完成，`2` 表示输入或分析阻断，`3` 表示已交付 RNA 结果且所请求的 GRN 阶段需要处理。单样本示例用于流程验收。正式分析需要对质量阈值、双细胞、标签及生物学结论复核。

## 可选的 RNA 调控网络试跑

安装 `requirements-grn.txt` 后，将三项 Aerts Lab 的人类 hg38 资源保存到同一目录。给 `run.py` 同时传入 `--tf-list`、`--ranking-db` 和 `--motif-annotations`，每项后面跟对应路径。默认单进程，按检出率和方差选择至多 200 个靶基因及 32 个 TF，用真实的 GRNBoost2、cisTarget 和 AUCell 验证计算链。报告记录基因范围、参考校验值及证据状态。网络限于候选调控关系。

pySCENIC 固定使用上游提交 `06bafba412792f6efa5a552a23bb221cc3bdea1b`。源码归档安装的版本字段可能显示为 `0+unknown`，实际来源见依赖文件。

- TF 清单 `allTFs_hg38.txt`。 [官方 TF 清单](https://resources.aertslab.org/cistarget/tf_lists/allTFs_hg38.txt)
- 基因级排序 `hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather`，约 297 MiB。 [官方排序库](https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/refseq_r80/mc_v10_clust/gene_based/)
- v10 motif 注释 `motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl`，约 94 MiB。 [官方 motif 注释](https://resources.aertslab.org/cistarget/motif2tf/)

```text
python -m pip install -r requirements-grn.txt
python run.py --samples samples.csv --out demo_network --tf-list refs/allTFs_hg38.txt --ranking-db refs/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather --motif-annotations refs/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl
```

## 迁移到 Dot 或服务器

拷贝本目录到目标环境，用同样两条命令建立依赖和运行。路径保持相对。首次安装依赖需要能访问软件包源。当环境由 PBS 调度时，将 `python run.py ...` 作为作业的计算命令，并按样本规模配置线程和内存。若使用 Dot 云电脑，需要将示例包放到 Dot 可访问的文件位置。

## 示例数据及参数来源

示例为健康供者 10x PBMC3k 的 GRCh38.p14 重新比对过滤矩阵，来自 Songqi Duan，Zenodo 记录 14884845，CC BY 4.0。本仓库的示例转换为 gzip 压缩的 MEX 三件套。默认阈值和粗粒度 marker 参考 PBMC3k 教程，并按本项目的流程验收范围配置。 [Zenodo 数据和许可](https://zenodo.org/records/14884845) · [Seurat PBMC3k 教程](https://satijalab.org/seurat/articles/pbmc3k_tutorial)
