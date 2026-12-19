"""Render a local RNA workflow run as a standalone HTML report."""

from html import escape
import json
from pathlib import Path
from urllib.parse import quote


_CSS = """
:root {
  color-scheme: light;
  --ink: #192d36;
  --muted: #4e6470;
  --line: #dce5e8;
  --link: #156b61;
  font: 16px/1.55 "Microsoft YaHei UI", "PingFang SC", system-ui, sans-serif;
}
* { box-sizing: border-box; }
body { margin: 0; color: var(--ink); background: #f3f7f7; }
main { width: min(1056px, calc(100% - 2rem)); margin: 2rem auto 4rem; }
header, section, details {
  margin: 0 0 1rem;
  padding: clamp(1rem, 3vw, 1.6rem);
  border: 1px solid var(--line);
  border-radius: 0.7rem;
  background: white;
}
header { border-top: 4px solid var(--link); }
.header-line { display: flex; flex-wrap: wrap; gap: 0.65rem 1rem; align-items: center; }
h1, h2 { line-height: 1.3; }
h1 { margin: 0; font-size: clamp(1.5rem, 5vw, 2.1rem); }
h2 { margin: 0 0 0.8rem; font-size: 1.2rem; }
p { margin: 0.6rem 0 0; }
a { color: var(--link); text-underline-offset: 0.18em; }
a:focus-visible, summary:focus-visible { outline: 2px solid var(--link); outline-offset: 3px; }
.status { display: inline-block; font-size: 0.83rem; font-weight: 700; border-radius: 999px;
  padding: 0.22em 0.7em; white-space: nowrap; color: #40545d; background: #edf1f2; }
.pass { color: #0f5844; background: #dbf1e7; }
.warn { color: #70480a; background: #fff0c8; }
.block { color: #8d2f35; background: #fce2e3; }
.metrics { display: grid; grid-template-columns: repeat(auto-fit, minmax(9rem, 1fr)); gap: 0.75rem; margin: 1rem 0 0; }
.metrics div { padding: 0.75rem; background: #f3f7f7; border-radius: 0.45rem; }
dt { color: var(--muted); font-size: 0.875rem; }
dd { margin: 0.12rem 0 0; overflow-wrap: anywhere; }
.metrics dd { font-size: 1.25rem; font-weight: 680; }
.metadata { display: grid; grid-template-columns: repeat(auto-fit, minmax(12rem, 1fr)); gap: 0.75rem 1rem; margin: 0.75rem 0 0; }
.table-region { overflow-x: auto; }
table { width: 100%; border-collapse: collapse; text-align: left; }
th, td { padding: 0.58rem 0.65rem; border-bottom: 1px solid var(--line); text-align: left; vertical-align: top; overflow-wrap: anywhere; }
thead th { color: var(--muted); background: #f3f7f7; }
tbody tr:last-child > * { border-bottom: none; }
figcaption { margin-top: 0.5rem; color: var(--muted); }
figure { margin: 0; }
img { display: block; max-width: 100%; max-height: 560px; height: auto; object-fit: contain; }
ul { margin: 0; padding-inline-start: 1.3rem; }
li { margin: 0.32rem 0; }
summary { font-weight: 680; cursor: pointer; }
pre { margin: 0.35rem 0 0; padding: 0.6rem; border-radius: 0.35rem; background: #f3f7f7; white-space: pre-wrap; overflow-wrap: anywhere; }
@media (max-width: 460px) {
  main { width: calc(100% - 1rem); margin-top: 0.5rem; }
  .metrics { grid-template-columns: 1fr 1fr; }
  th, td { padding-inline: 0.4rem; }
}
"""

_STATES = {
    "PASS": ("通过", "pass"),
    "WARN": ("需复核", "warn"),
    "BLOCK": ("已阻断", "block"),
    "FAIL": ("失败", "block"),
    "ERROR": ("失败", "block"),
    "SKIP": ("未执行", ""),
    "SKIPPED": ("未执行", ""),
    "NOT_RUN": ("未执行", ""),
}

_FILES = {
    "qc_cells.tsv": "全部输入细胞的质控判定",
    "sample_qc.tsv": "逐样本质控表",
    "feature_alignment.tsv": "共同基因核对表",
    "sample_umap.png": "按样本着色的 UMAP",
    "cells.tsv": "细胞注释与质量指标",
    "clusters.tsv": "聚类汇总",
    "marker_evidence.tsv": "注释支持证据",
    "ranked_markers.tsv": "各簇差异标记基因",
    "annotated.h5ad": "注释后的 AnnData 对象",
    "audit.json": "完整审查记录（JSON）",
}


def _display(value) -> str:
    if value is None or value == "":
        return "—"
    if isinstance(value, (list, tuple)):
        return "、".join(_display(item) for item in value) or "—"
    if isinstance(value, dict):
        return json.dumps(value, ensure_ascii=False, sort_keys=True)
    return str(value)


def _text(value) -> str:
    return escape(_display(value))


def _badge(status) -> str:
    state = str(status or "").upper()
    label, style = _STATES.get(state, (state or "无状态", ""))
    return f'<span class="status {style}">{escape(label)}</span>'


def _fact(label: str, value) -> str:
    return f"<div><dt>{label}</dt><dd>{_text(value)}</dd></div>"


def _section(title: str, content: str) -> str:
    return f"<section><h2>{title}</h2>{content}</section>"


def _table(title: str, columns: tuple[str, ...], rows: list[str]) -> str:
    if not rows:
        return ""
    headings = "".join(f'<th scope="col">{name}</th>' for name in columns)
    region = (
        f'<div class="table-region" tabindex="0" role="region" aria-label="{title}">'
        f'<table aria-label="{title}"><thead><tr>{headings}</tr></thead>'
        f'<tbody>{"".join(rows)}</tbody></table></div>'
    )
    return _section(title, region)


def _file_link(relative: str, label: str) -> str:
    return f'<li><a href="{quote(relative)}">{escape(label)}</a></li>'


def _artifacts(out: Path) -> str:
    links = [
        _file_link(name, label)
        for name, label in _FILES.items()
        if name == "audit.json" or (out / name).is_file()
    ]
    grn = out / "grn"
    if grn.is_dir():
        for path in sorted(grn.iterdir()):
            if path.is_file() and not path.name.startswith("."):
                links.append(_file_link(f"grn/{path.name}", f"网络产物 · {path.name}"))
    return _section("结果文件", f'<ul>{"".join(links)}</ul>')


def _methods(audit: dict) -> str:
    metadata = []
    duration = audit.get("elapsed_seconds")
    peak = audit.get("peak_rss_mb")
    if isinstance(duration, (float, int)):
        metadata.append(_fact("运行时间", f"{duration:.1f} 秒"))
    if isinstance(peak, (float, int)):
        metadata.append(_fact("进程峰值内存", f"{peak:.1f} MiB"))
    result = f'<dl class="metadata">{"".join(metadata)}</dl>' if metadata else ""
    for label, value in (
        ("计数文件 SHA-256", audit.get("counts_sha256")),
        ("软件版本", audit.get("versions")),
        ("运行参数", audit.get("params")),
    ):
        if value:
            rendered = _text(value)
            if isinstance(value, dict):
                rendered = escape(json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True))
            result += f"<p>{label}</p><pre>{rendered}</pre>"
    return f"<details><summary>方法与运行记录</summary>{result}</details>" if result else ""


def _sample_qc(audit: dict) -> str:
    rows = []
    columns = ("dataset_id", "sample_id", "donor_id", "n_cells_input", "n_cells_qc_pass", "n_cells_kept")
    for sample in audit.get("sample_qc") or []:
        if not isinstance(sample, dict):
            continue
        cells = "".join(f"<td>{_text(sample.get(key))}</td>" for key in columns)
        has_mito = sample.get("mt_metrics_available")
        mito = "可用" if has_mito is True else ("缺失" if has_mito is False else "—")
        rows.append(f"<tr>{cells}<td>{mito}</td></tr>")
    return _table("逐样本质控", ("数据集", "样本", "供者", "输入细胞", "通过本样本 QC", "进入联合分析", "线粒体指标"), rows)


def _feature_alignment(audit: dict) -> str:
    alignment = audit.get("feature_alignment")
    if not isinstance(alignment, dict) or not alignment:
        return ""
    facts = "".join(
        _fact(label, alignment[key])
        for label, key in (("输入基因 ID 并集", "n_genes_union_input"), ("共同基因 ID", "n_genes_common_input"),
                           ("共同 ID 中的基因名冲突", "n_genes_symbol_conflict_common"), ("保留基因", "n_genes_retained"))
        if alignment.get(key) is not None
    )
    integration = audit.get("integration")
    method = ""
    if alignment.get("method") == "exact_common_gene_ids":
        method += "<p>按确切基因 ID 取交集，然后在联合矩阵中筛选共同基因。</p>"
    if isinstance(integration, dict) and integration.get("method") == "uncorrected_joint_pca":
        method += "<p>使用联合 PCA 和 Leiden。批次校正状态为未应用。</p>"
    return _section("基因对齐与联合分析", f'{method}<dl class="metadata">{facts}</dl>')


def write_report(out: Path, audit: dict) -> None:
    """Write the report next to artifacts from the same run."""
    metrics = (
        ("样本数", "n_samples"),
        ("输入细胞", "n_cells_input"),
        ("保留细胞", "n_cells_kept"),
        ("保留基因", "n_genes_kept"),
        ("细胞簇", "n_clusters"),
        ("未定型细胞", "n_unknown"),
    )
    metrics_html = "".join(
        _fact(label, audit[key])
        for label, key in metrics
        if audit.get(key) is not None
    )
    metadata = "".join(
        _fact(label, audit[key])
        for label, key in (("运行编号", "run_id"), ("样本", "sample_id"), ("数据来源", "source"))
        if audit.get(key)
    )
    metadata_html = f'<dl class="metadata">{metadata}</dl>' if metadata else ""
    metrics_html = f'<dl class="metrics">{metrics_html}</dl>' if metrics_html else ""
    summary = (
        '<header><div class="header-line"><h1>单细胞 RNA 分析报告</h1>'
        f'{_badge(audit.get("status"))}</div>'
        f'{metadata_html}{metrics_html}</header>'
    )

    checks = [
        f'<tr><th scope="row">{_text(check.get("stage"))}</th>'
        f'<td>{_badge(check.get("status"))}</td><td>{_text(check.get("detail"))}</td></tr>'
        for check in audit.get("checks") or []
    ]
    check_table = _table("流程审查", ("阶段", "结论", "依据"), checks)
    cluster_rows = [
        f'<tr><th scope="row">{_text(cluster.get("cluster"))}</th>'
        f'<td>{_text(cluster.get("cell_type"))}</td><td>{_text(cluster.get("n_cells"))}</td>'
        f'<td>{_text(cluster.get("markers"))}</td></tr>'
        for cluster in audit.get("cluster_labels") or []
    ]
    cluster_table = _table("聚类注释", ("簇", "细胞类型", "细胞数", "标记基因"), cluster_rows)
    umap = ""
    if (out / "umap.png").is_file():
        umap = _section(
            "UMAP",
            '<figure><img src="umap.png" alt="细胞在 UMAP 空间中的二维分布">'
            '<figcaption><a href="umap.png">查看原图</a></figcaption></figure>',
        )
    network = audit.get("network")
    network_html = ""
    if isinstance(network, dict) and network:
        network_html = _section(
            "基因调控网络",
            f'{_badge(network.get("status"))}<p>{_text(network.get("detail"))}</p>',
        )
    page = (
        '<!doctype html>\n<html lang="zh-CN"><head><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width, initial-scale=1">'
        f'<title>单细胞 RNA 分析报告</title><style>{_CSS}</style></head>'
        f'<body><main>{summary}{check_table}{_sample_qc(audit)}{_feature_alignment(audit)}{umap}{cluster_table}{network_html}'
        f'{_artifacts(out)}{_methods(audit)}</main></body></html>\n'
    )
    (out / "report.html").write_text(page, encoding="utf-8")
