"""Build and query a local index of the pinned CellMarker 3.0 human snapshot."""

import argparse
from collections import Counter
from contextlib import closing
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import re
import sqlite3
from tempfile import TemporaryDirectory
from zipfile import ZipFile


SOURCE = {
    "name": "CellMarker 3.0",
    "version": "Static Version v1.0.0 / Zenodo record v2",
    "species": "Human",
    "archive": "human_cell_marker.zip",
    "member": "human_cell_marker.txt",
    "sha256": "22fa294165d7cda92d8ffb32c826acd74fa4656e568963aa3e1db3f94672c9fe",
    "md5": "2209984d99c1f11caf62bbade198c80d",
    "record_url": "https://zenodo.org/records/22808257",
    "download_url": "https://zenodo.org/records/22808257/files/human_cell_marker.zip?download=1",
    "dataset_doi": "10.5281/zenodo.22808257",
    "method_doi": "10.1093/nar/gkag1040",
    "license": "CC BY 4.0",
}
_EVIDENCE_TYPES = {
    "Experiment": "experiment",
    "Single-cell sequencing": "single_cell",
    "Method": "computational",
    "Review": "review",
    "Company": "company",
}
_EVIDENCE_FILTERS = {
    "curated": ("experiment", "single_cell"),
    **{category: (category,) for category in _EVIDENCE_TYPES.values()},
    "other": ("other",),
    "all": (),
}
_CONTEXT = (
    "tissue_class", "tissue_type", "uberon_id", "disease_category", "disease", "cell_name_class",
    "cell_name", "cellontology_id", "technology_seq", "marker_source", "pmid", "title", "journal",
    "year", "series_id", "method_details",
)
_COLUMNS = frozenset(("species", "symbol", "marker", "gene_id", *_CONTEXT))
_CASE_INSENSITIVE = {"tissue_class", "tissue_type", "disease", "cell_name_class", "cell_name"}
_SCHEMA_VERSION = 1
_APP_ID = 0x434D3348
_MAX_RESULTS = 96
_MAX_GENES = 32
_GENE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.:+/\-]{0,63}\Z")
_UNSPECIFIED = ('', 'undefined', 'unknown', 'n/a', 'not applicable')


def bundled_index_path():
    """Return the portable app's read-only reference location."""
    return Path(__file__).resolve().parent.parent / "data" / "cellmarker" / "cellmarker3_human_v1.sqlite3"


def available_index(imported=None, bundled=None):
    """Resolve an intact imported or bundled index without copying it into user data."""
    candidates = ((imported, "imported"), (bundled if bundled is not None else bundled_index_path(), "bundled"))
    for path, origin in candidates:
        if path is not None:
            try:
                return Path(path), origin, index_info(path)
            except (OSError, ValueError, sqlite3.DatabaseError):
                continue
    return None, None, None


def _check_archive(path):
    sha = hashlib.sha256()
    md5 = hashlib.md5(usedforsecurity=False)
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            sha.update(block)
            md5.update(block)
    if sha.hexdigest() != SOURCE["sha256"] or md5.hexdigest() != SOURCE["md5"]:
        raise ValueError("ZIP 与固定 CellMarker 3.0 Human 官方快照的校验值不一致。")


def _set_up(conn):
    conn.execute(f"PRAGMA application_id={_APP_ID}")
    conn.execute(f"PRAGMA user_version={_SCHEMA_VERSION}")
    conn.execute("PRAGMA journal_mode=OFF")
    conn.execute("PRAGMA synchronous=OFF")
    cols = [f"{name} TEXT NOT NULL" + (" COLLATE NOCASE" if name in _CASE_INSENSITIVE else "") for name in _CONTEXT]
    conn.execute(f"CREATE TABLE context(id INTEGER PRIMARY KEY, evidence_type TEXT NOT NULL, {', '.join(cols)})")
    conn.execute("CREATE TABLE marker(line INTEGER PRIMARY KEY, context_id INTEGER NOT NULL, "
                 "gene TEXT NOT NULL COLLATE NOCASE, marker TEXT NOT NULL COLLATE NOCASE, gene_id TEXT NOT NULL)")
    conn.execute("CREATE TABLE metadata(key TEXT PRIMARY KEY, value TEXT NOT NULL)")


def _populate(conn, archive):
    context_ids = {}
    pending = []
    rows_scanned = skipped_empty_marker = 0
    counts = Counter()
    contexts = f"INSERT INTO context VALUES ({','.join('?' for _ in range(len(_CONTEXT) + 2))})"
    markers = "INSERT INTO marker VALUES (?,?,?,?,?)"
    with ZipFile(archive) as zipped, zipped.open(SOURCE["member"]) as raw, io.TextIOWrapper(raw, encoding="utf-8-sig", newline="") as text:
        reader = csv.reader(text, delimiter="\t")
        columns = next(reader, [])
        if len(columns) != len(set(columns)) or _COLUMNS - set(columns):
            raise ValueError("CellMarker 官方文本列结构与当前索引版本不一致。")
        species_idx, symbol_idx, marker_idx, gene_id_idx = (columns.index(k) for k in ("species", "symbol", "marker", "gene_id"))
        indexes = tuple(columns.index(name) for name in _CONTEXT)
        marker_source_idx = columns.index("marker_source")
        for row in reader:
            if len(row) != len(columns) or row[species_idx] != SOURCE["species"]:
                raise ValueError(f"CellMarker 官方文本第 {reader.line_num} 行结构或物种与预期不一致。")
            rows_scanned += 1
            gene = row[symbol_idx].strip()
            marker = row[marker_idx].strip() or gene
            if not marker:
                skipped_empty_marker += 1
                continue
            key = tuple(row[i].strip() for i in indexes)
            category = _EVIDENCE_TYPES.get(row[marker_source_idx].strip(), "other")
            ctx_id = context_ids.get(key)
            if ctx_id is None:
                ctx_id = len(context_ids) + 1
                context_ids[key] = ctx_id
                conn.execute(contexts, (ctx_id, category, *key))
            pending.append((reader.line_num, ctx_id, gene, marker, row[gene_id_idx].strip()))
            counts[category] += 1
            if len(pending) >= 10_000:
                conn.executemany(markers, pending)
                pending.clear()
    conn.executemany(markers, pending)
    if not counts.get("experiment") or not counts.get("single_cell"):
        raise ValueError("官方数据中未读取到预期的实验与单细胞证据。")
    conn.executescript("""
        CREATE INDEX marker_by_context_gene ON marker(context_id, gene);
        CREATE INDEX context_by_type ON context(tissue_type, evidence_type);
        CREATE INDEX context_by_class ON context(tissue_class, evidence_type);
        ANALYZE;
    """)
    return {"source_records": rows_scanned, "indexed_records": sum(counts.values()),
            "skipped_empty_marker": skipped_empty_marker, "indexed_contexts": len(context_ids),
            "counts_by_evidence": dict(sorted(counts.items()))}


def _open_index(index):
    path = Path(index).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError("未找到 CellMarker 本地索引。请使用核验后的官方 ZIP 建立索引。")
    conn = sqlite3.connect(path.as_uri() + "?mode=ro", uri=True)
    conn.execute("PRAGMA trusted_schema=OFF")
    return conn


def _read_meta(conn):
    app_id = conn.execute("PRAGMA application_id").fetchone()[0]
    schema = conn.execute("PRAGMA user_version").fetchone()[0]
    if (app_id, schema) != (_APP_ID, _SCHEMA_VERSION):
        raise ValueError("CellMarker 本地索引版本不兼容。请按当前版本重建。")
    row = conn.execute("SELECT value FROM metadata WHERE key='build'").fetchone()
    if not row:
        raise ValueError("CellMarker 本地索引未完成。")
    meta = json.loads(row[0])
    if not isinstance(meta, dict) or meta.get("reference") != SOURCE or not meta.get("indexed_records"):
        raise ValueError("CellMarker 本地索引来源与固定的官方快照不一致。")
    return meta


def index_info(index):
    """Verify the cache format and pinned-source metadata, then return build statistics."""
    with closing(_open_index(index)) as conn:
        meta = _read_meta(conn)
    return {"status": "PASS", **meta}


def tissue_choices(index):
    """Return the original exact tissue names for the local selector."""
    with closing(_open_index(index)) as conn:
        _read_meta(conn)
        rows = conn.execute("SELECT DISTINCT tissue_type FROM context ORDER BY tissue_type")
        return tuple(row[0] for row in rows if row[0].casefold() not in _UNSPECIFIED)


def disease_choices(index, tissue):
    """Return the original disease labels observed in one exact human tissue."""
    tissue = _query_text(tissue, "组织")
    with closing(_open_index(index)) as conn:
        _read_meta(conn)
        rows = conn.execute("SELECT DISTINCT disease FROM context WHERE tissue_type=? ORDER BY disease", (tissue,))
        return tuple(row[0] for row in rows if row[0].casefold() not in _UNSPECIFIED)


def resolve_context(index, tissue, disease=None):
    """Resolve only labels present in the installed official index."""
    tissue = _query_text(tissue, "组织")
    disease = _query_text(disease, "疾病", optional=True)
    tissue = next((name for name in tissue_choices(index) if name.casefold() == tissue.casefold()), None)
    if not tissue:
        raise ValueError("请选择列表中的确切人体组织。例如外周血选择 Peripheral blood，胰腺选择 Pancreas。")
    if disease:
        requested = "Pancreatic ductal adenocarcinoma" if disease.casefold() == "pdac" else disease
        disease = next((name for name in disease_choices(index, tissue) if name.casefold() == requested.casefold()), None)
        if not disease:
            raise ValueError("请选择该组织列表中的确切疾病名称，或留空以查阅所有背景。")
    return tissue, disease


def build_index(archive, index):
    """Verify and stream the official Human ZIP into a fresh SQLite file."""
    archive = Path(archive).expanduser().resolve()
    index = Path(index).expanduser().resolve()
    _check_archive(archive)
    if index.exists():
        return index_info(index)
    index.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="cellmarker-index-", dir=index.parent) as staging:
        staged_index = Path(staging) / "cellmarker.sqlite3"
        with closing(sqlite3.connect(staged_index)) as conn:
            _set_up(conn)
            meta = {"reference": SOURCE, "schema_version": _SCHEMA_VERSION, **_populate(conn, archive)}
            conn.execute("INSERT INTO metadata VALUES ('build', ?)", (json.dumps(meta, sort_keys=True),))
            conn.commit()
            if conn.execute("PRAGMA quick_check").fetchone() != ("ok",):
                raise ValueError("CellMarker 本地索引完整性核验失败。")
        try:
            os.link(staged_index, index)
        except FileExistsError:
            # A concurrent build may have already published the same pinned cache.
            return index_info(index)
    return index_info(index)


def _query_text(value, field, optional=False):
    if optional and value is None:
        return None
    if not isinstance(value, str) or not value.strip() or len(value) > 160:
        raise ValueError(f"{field} 需要长度不超过 160 字符的明确名称。")
    if any(ord(character) < 32 or ord(character) == 127 for character in value):
        raise ValueError(f"{field} 不能包含控制字符。")
    return value.strip()


def _query_genes(genes):
    if genes is None:
        return ()
    if isinstance(genes, str):
        genes = (genes,)
    if not isinstance(genes, (list, tuple)) or len(genes) > _MAX_GENES:
        raise ValueError(f"至多提供 {_MAX_GENES} 个明确的基因符号或原始 marker。")
    if any(not isinstance(gene, str) or not _GENE.fullmatch(gene.strip()) for gene in genes):
        raise ValueError("基因查询需要有效的基因符号或原始 marker。")
    return tuple(dict.fromkeys(gene.strip().upper() for gene in genes))


def _numeric_id(value):
    match = re.fullmatch(r"([0-9]{1,12})(?:\.0+)?", value)
    return match[1] if match and int(match[1]) else None


def _record(row):
    item = dict(row)
    item["evidence_id"] = f"CM3H-L{item.pop('line'):07d}"
    item["gene"] = item["gene"] or item["marker"]
    item["gene_id"] = _numeric_id(item["gene_id"])
    item["pmid"] = _numeric_id(item["pmid"])
    item["year"] = _numeric_id(item["year"])
    item["species"] = SOURCE["species"]
    item["publication_url"] = f"https://pubmed.ncbi.nlm.nih.gov/{item['pmid']}/" if item["pmid"] else None
    item["dataset_url"] = (f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={item['series_id']}"
                           if re.fullmatch(r"GSE[0-9]+", item["series_id"]) else None)
    return item


def _find(conn, conditions, params, genes, limit):
    filters = " AND ".join(conditions)
    select = "SELECT m.line, m.gene, m.marker, m.gene_id, c.evidence_type, " + ", ".join(f"c.{n}" for n in _CONTEXT)
    base = select + f" FROM context c JOIN marker m ON m.context_id=c.id WHERE {filters}"
    ordering = (" ORDER BY CASE c.evidence_type WHEN 'experiment' THEN 0 WHEN 'single_cell' THEN 1 "
                "WHEN 'computational' THEN 2 ELSE 3 END, m.line LIMIT ?")
    if not genes:
        return list(conn.execute(base + ordering, (*params, limit + 1)))
    stmt = base + " AND (m.gene=? OR m.marker=?)" + ordering
    entries = [list(conn.execute(stmt, (*params, gene, gene, limit + 1))) for gene in genes]
    seen = set()
    found = []
    for rank in range(max(map(len, entries), default=0)):
        for results in entries:
            if rank < len(results) and results[rank]["line"] not in seen:
                row = results[rank]
                seen.add(row["line"])
                found.append(row)
                if len(found) > limit:
                    return found
    return found


def lookup(index, tissue, *, species="Human", cell_type=None, genes=None, disease=None, evidence="curated",
           limit=24, tissue_scope="type"):
    """Search exact reference labels and bounded gene lists by tissue type or tissue class."""
    species = _query_text(species, "物种")
    if species.casefold() != "human":
        raise ValueError("当前固定的 CellMarker 快照只覆盖 Human。")
    tissue = _query_text(tissue, "组织")
    cell_type = _query_text(cell_type, "细胞类型", optional=True)
    disease = _query_text(disease, "疾病", optional=True)
    genes = _query_genes(genes)
    if not isinstance(evidence, str) or evidence not in _EVIDENCE_FILTERS or tissue_scope not in ("type", "class"):
        raise ValueError("请选择有效的证据来源和组织匹配范围。")
    if type(limit) is not int or not 1 <= limit <= _MAX_RESULTS:
        raise ValueError(f"返回条数须介于 1 和 {_MAX_RESULTS} 之间。")
    conditions, params = ["c.tissue_type=?" if tissue_scope == "type" else "c.tissue_class=?"], [tissue]
    if cell_type:
        conditions.append("(c.cell_name_class=? OR c.cell_name=?)")
        params.extend((cell_type, cell_type))
    if disease:
        conditions.append("c.disease=?")
        params.append("Pancreatic ductal adenocarcinoma" if disease.casefold() == "pdac" else disease)
    allowed = _EVIDENCE_FILTERS[evidence]
    if allowed:
        conditions.append(f"c.evidence_type IN ({','.join('?' for _ in allowed)})")
        params.extend(allowed)
    with closing(_open_index(index)) as conn:
        meta = _read_meta(conn)
        conn.row_factory = sqlite3.Row
        rows = _find(conn, conditions, params, genes, limit)
    return {
        "status": "PASS" if rows else "WARN",
        "reference": meta["reference"],
        "query": {"species": "Human", "tissue": tissue, "tissue_scope": tissue_scope, "cell_type": cell_type,
                  "genes": list(genes), "disease": disease, "evidence": evidence, "limit": limit},
        "records": [_record(r) for r in rows[:limit]],
        "has_more": len(rows) > limit,
        "interpretation": ("Reference records describe published contexts and may repeat a study. "
                           "Evaluate observed marker expression, alternatives, and human review separately."),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--index", required=True, type=Path)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--build", action="store_true")
    action.add_argument("--info", action="store_true")
    action.add_argument("--tissue")
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--tissue-scope", choices=("type", "class"), default="type")
    parser.add_argument("--species", default="Human")
    parser.add_argument("--cell-type")
    parser.add_argument("--disease")
    parser.add_argument("--gene", action="append")
    parser.add_argument("--evidence", choices=_EVIDENCE_FILTERS, default="curated")
    parser.add_argument("--limit", type=int, default=24)
    args = parser.parse_args()
    try:
        if args.build:
            if args.archive is None:
                raise ValueError("建立本地索引需指定官方 ZIP。")
            payload = build_index(args.archive, args.index)
        elif args.info:
            payload = index_info(args.index)
        else:
            payload = lookup(args.index, args.tissue, species=args.species, tissue_scope=args.tissue_scope,
                             cell_type=args.cell_type, genes=args.gene, disease=args.disease,
                             evidence=args.evidence, limit=args.limit)
    except (OSError, ValueError, sqlite3.DatabaseError) as exc:
        print(json.dumps({"status": "BLOCK", "detail": str(exc)}, ensure_ascii=False))
        return 2
    print(json.dumps(payload, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
