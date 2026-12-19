"""SQLite persistence for BioHarness task, upload and checkpoint records."""

from contextlib import contextmanager
import json
import sqlite3


def document(value):
    return json.dumps(value, ensure_ascii=False, allow_nan=False, sort_keys=True)


class Store:
    def __init__(self, root):
        self.path = root / "bioharness.sqlite3"
        with self.connection() as conn:
            conn.executescript("""
                PRAGMA journal_mode=WAL;
                CREATE TABLE IF NOT EXISTS runs (
                    id TEXT PRIMARY KEY,
                    updated_at TEXT NOT NULL,
                    body TEXT NOT NULL
                );
                CREATE TABLE IF NOT EXISTS uploads (
                    id TEXT PRIMARY KEY,
                    body TEXT NOT NULL
                );
                CREATE TABLE IF NOT EXISTS versions (
                    run_id TEXT NOT NULL REFERENCES runs(id),
                    id INTEGER NOT NULL,
                    body TEXT NOT NULL,
                    snapshot TEXT NOT NULL,
                    PRIMARY KEY (run_id,id)
                );
                CREATE TABLE IF NOT EXISTS pending_deletions (
                    id TEXT PRIMARY KEY,
                    body TEXT NOT NULL
                );
            """)

    @contextmanager
    def connection(self, *, write=False):
        conn = sqlite3.connect(self.path, timeout=15)
        conn.execute("PRAGMA foreign_keys=ON")
        try:
            with conn:
                conn.execute("BEGIN IMMEDIATE" if write else "BEGIN")
                yield conn
        finally:
            conn.close()

    @staticmethod
    def run(conn, run_id):
        row = conn.execute("SELECT body FROM runs WHERE id=?", (run_id,)).fetchone()
        if row is None:
            raise KeyError("任务不存在。")
        return json.loads(row[0])

    @staticmethod
    def save_run(conn, run):
        conn.execute(
            "INSERT INTO runs (id,updated_at,body) VALUES (?,?,?) "
            "ON CONFLICT(id) DO UPDATE SET updated_at=excluded.updated_at,body=excluded.body",
            (run["id"], run["updated_at"], document(run)),
        )

    @staticmethod
    def upload(conn, file_id):
        row = conn.execute("SELECT body FROM uploads WHERE id=?", (file_id,)).fetchone()
        if row is None:
            raise KeyError("上传文件不存在。")
        return json.loads(row[0])

    @staticmethod
    def add_upload(conn, upload):
        conn.execute("INSERT INTO uploads (id,body) VALUES (?,?)", (upload["id"], document(upload)))

    @staticmethod
    def checkpoint(conn, run_id, metadata, snapshot):
        conn.execute("INSERT INTO versions (run_id,id,body,snapshot) VALUES (?,?,?,?)",
                     (run_id, metadata["id"], document(metadata), document(snapshot)))

    @staticmethod
    def versions(conn, run_id):
        rows = conn.execute("SELECT body FROM versions WHERE run_id=? ORDER BY id", (run_id,))
        return [json.loads(row[0]) for row in rows]

    @staticmethod
    def snapshot(conn, run_id, version):
        if type(version) is not int or version < 1:
            raise ValueError("请选择有效的归档版本编号。")
        row = conn.execute("SELECT snapshot FROM versions WHERE run_id=? AND id=?", (run_id, version)).fetchone()
        if row is None:
            raise KeyError("归档版本不存在。")
        return json.loads(row[0])

    @staticmethod
    def deletion(conn, run_id):
        row = conn.execute("SELECT body FROM pending_deletions WHERE id=?", (run_id,)).fetchone()
        return json.loads(row[0]) if row else None

    @staticmethod
    def pending_deletions(conn):
        return [row[0] for row in conn.execute("SELECT id FROM pending_deletions")]

    @staticmethod
    def unshared_uploads(conn, run_id, candidates):
        other_users = conn.execute("""
            SELECT DISTINCT json_extract(file.value, '$.id')
            FROM (
                SELECT body FROM runs WHERE id != ?
                UNION ALL
                SELECT snapshot FROM versions WHERE run_id != ?
            ) AS other, json_each(other.body, '$.files') AS file
        """, (run_id, run_id))
        return sorted(candidates.difference(row[0] for row in other_users))

    @staticmethod
    def remove_run(conn, run_id, deletions):
        conn.execute("INSERT INTO pending_deletions (id,body) VALUES (?,?)", (run_id, document(deletions)))
        conn.execute("PRAGMA secure_delete=ON")
        conn.execute("DELETE FROM versions WHERE run_id=?", (run_id,))
        conn.execute("DELETE FROM runs WHERE id=?", (run_id,))
        conn.executemany("DELETE FROM uploads WHERE id=?", ((item,) for item in deletions["uploads"]))

    @staticmethod
    def finish_deletion(conn, run_id):
        conn.execute("PRAGMA secure_delete=ON")
        conn.execute("DELETE FROM pending_deletions WHERE id=?", (run_id,))
