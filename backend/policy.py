"""Local, reviewed feedback rules with immutable policy revisions."""

from contextlib import closing
from datetime import datetime, timezone
import json
import sqlite3
from uuid import uuid4


RULES = {
    'input': ('输入与样本', '先核对输入格式、样本范围和文件摘要，遇到缺项时记录需要补齐的证据。'),
    'parameters': ('参数与出处', '展示每个生效参数的来源、适用人群及数据特征。提出修改时附敏感性对照。'),
    'quality': ('质量检查', '先列出程序失败项与不确定项。只用实测记录说明覆盖和风险。'),
    'annotation': ('细胞注释', '逐簇对照支持与冲突 marker、参考组织及供者分布，保留证据不足的标签。'),
    'reproducibility': ('复现与版本', '任何关键变更先记录原因和受影响阶段，归档有效参数、相关版本及复现结果。'),
    'other': ('其他问题', '把尚未解决的问题归入复核清单，并在同一阶段核对已有证据。'),
}
KEYWORDS = {
    'input': ('输入', '文件', '样本', 'barcode', 'h5', '上传'),
    'parameters': ('参数', '阈值', '深度', 'mt', 'resolution', '论文', '来源'),
    'quality': ('质量', '质控', 'qc', '覆盖', '报错'),
    'annotation': ('注释', 'marker', '细胞类型', '亚型', '恶性'),
    'reproducibility': ('复现', '版本', '重跑', '历史', '回放'),
}


def classify(text):
    lowered = text.casefold()
    scores = {name: sum(term in lowered for term in terms) for name, terms in KEYWORDS.items()}
    selected = max(scores, key=scores.get)
    return selected if scores[selected] else 'other'


def utc_now():
    return datetime.now(timezone.utc).isoformat(timespec='seconds')


class ReviewPolicy:
    def __init__(self, root):
        root.mkdir(parents=True, exist_ok=True)
        self.path = root / 'policies.sqlite3'
        self.runs_path = root / 'bioharness.sqlite3'
        with self.connect() as db:
            db.executescript('''
                CREATE TABLE IF NOT EXISTS feedback (
                    id TEXT PRIMARY KEY, run_id TEXT, text TEXT NOT NULL, category TEXT NOT NULL,
                    status TEXT NOT NULL DEFAULT 'pending', created_at TEXT NOT NULL, policy_version INTEGER
                );
                CREATE TABLE IF NOT EXISTS policy_versions (
                    version INTEGER PRIMARY KEY AUTOINCREMENT, rules TEXT NOT NULL,
                    reason TEXT NOT NULL, created_at TEXT NOT NULL, parent_version INTEGER
                );
            ''')
            db.execute('INSERT OR IGNORE INTO policy_versions VALUES (1, ?, ?, ?, NULL)',
                       ('{}', '初始化本地审查规则', utc_now()))

    def connect(self):
        db = sqlite3.connect(self.path, timeout=12)
        db.row_factory = sqlite3.Row
        return db

    @staticmethod
    def _row_policy(row):
        return {**dict(row), 'rules': json.loads(row['rules'])}

    def snapshot(self):
        with self.connect() as db:
            return self._row_policy(db.execute('SELECT * FROM policy_versions ORDER BY version DESC LIMIT 1').fetchone())

    def list(self):
        with self.connect() as db:
            items = []
            for row in db.execute('SELECT * FROM feedback ORDER BY created_at DESC, id DESC LIMIT 250'):
                name, guide = RULES[row['category']]
                items.append({**dict(row), 'category_label': name, 'proposal': guide})
            versions = [self._row_policy(row) for row in db.execute(
                'SELECT * FROM policy_versions ORDER BY version DESC LIMIT 50')]
        return {'items': items, 'policy': {**versions[0], 'versions': versions},
                'categories': {key: values[0] for key, values in RULES.items()}}

    def add(self, text, run_id=None, category=None):
        text = text.strip()
        category = category or classify(text)
        if not text or len(text) > 3000 or category not in RULES:
            raise ValueError('请输入 1–3000 字反馈，并选择有效分类。')
        row = (uuid4().hex, run_id, text, category, utc_now())
        statement = 'INSERT INTO feedback (id,run_id,text,category,created_at) VALUES (?,?,?,?,?)'
        if run_id is None:
            with closing(self.connect()) as db, db:
                db.execute(statement, row)
        else:
            # Hold the run write reservation until its feedback insert commits so
            # a concurrent deletion can remove all linked records exactly once.
            with closing(sqlite3.connect(self.runs_path, timeout=12)) as runs, runs:
                runs.execute('BEGIN IMMEDIATE')
                if not runs.execute('SELECT 1 FROM runs WHERE id=?', (run_id,)).fetchone():
                    raise KeyError('任务不存在。')
                with closing(self.connect()) as db, db:
                    db.execute(statement, row)
        return self.list()

    @staticmethod
    def purge_run(root, run_id):
        path = root / 'policies.sqlite3'
        if path.is_file():
            with closing(sqlite3.connect(path, timeout=12)) as db, db:
                db.execute('PRAGMA secure_delete=ON')
                db.execute('DELETE FROM feedback WHERE run_id=?', (run_id,))

    def approve(self, issue_id, note=''):
        with self.connect() as db:
            db.execute('BEGIN IMMEDIATE')
            issue = db.execute('SELECT * FROM feedback WHERE id=?', (issue_id,)).fetchone()
            if issue is None:
                raise KeyError(issue_id)
            if issue['status'] != 'pending':
                raise ValueError('这条反馈已有审查记录。')
            active = self._row_policy(db.execute('SELECT * FROM policy_versions ORDER BY version DESC LIMIT 1').fetchone())
            rules = {**active['rules'], issue['category']: RULES[issue['category']][1]}
            if rules == active['rules']:
                version = active['version']
            else:
                cursor = db.execute('INSERT INTO policy_versions (rules,reason,created_at,parent_version) VALUES (?,?,?,?)',
                                    (json.dumps(rules, ensure_ascii=False), note.strip() or '人工确认反馈建议', utc_now(),
                                     active['version']))
                version = cursor.lastrowid
            db.execute("UPDATE feedback SET status='approved', policy_version=? WHERE id=?", (version, issue_id))
        return self.list()

    def rollback(self, wanted):
        with self.connect() as db:
            db.execute('BEGIN IMMEDIATE')
            selected = db.execute('SELECT * FROM policy_versions WHERE version=?', (wanted,)).fetchone()
            if selected is None:
                raise KeyError(wanted)
            active = db.execute('SELECT version FROM policy_versions ORDER BY version DESC LIMIT 1').fetchone()['version']
            if wanted != active:
                db.execute('INSERT INTO policy_versions (rules,reason,created_at,parent_version) VALUES (?,?,?,?)',
                           (selected['rules'], f'人工恢复规则版本 {wanted}', utc_now(), active))
        return self.list()
