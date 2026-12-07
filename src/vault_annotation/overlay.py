"""
Service-owned SQLite store. The vault stacks are read-only, so everything this service produces or
must survive a restart lives here:

  results        method, hash -> annotation record (stack-shaped JSON) from the batch that made it
  pending        the pending stack: proteins waiting for a batch
  batches        one launched job on the workers (celery task id, status)
  batch_items    hashes of a batch
  requests       one /run call (the job_id a client polls)
  request_items  per hash of a request: annotated | joined | queued | rejected (+ reason)
"""

from __future__ import annotations

import json
import sqlite3
import threading
import time
from collections.abc import Iterable
from pathlib import Path

SCHEMA = """
CREATE TABLE IF NOT EXISTS results (
    method TEXT, hash TEXT, record TEXT, batch_id TEXT, created REAL,
    PRIMARY KEY (method, hash));
CREATE TABLE IF NOT EXISTS pending (
    method TEXT, hash TEXT, sequence TEXT, enqueued REAL,
    PRIMARY KEY (method, hash));
CREATE TABLE IF NOT EXISTS batches (
    batch_id TEXT PRIMARY KEY, method TEXT, name TEXT, status TEXT, task_id TEXT,
    n_proteins INTEGER, created REAL, finished REAL, error TEXT, reason TEXT);
CREATE TABLE IF NOT EXISTS batch_items (
    batch_id TEXT, hash TEXT, sequence TEXT, PRIMARY KEY (batch_id, hash));
CREATE INDEX IF NOT EXISTS batch_items_hash ON batch_items (hash);
CREATE TABLE IF NOT EXISTS requests (
    job_id TEXT PRIMARY KEY, method TEXT, created REAL, counts TEXT);
CREATE TABLE IF NOT EXISTS request_items (
    job_id TEXT, hash TEXT, state TEXT, reason TEXT, PRIMARY KEY (job_id, hash));
"""


class Overlay:
    def __init__(self, path: Path | str):
        if str(path) != ":memory:":
            Path(path).parent.mkdir(parents=True, exist_ok=True)
        self._db = sqlite3.connect(str(path), check_same_thread=False, isolation_level=None)
        self._db.execute("PRAGMA journal_mode=WAL")
        self._db.execute("PRAGMA synchronous=NORMAL")
        self._db.executescript(SCHEMA)
        self._lock = threading.Lock()

    def _q(self, sql: str, args: Iterable = ()) -> list[tuple]:
        with self._lock:
            return self._db.execute(sql, tuple(args)).fetchall()

    def _many(self, sql: str, rows: Iterable[tuple]) -> None:
        with self._lock:
            self._db.execute("BEGIN")
            try:
                self._db.executemany(sql, rows)
                self._db.execute("COMMIT")
            except BaseException:
                self._db.execute("ROLLBACK")
                raise

    def _chunks(self, hashes: list[str], n: int = 900):
        for i in range(0, len(hashes), n):
            yield hashes[i:i + n]

    # -- results ---------------------------------------------------------------------------
    def put_results(self, method: str, batch_id: str, records: dict[str, dict]) -> None:
        now = time.time()
        self._many("INSERT OR REPLACE INTO results VALUES (?,?,?,?,?)",
                   ((method, h, json.dumps(r), batch_id, now) for h, r in records.items()))

    def present(self, method: str, hashes: list[str]) -> set[str]:
        out: set[str] = set()
        for c in self._chunks(hashes):
            out.update(r[0] for r in self._q(
                f"SELECT hash FROM results WHERE method=? AND hash IN ({','.join('?' * len(c))})", [method, *c]))
        return out

    def get_results(self, method: str, hashes: list[str]) -> dict[str, dict]:
        out = {}
        for c in self._chunks(hashes):
            for h, rec, b, t in self._q(
                    "SELECT hash, record, batch_id, created FROM results WHERE method=? "
                    f"AND hash IN ({','.join('?' * len(c))})", [method, *c]):
                out[h] = {"record": json.loads(rec), "batch_id": b, "created": t}
        return out

    # -- pending stack ---------------------------------------------------------------------
    def push_pending(self, method: str, proteins: dict[str, str], enqueued: float) -> None:
        self._many("INSERT OR IGNORE INTO pending VALUES (?,?,?,?)",
                   ((method, h, s, enqueued) for h, s in proteins.items()))

    def load_pending(self, method: str) -> list[tuple[str, str, float]]:
        return self._q("SELECT hash, sequence, enqueued FROM pending WHERE method=? ORDER BY enqueued, rowid",
                       [method])

    # -- batches ---------------------------------------------------------------------------
    def create_batch(self, batch_id: str, method: str, name: str, proteins: dict[str, str], reason: str) -> None:
        with self._lock:
            self._db.execute("BEGIN")
            try:
                self._db.execute("INSERT INTO batches VALUES (?,?,?,?,?,?,?,?,?,?)",
                                 (batch_id, method, name, "submitting", None, len(proteins), time.time(),
                                  None, None, reason))
                self._db.executemany("INSERT INTO batch_items VALUES (?,?,?)",
                                     ((batch_id, h, s) for h, s in proteins.items()))
                self._db.executemany("DELETE FROM pending WHERE method=? AND hash=?",
                                     ((method, h) for h in proteins))
                self._db.execute("COMMIT")
            except BaseException:
                self._db.execute("ROLLBACK")
                raise

    def update_batch(self, batch_id: str, **fields) -> None:
        cols = ", ".join(f"{k}=?" for k in fields)
        self._q(f"UPDATE batches SET {cols} WHERE batch_id=?", [*fields.values(), batch_id])

    def batch(self, batch_id: str) -> dict | None:
        rows = self._q("SELECT batch_id, method, name, status, task_id, n_proteins, created, finished, error, "
                       "reason FROM batches WHERE batch_id=?", [batch_id])
        if not rows:
            return None
        keys = ["batch_id", "method", "name", "status", "task_id", "n_proteins", "created", "finished",
                "error", "reason"]
        return dict(zip(keys, rows[0]))

    def open_batches(self, method: str) -> list[dict]:
        ids = self._q("SELECT batch_id FROM batches WHERE method=? AND status IN ('submitting','running')",
                      [method])
        return [self.batch(i) for (i,) in ids]

    def batch_proteins(self, batch_id: str) -> dict[str, str]:
        return dict(self._q("SELECT hash, sequence FROM batch_items WHERE batch_id=?", [batch_id]))

    # -- requests --------------------------------------------------------------------------
    def create_request(self, job_id: str, method: str, items: dict[str, tuple[str, str | None]],
                       counts: dict[str, int]) -> None:
        with self._lock:
            self._db.execute("BEGIN")
            try:
                self._db.execute("INSERT INTO requests VALUES (?,?,?,?)",
                                 (job_id, method, time.time(), json.dumps(counts)))
                self._db.executemany("INSERT OR REPLACE INTO request_items VALUES (?,?,?,?)",
                                     ((job_id, h, st, why) for h, (st, why) in items.items()))
                self._db.execute("COMMIT")
            except BaseException:
                self._db.execute("ROLLBACK")
                raise

    def request(self, job_id: str) -> dict | None:
        rows = self._q("SELECT method, created, counts FROM requests WHERE job_id=?", [job_id])
        if not rows:
            return None
        method, created, counts = rows[0]
        return {"job_id": job_id, "method": method, "created": created, "counts": json.loads(counts)}

    def request_progress(self, job_id: str, method: str) -> list[tuple]:
        """
        Per hash of the request that needed a run (joined/queued):
        (hash, has_result, latest batch id, latest batch status, latest batch error, still pending)
        """
        return self._q(
            """
            SELECT ri.hash,
                   EXISTS (SELECT 1 FROM results r WHERE r.method=? AND r.hash=ri.hash),
                   b.batch_id, b.status, b.error,
                   EXISTS (SELECT 1 FROM pending p WHERE p.method=? AND p.hash=ri.hash)
            FROM request_items ri
            LEFT JOIN batches b ON b.batch_id = (
                SELECT bi.batch_id FROM batch_items bi JOIN batches bb ON bb.batch_id = bi.batch_id
                WHERE bi.hash = ri.hash AND bb.method = ? ORDER BY bb.created DESC LIMIT 1)
            WHERE ri.job_id=? AND ri.state IN ('joined','queued')
            """, [method, method, method, job_id])

    def request_rejected(self, job_id: str) -> list[tuple[str, str]]:
        return self._q("SELECT hash, reason FROM request_items WHERE job_id=? AND state='rejected'", [job_id])
