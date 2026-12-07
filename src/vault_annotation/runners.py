"""
Runners send one batch of proteins to the annotation workers and turn the result into
stack-shaped records (hash -> record, every hash sent; a protein with no hit has an empty record).

CeleryRunner only names a celery task and queue: which machine runs it is decided by the workers that are
switched on for that queue, not by this service. Defaults are `<method>.<task>` on queue `<method>`
(overridable per method with VA_TASKS / VA_QUEUES). Argument shapes, alphabet and length limits follow
FuncFinder/scripts/submit_annotation_jobs.py, and results are parsed with the FuncFinder extract_* helpers,
so overlay rows match the stacks.

Two ways results come back, per method:
  run_dir  the worker writes <run_dir>/<job>/..., a folder this service can read (kofam, bakta, interproscan)
  fetch    the worker returns the output through celery: <module>.get_result, then <module>.delete
"""

from __future__ import annotations

import asyncio
import importlib
import json
import random
import re
import sys
import tempfile
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Protocol

from .config import Settings

KOFAM_DB = "2025-11-03"
INTERPRO_APPL = "Pfam,NCBIfam,HAMAP,PIRSF"
EXTENDED = re.compile("[ARNDCQEGHILKMFPOSUTWYVBZXJ]+")
STANDARD = re.compile("[ACDEFGHIKLMNPQRSTVWY]+")
STANDARD_X = re.compile("[ACDEFGHIKLMNPQRSTVWYX]+")


@dataclass
class MethodSpec:
    task: str
    queue: str
    accepts: re.Pattern
    max_length: int | None
    build: Callable[[int, str, dict[str, str]], dict[str, Any]]  # -> send_task args/kwargs
    run_dir: Path | None = None  # relative to settings.bioseed_dir
    fetch: dict | None = None  # results returned through celery (<module>.get_result / <module>.delete)
    threads: int | None = None
    extra: dict = field(default_factory=dict)


# copied from submit_annotation_jobs.METHODS (that module is a CLI with its own paths and locks)
SPECS: dict[str, MethodSpec] = {
    "kofam": MethodSpec(
        "kofam_scan.exec_annotation", "kofam_scan", EXTENDED, 100_000,
        lambda t, n, p: {"args": [t, n, KOFAM_DB, p, "mapper"]},
        run_dir=Path("kofam_scan/run")),
    "bakta": MethodSpec(
        "bakta.bakta_proteins", "bakta", EXTENDED, 100_000,
        lambda t, n, p: {"args": [t, n, p, False, False]},
        run_dir=Path("bakta/run/proteins")),
    "interproscan": MethodSpec(
        "interproscan.interproscan", "interproscan", STANDARD, 100_000,
        lambda t, n, p: {"args": [t, n, p, "TSV", INTERPRO_APPL]},
        run_dir=Path("interproscan/run")),
    "signalp6": MethodSpec(
        "signalp6.run", "signalp6", STANDARD_X, None,
        lambda t, n, p: {"kwargs": dict(threads=t, name=n, proteins=p, organism="other", mode="fast",
                                        batch_size=100)},
        fetch={"get_kwargs": {"result": "txt"}, "file": "prediction_results.txt"},
        threads=4),
    "tmbed": MethodSpec(
        "tmbed.run", "tmbed", STANDARD_X, 8_000,
        lambda t, n, p: {"kwargs": dict(threads=t, name=n, proteins=p, out_format="4", batch_size=4000,
                                        use_gpu=True)},
        fetch={"file": "output.pred"},
        threads=4),
}
RUNNABLE = set(SPECS)


def rejection(method: str, sequence: str) -> str | None:
    """Why the tool cannot take this sequence, or None."""
    spec = SPECS.get(method)
    if spec is None:
        return None
    if not sequence:
        return "empty sequence"
    if spec.max_length and len(sequence) > spec.max_length:
        return f"longer than {spec.max_length:,} residues"
    if not spec.accepts.fullmatch(sequence):
        return "characters the tool rejects"
    return None


class Runner(Protocol):
    def start(self, name: str, proteins: dict[str, str]) -> str: ...
    async def wait(self, task_id: str, name: str, proteins: dict[str, str]) -> dict[str, dict]: ...


# --------------------------------------------------------------------------------------------
class MockRunner:
    """Fake annotations after a delay; records which batches were sent (tests, local runs)."""

    def __init__(self, method: str, delay: float = 1.0):
        self.method = method
        self.delay = delay
        self.sent: list[dict[str, str]] = []

    def start(self, name: str, proteins: dict[str, str]) -> str:
        self.sent.append(dict(proteins))
        return f"mock-{name}"

    async def wait(self, task_id: str, name: str, proteins: dict[str, str]) -> dict[str, dict]:
        await asyncio.sleep(self.delay)
        rnd = random.Random(name)
        return {h: {"mock": True, "method": self.method, "length": len(s), "score": round(rnd.random(), 3),
                    "jobs": [name]} for h, s in proteins.items()}


# --------------------------------------------------------------------------------------------
_app = None


def celery_app(broker: str):
    global _app
    if _app is None:
        from celery import Celery
        _app = Celery("vault_annotation", broker=broker, backend=broker)
        # same timeouts as the submitter: a dropped redis connection otherwise blocks forever
        _app.conf.update(
            redis_socket_timeout=600, redis_socket_connect_timeout=30,
            broker_transport_options={"socket_timeout": 600, "socket_connect_timeout": 30,
                                      "visibility_timeout": 43200},
            result_backend_transport_options={"socket_timeout": 600, "socket_connect_timeout": 30})
    return _app


def funcfinder(module: str, scripts: Path):
    if str(scripts) not in sys.path:
        sys.path.insert(0, str(scripts))
    return importlib.import_module(module)


class CeleryRunner:
    def __init__(self, method: str, settings: Settings):
        self.method = method
        self.spec = SPECS[method]
        self.s = settings
        self.app = celery_app(settings.broker_url)
        self.task = settings.tasks.get(method, self.spec.task)
        self.queue = settings.queues.get(method, self.spec.queue)
        module = self.task.rsplit(".", 1)[0]
        self.get_task, self.delete_task = f"{module}.get_result", f"{module}.delete"
        self.run_dir = settings.bioseed_dir / self.spec.run_dir if self.spec.run_dir else None

    def start(self, name: str, proteins: dict[str, str]) -> str:
        threads = self.spec.threads or self.s.celery_threads
        r = self.app.send_task(self.task, queue=self.queue, **self.spec.build(threads, name, proteins))
        return r.id

    async def _state(self, task_id: str) -> tuple[str, Any]:
        r = self.app.AsyncResult(task_id)
        # poll the stored state (AsyncResult.get waits on pub/sub, which hung for hours on big results)
        state = await asyncio.to_thread(lambda: r.state)
        result = await asyncio.to_thread(lambda: r.result) if state in ("SUCCESS", "FAILURE") else None
        return state, result

    async def _wait_task(self, task_id: str, timeout: float | None = None) -> Any:
        deadline = time.time() + timeout if timeout else None
        while True:
            state, result = await self._state(task_id)
            if state == "SUCCESS":
                return result
            if state in ("FAILURE", "REVOKED"):
                raise RuntimeError(f"task {task_id}: {state} {result!r}")
            if deadline and time.time() > deadline:
                raise TimeoutError(f"task {task_id}: no result after {timeout} s")
            await asyncio.sleep(self.s.poll_interval_s)

    async def wait(self, task_id: str, name: str, proteins: dict[str, str]) -> dict[str, dict]:
        result = await self._wait_task(task_id)
        if isinstance(result, dict) and result.get("return_code", 0) != 0:
            raise RuntimeError(f"{name}: tool return_code {result.get('return_code')}")
        records = await asyncio.to_thread(getattr(self, f"_collect_{self.method}"), name, proteins)
        missing = set(proteins) - set(records)
        if missing:
            raise RuntimeError(f"{name}: {len(missing)} of {len(proteins)} proteins missing from the output")
        return {h: records[h] for h in proteins}

    # -- per-method parsing ------------------------------------------------------------------
    def _collect_kofam(self, name: str, proteins: dict[str, str]) -> dict[str, dict]:
        ek = funcfinder("extract_kofam", self.s.funcfinder_scripts)
        job = self.run_dir / name
        assigned = ek.read_assignments(job)
        hits, best, picked, n_blocks, n_ok = ek.scan_tabular(job, assigned)
        if n_blocks != n_ok:
            raise RuntimeError(f"{name}: tabular truncated ({n_ok}/{n_blocks} blocks ok)")
        out = {}
        for h in proteins:
            arr = sorted(hits.get(h, []), reverse=True)
            kos = assigned.get(h, set())
            rows = []
            for ko in sorted(kos):
                if (h, ko) in picked:
                    score, evalue, bias = picked[(h, ko)]
                    rows.append({"ko": ko, "score": score, "evalue": evalue, "bias": bias,
                                 "rank": 1 + sum(1 for x in arr if x > score)})
            out[h] = {"hash": h, "n_hits": len(arr), "best_ko": best[h][1] if arr else None,
                      "best_score": arr[0] if arr else None, "second_score": arr[1] if len(arr) > 1 else None,
                      "hits": sorted(rows, key=lambda r: r["rank"]), "jobs": [name]}
        return out

    def _collect_interproscan(self, name: str, proteins: dict[str, str]) -> dict[str, dict]:
        ei = funcfinder("extract_interproscan", self.s.funcfinder_scripts)
        cols = ei.read_tsv(self.run_dir / name / "output.tsv")
        hits: dict[str, list] = {h: [] for h in proteins}
        for r in zip(*(cols[c] for c in ei.TSV_COLUMNS)):
            r = dict(zip(ei.TSV_COLUMNS, r))
            if r["protein_id"] not in hits:
                continue
            ev = ei.dash(r["evalue"])
            hits[r["protein_id"]].append({
                "analysis": r["analysis"], "sig_accession": r["sig_accession"],
                "sig_description": ei.dash(r["sig_description"]), "start": int(r["start"]),
                "stop": int(r["stop"]), "evalue": None if ev is None else float(ev), "status": r["status"],
                "date": r["date"], "ipr_accession": ei.dash(r["ipr_accession"]),
                "ipr_description": ei.dash(r["ipr_description"]), "go_terms": ei.dash(r["go_terms"]),
                "pathways": ei.dash(r["pathways"])})
        return {h: {"hash": h, "n_hits": len(v), "hits": v, "jobs": [name]} for h, v in hits.items()}

    def _collect_bakta(self, name: str, proteins: dict[str, str]) -> dict[str, dict]:
        # raw Bakta feature per protein (the stack's flattened columns come from extract_bakta.py)
        res = json.loads((self.run_dir / name / "results/input.json").read_text())
        return {f["id"]: {**f, "hash": f["id"], "run": name} for f in res["features"] if f.get("id") in proteins}

    def _fetch_text(self, name: str) -> str:
        """get_result -> text, then delete the job on the worker (results are not kept there)."""
        fc = self.spec.fetch
        g = self.app.send_task(self.get_task, args=[name], kwargs=fc.get("get_kwargs", {}), queue=self.queue)
        deadline = time.time() + 3600
        while g.state not in ("SUCCESS", "FAILURE", "REVOKED"):
            if time.time() > deadline:
                raise TimeoutError(f"{name}: get_result timed out")
            time.sleep(2)
        if g.state != "SUCCESS":
            raise RuntimeError(f"{name}: get_result {g.state} {g.result!r}")
        text = g.result if isinstance(g.result, str) else json.dumps(g.result)
        g.forget()
        d = self.app.send_task(self.delete_task, args=[name], queue=self.queue)
        try:
            d.get(timeout=600)
        finally:
            d.forget()
        return text

    def _collect_memloc(self, name: str, reader: str) -> dict[str, dict]:
        ml = funcfinder("memloc", self.s.funcfinder_scripts)
        text = self._fetch_text(name)
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / self.spec.fetch["file"]
            p.write_text(text)
            df = ml.read_signalp([str(p)], keep_probs=True) if reader == "signalp" else ml.read_tmbed([str(p)])
        return {r["hash"]: {**r, "jobs": [name]} for r in df.to_dicts()}

    def _collect_signalp6(self, name: str, proteins: dict[str, str]) -> dict[str, dict]:
        return self._collect_memloc(name, "signalp")

    def _collect_tmbed(self, name: str, proteins: dict[str, str]) -> dict[str, dict]:
        return self._collect_memloc(name, "tmbed")


def make_runner(method: str, settings: Settings) -> Runner:
    if settings.runner == "mock":
        return MockRunner(method, settings.mock_delay_s)
    return CeleryRunner(method, settings)
