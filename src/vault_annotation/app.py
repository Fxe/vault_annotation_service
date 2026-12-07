"""Vault Annotation Service: REST API over the annotation stacks, plus batched annotation runs."""

from __future__ import annotations

import asyncio
import logging
from contextlib import asynccontextmanager

from fastapi import FastAPI, HTTPException, Request
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse
from pydantic import BaseModel, Field, model_validator

from .config import Settings, get_settings
from .hashing import is_hash
from .overlay import Overlay
from .runners import RUNNABLE, make_runner
from .scheduler import MethodDisabled, ProteinInput, Scheduler, flush_loop
from .stacks import STACKS, IndexRequired, Vault

log = logging.getLogger("vault_annotation")
if not log.handlers:  # uvicorn configures only its own loggers
    _h = logging.StreamHandler()
    _h.setFormatter(logging.Formatter("%(asctime)s %(levelname)s %(name)s: %(message)s"))
    log.addHandler(_h)
    log.setLevel(logging.INFO)


# -- models ----------------------------------------------------------------------------------------
class ProteinIn(BaseModel):
    sequence: str | None = None
    hash: str | None = None

    @model_validator(mode="after")
    def one_of(self):
        if not self.sequence and not self.hash:
            raise ValueError("give a sequence or a hash")
        return self


class RunRequest(BaseModel):
    proteins: list[ProteinIn] = Field(min_length=1)


class RunOne(BaseModel):
    sequence: str | None = None


class RunResponse(BaseModel):
    job_id: str
    method: str
    counts: dict[str, int]
    launched_batches: list[str]


# -- app ---------------------------------------------------------------------------------------------
def create_app(settings: Settings | None = None) -> FastAPI:
    s = settings or get_settings()

    @asynccontextmanager
    async def lifespan(app: FastAPI):
        vault = Vault(s.aq_root, s.index_dir)
        overlay = Overlay(s.overlay_db)
        unknown = s.enabled - RUNNABLE
        if unknown:
            log.warning("VA_ENABLED_METHODS: %s cannot run (runnable: %s)", sorted(unknown), sorted(RUNNABLE))
        # every runnable method gets a scheduler, so batches sent before it was disabled are still collected
        schedulers = {m: Scheduler(m, vault, overlay, make_runner(m, s), s, enabled=m in s.enabled)
                      for m in sorted(RUNNABLE)}
        log.info("enabled methods: %s", sorted(m for m, x in schedulers.items() if x.enabled) or "none")
        for sch in schedulers.values():
            sch.restore()
        app.state.vault, app.state.overlay, app.state.schedulers = vault, overlay, schedulers
        flusher = asyncio.create_task(flush_loop(schedulers, s.flush_interval_s))
        yield
        flusher.cancel()
        for sch in schedulers.values():
            await sch.close()

    app = FastAPI(title="Vault Annotation Service", version="0.1.0", lifespan=lifespan,
                  description="Protein annotations from the vault annotation_quality stacks, keyed by "
                              "sha256 protein hash. Missing annotations are batched to the workers.")
    app.add_middleware(CORSMiddleware, allow_origins=[o.strip() for o in s.cors_origins.split(",")],
                       allow_methods=["*"], allow_headers=["*"])

    @app.exception_handler(MethodDisabled)
    async def _disabled(_: Request, e: MethodDisabled):
        return JSONResponse(status_code=503, content={"detail": str(e)})

    @app.exception_handler(IndexRequired)
    async def _index_required(_: Request, e: IndexRequired):
        return JSONResponse(status_code=503, content={"detail": str(e)})

    def _hash(h: str) -> str:
        if not is_hash(h):
            raise HTTPException(422, "protein_hash must be a 64-char lowercase sha256 hex digest")
        return h

    def _method(m: str) -> str:
        if m not in STACKS:
            raise HTTPException(404, f"unknown method {m!r}; one of {sorted(STACKS)}")
        return m

    def _scheduler(request: Request, m: str) -> Scheduler:
        _method(m)
        sch = request.app.state.schedulers.get(m)
        if sch is None:
            raise HTTPException(501, f"{m} is read-only here: no runner (runnable: {sorted(RUNNABLE)})")
        return sch

    @app.get("/health")
    async def health(request: Request):
        v: Vault = request.app.state.vault
        return {"status": "ok",
                "stacks": {m: r.info() for m, r in v.stacks.items()} | {"proteins": v.proteins.info()},
                "schedulers": {m: sch.info() for m, sch in request.app.state.schedulers.items()},
                "enabled_methods": sorted(m for m, x in request.app.state.schedulers.items() if x.enabled),
                "rule": {"batch_threshold": s.batch_threshold, "max_wait_s": s.max_wait_s,
                         "max_batch": s.max_batch, "runner": s.runner}}

    @app.get("/api/v1/proteins/{protein_hash}")
    async def get_protein(request: Request, protein_hash: str):
        h = _hash(protein_hash)
        rows = await asyncio.to_thread(request.app.state.vault.proteins.get, [h])
        if h not in rows:
            raise HTTPException(404, "protein not in the vault protein universe")
        return rows[h][0]

    async def _lookup(request: Request, method: str, h: str) -> dict:
        vault: Vault = request.app.state.vault
        rows = await asyncio.to_thread(vault.stacks[method].get, [h])
        if h in rows:
            recs = rows[h]
            return {"method": method, "hash": h, "status": "annotated", "source": "stack",
                    "record": recs if method == "psortb" else recs[0]}
        over = await asyncio.to_thread(request.app.state.overlay.get_results, method, [h])
        if h in over:
            return {"method": method, "hash": h, "status": "annotated", "source": "service",
                    "batch_id": over[h]["batch_id"], "record": over[h]["record"]}
        sch = request.app.state.schedulers.get(method)
        st, batch = sch.status_of(h) if sch else ("missing", None)
        return {"method": method, "hash": h, "status": st, "batch_id": batch}

    @app.get("/api/v1/proteins/{protein_hash}/annotations")
    async def get_annotations(request: Request, protein_hash: str):
        """Per method: annotated (in a stack or made by this service), pending, running or missing."""
        h = _hash(protein_hash)
        vault: Vault = request.app.state.vault
        out = {}
        for m, reader in vault.stacks.items():
            try:
                if await asyncio.to_thread(reader.present, [h]):
                    out[m] = {"status": "annotated", "source": "stack"}
                    continue
            except IndexRequired:
                out[m] = {"status": "unknown", "detail": f"no index for {reader.stack}"}
                continue
            if request.app.state.overlay.present(m, [h]):
                out[m] = {"status": "annotated", "source": "service"}
                continue
            sch = request.app.state.schedulers.get(m)
            st, batch = sch.status_of(h) if sch else ("missing", None)
            out[m] = {"status": st, **({"batch_id": batch} if batch else {})}
        return {"hash": h, "annotations": out}

    @app.get("/api/v1/proteins/{protein_hash}/annotations/{method}")
    async def get_annotation(request: Request, protein_hash: str, method: str):
        res = await _lookup(request, _method(method), _hash(protein_hash))
        if res["status"] == "annotated":
            return res
        if res["status"] in ("pending", "running"):
            return JSONResponse(status_code=202, content=res)
        raise HTTPException(404, f"{method} has not run on this protein; POST .../annotations/{method}/run")

    async def _run(request: Request, method: str, proteins: list[ProteinInput]) -> RunResponse:
        sch = _scheduler(request, method)
        r = await sch.submit(proteins)
        return RunResponse(job_id=r.job_id, method=method, counts=r.counts, launched_batches=r.launched)

    @app.post("/api/v1/proteins/annotations/{method}/run", response_model=RunResponse, status_code=202)
    async def run_many(request: Request, method: str, body: RunRequest):
        return await _run(request, method, [ProteinInput(p.sequence, p.hash) for p in body.proteins])

    @app.post("/api/v1/proteins/{protein_hash}/annotations/{method}/run", response_model=RunResponse,
              status_code=202)
    async def run_one(request: Request, protein_hash: str, method: str, body: RunOne | None = None):
        return await _run(request, method, [ProteinInput(body.sequence if body else None, _hash(protein_hash))])

    @app.get("/api/v1/jobs/{job_id}")
    async def get_job(request: Request, job_id: str, include_hashes: bool = False):
        ov: Overlay = request.app.state.overlay
        req = ov.request(job_id)
        if req is None:
            raise HTTPException(404, "unknown job")
        progress = await asyncio.to_thread(ov.request_progress, job_id, req["method"])
        done, waiting, failed, batches = [], [], [], {}
        for h, has_result, batch_id, b_status, b_error, still_pending in progress:
            if batch_id:
                batches[batch_id] = {"status": b_status, **({"error": b_error} if b_error else {})}
            if has_result:
                done.append(h)
            elif still_pending or b_status in ("submitting", "running"):
                waiting.append(h)
            else:
                failed.append(h)
        status = "running" if waiting else ("failed" if failed else "completed")
        out = {**req, "status": status,
               "progress": {"needed_run": len(progress), "finished": len(done), "waiting": len(waiting),
                            "failed": len(failed)},
               "batches": batches}
        if include_hashes:
            out["hashes"] = {"finished": done, "waiting": waiting, "failed": failed,
                             "rejected": dict(ov.request_rejected(job_id))}
        return out

    return app


app = create_app()
