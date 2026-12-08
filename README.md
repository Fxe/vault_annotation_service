# Vault Annotation Service

FastAPI service (CORS enabled) over the read-only vault annotation stacks
(`/storage/fliu/data/vault/annotation_quality/`, HENRYLAB-221), keyed by protein hash
(sha256 of the upper-cased sequence without its trailing `*`). Spec: `TASK.md`.

```bash
uv sync
uv run va-index build signalp6_stack kofam_stack bakta interproscan tmbed_stack membrane_stack psortb_stack rast proteins
uv run uvicorn vault_annotation.app:app --port 8010 --workers 1   # docs at /docs
uv run pytest
```

## Docker

```bash
./run.sh                 # build the image if missing, then (re)start the container on port 8010
./run.sh --build         # rebuild first
./run.sh index kofam_stack bakta interproscan proteins   # build presence indexes, then exit
docker logs -f bioseed_vault_annotation_service
```

`run.sh` mounts the host folders below at fixed paths inside the container. Override any of them from the environment
(e.g. `AQ_ROOT=... PORT=8020 ./run.sh`):

| host (env var, default) | container | mode | what |
|---|---|---|---|
| `AQ_ROOT` `/storage/fliu/data/vault/annotation_quality` | `/data/annotation_quality` | ro | annotation stacks + `proteins/` |
| `DATA_DIR` `/storage/fliu/data/vault_annotation_service` | `/data/service` | rw | `index/`, `overlay.sqlite` |
| `BIOSEED_DIR` `/home/fliu/bioseed_tools` | `/data/bioseed_tools` | ro | kofam/bakta/interproscan job folders |

The container runs as the calling user (`RUN_AS`, default `$(id -u):$(id -g)`) so it can write `DATA_DIR`.
`DOCKER_NETWORK` (default `host`) must reach the broker (`VA_BROKER_URL`, default `redis://bioseed_redis:6379/10`).
On a host where `bioseed_redis` is a container name, pass that container's network instead.
`VA_ENABLED_METHODS`, `VA_QUEUES`, `VA_TASKS` and the other `VA_*` settings are passed through to the container.

## Endpoints

| Method | Path | |
|---|---|---|
| GET | `/api/v1/proteins/{hash}` | sequence row from `proteins/` |
| GET | `/api/v1/proteins/{hash}/annotations` | per method: `annotated` (stack or service) / `pending` / `running` / `missing` |
| GET | `/api/v1/proteins/{hash}/annotations/{method}` | the record; 202 while pending/running, 404 if never run |
| POST | `/api/v1/proteins/annotations/{method}/run` | `{"proteins": [{"sequence": ...} or {"hash": ...}]}` → `job_id` |
| POST | `/api/v1/proteins/{hash}/annotations/{method}/run` | one protein (optional body `{"sequence": ...}`) → `job_id` |
| GET | `/api/v1/jobs/{job_id}[?include_hashes=true]` | status and progress of a run request |
| GET | `/health` | stacks, index state, pending/in-flight counts |

Methods: `rast kofam bakta interproscan signalp6 tmbed membrane psortb` can be read.
`kofam bakta interproscan signalp6 tmbed` can be run through celery. The others return 501 on `/run`.

### Enabling methods and routing jobs

The service does not choose machines: it sends a celery task to a queue, and whichever workers are switched on
for that queue run it. Turning workers on or off is done on the celery side.

- `VA_ENABLED_METHODS` (default `kofam,bakta,interproscan`, the always-on workers) lists the methods that accept `/run`.
  A disabled method still serves reads. `/run` returns 503. Jobs already sent are still collected, and its pending
  proteins wait until it is enabled again. Changes take effect on restart.
- Default routing: kofam → `kofam_scan.exec_annotation` on `kofam_scan`, bakta → `bakta.bakta_proteins` on `bakta`,
  interproscan → `interproscan.interproscan` on `interproscan`, signalp6 → `signalp6.run` on `signalp6`,
  tmbed → `tmbed.run` on `tmbed`. Override per method with JSON:
  `VA_QUEUES='{"signalp6": "signalp6_kg01"}' VA_TASKS='{"signalp6": "signalp6_kg01.run"}'`.
  For signalp6/tmbed, the `get_result` and `delete` tasks are derived from the task's module (`signalp6_kg01.get_result`).
- kofam, bakta and interproscan results are read from the job folder under `/home/fliu/bioseed_tools/<tool>/run`,
  which must be visible to this service. signalp6 and tmbed results come back through celery.

## The run rule (`scheduler.py`)

Every `/run` request for a method passes through that method's **barrier** (a lock), one at a time. Inside it, each
protein becomes `annotated` (stack or service results), `joined` (already pending or in a running batch),
`rejected` (alphabet/length, or an unknown hash without a sequence) or `queued` (pushed on the **pending stack**).
- When the pending stack reaches `VA_BATCH_THRESHOLD` (4000), one batch is launched.
- When the oldest pending protein has waited `VA_MAX_WAIT_S` (60 s), the whole stack is launched.
- No batch is larger than `VA_MAX_BATCH` (100k).

The barrier lives in one process: **run a single worker**.

## Storage

- Stacks are only read. Presence checks use an index per stack (`va-index`): sorted 64-bit hash prefixes plus each
  row's location, memory-mapped. Without an index, sorted stacks fall back to row-group statistics (about 0.2 s per row group over
  NFS, too slow for 4k-protein requests). `rast/` and `proteins/`-by-hash lookups at scale need the index.
  `va-index status` shows which indexes are stale after a stack rebuild.
- Results produced by this service, the pending stack, batches and requests go to `VA_DATA_DIR/overlay.sqlite`.
  They are kept across restarts, and running batches are polled again after a restart.

## Settings (`VA_*` env)

`AQ_ROOT`, `DATA_DIR` (default `/storage/fliu/data/vault_annotation_service`), `BIOSEED_DIR`, `BATCH_THRESHOLD`, `MAX_WAIT_S`,
`MAX_BATCH`, `ENABLED_METHODS`, `QUEUES`, `TASKS`, `RUNNER` (`celery` | `mock`), `BROKER_URL` (default `redis://bioseed_redis:6379/10`),
`CORS_ORIGINS`.

Result parsers (`parsers.py`) are copies of FuncFinder's `extract_kofam`, `extract_interproscan` and `memloc`
readers. The service does not need the FuncFinder repo; keep the copies in step if those formats change.
