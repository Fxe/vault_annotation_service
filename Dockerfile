# syntax=docker/dockerfile:1

# ---- build: resolve deps from uv.lock into /app/.venv ----
FROM ghcr.io/astral-sh/uv:python3.12-bookworm-slim AS build

ENV UV_COMPILE_BYTECODE=1 \
    UV_LINK_MODE=copy \
    UV_PYTHON_DOWNLOADS=never

WORKDIR /app

# dependencies first (cached layer), then the project itself
RUN --mount=type=cache,target=/root/.cache/uv \
    --mount=type=bind,source=uv.lock,target=uv.lock \
    --mount=type=bind,source=pyproject.toml,target=pyproject.toml \
    uv sync --locked --no-dev --no-install-project

COPY pyproject.toml uv.lock README.md ./
COPY src ./src
RUN --mount=type=cache,target=/root/.cache/uv \
    uv sync --locked --no-dev --no-editable

# ---- runtime: plain python, no uv ----
FROM python:3.12-slim-bookworm

COPY --from=build /app/.venv /app/.venv

# Container paths; run.sh mounts the host folders here. The image runs as whatever --user run.sh
# passes (the owner of the data), so nothing in the image is tied to one uid.
ENV PATH="/app/.venv/bin:$PATH" \
    PYTHONUNBUFFERED=1 \
    PORT=8010 \
    VA_AQ_ROOT=/data/annotation_quality \
    VA_DATA_DIR=/data/service \
    VA_BIOSEED_DIR=/data/bioseed_tools \
    VA_FUNCFINDER_SCRIPTS=/opt/funcfinder/scripts \
    HOME=/tmp

WORKDIR /app
EXPOSE 8010

HEALTHCHECK --interval=30s --timeout=10s --start-period=20s --retries=3 \
    CMD python -c "import os,urllib.request; urllib.request.urlopen(f'http://127.0.0.1:{os.environ[\"PORT\"]}/health', timeout=8)"

# one worker only: the per-method barrier is an in-process lock
CMD ["sh", "-c", "exec uvicorn vault_annotation.app:app --host 0.0.0.0 --port ${PORT} --workers 1 --proxy-headers --forwarded-allow-ips='*'"]
