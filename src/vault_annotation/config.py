"""Service settings, read from VA_* environment variables."""

from __future__ import annotations

from functools import lru_cache
from pathlib import Path

from pydantic_settings import BaseSettings, SettingsConfigDict


class Settings(BaseSettings):
    model_config = SettingsConfigDict(env_prefix="VA_")

    # read-only vault stacks (HENRYLAB-221)
    aq_root: Path = Path("/storage/fliu/data/vault/annotation_quality")
    # service-owned data: presence indexes and the overlay database (keep off poplar /home)
    data_dir: Path = Path("/storage/fliu/data/vault_annotation_service")

    # pending-stack rule: launch when this many proteins wait, or when the oldest waited max_wait_s
    batch_threshold: int = 4000
    max_wait_s: float = 60.0
    # one batch never exceeds this (the tools' batch sizes are 25k-200k)
    max_batch: int = 100_000
    flush_interval_s: float = 5.0
    poll_interval_s: float = 30.0

    # methods that accept /run; the others are read-only until enabled (e.g. when their workers are on)
    enabled_methods: str = "kofam,bakta,interproscan"
    runner: str = "celery"  # celery | mock
    # celery routing per method, e.g. VA_QUEUES='{"signalp6": "signalp6_kg01"}' VA_TASKS='{"signalp6": "signalp6_kg01.run"}'
    queues: dict[str, str] = {}
    tasks: dict[str, str] = {}
    mock_delay_s: float = 1.0
    broker_url: str = "redis://bioseed_redis:6379/10"
    celery_threads: int = 40
    # where the workers write kofam/bakta/interproscan job folders (<bioseed_dir>/<tool>/run/<job>/)
    bioseed_dir: Path = Path("/home/fliu/bioseed_tools")
    # FuncFinder scripts: their result parsers are reused so overlay rows match the stacks
    funcfinder_scripts: Path = Path.home() / "FuncFinder/scripts"

    cors_origins: str = "*"

    @property
    def enabled(self) -> set[str]:
        return {m.strip() for m in self.enabled_methods.split(",") if m.strip()}

    @property
    def index_dir(self) -> Path:
        return self.data_dir / "index"

    @property
    def overlay_db(self) -> Path:
        return self.data_dir / "overlay.sqlite"


@lru_cache
def get_settings() -> Settings:
    return Settings()
