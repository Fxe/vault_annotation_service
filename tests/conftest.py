"""Synthetic stacks in a temp annotation_quality/ so tests never touch the vault."""

import random

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from vault_annotation.config import Settings
from vault_annotation.hashing import protein_hash

AA = "ACDEFGHIKLMNPQRSTVWY"


def make_seqs(n, seed):
    rnd = random.Random(seed)
    return ["M" + "".join(rnd.choice(AA) for _ in range(rnd.randint(30, 80))) for _ in range(n)]


def write_stack(root, name, rows, n_files=3, row_group_size=50, sort=True):
    d = root / name
    d.mkdir(parents=True, exist_ok=True)
    if sort:
        rows = sorted(rows, key=lambda r: r["hash"])
    per = -(-len(rows) // n_files)
    for k in range(n_files):
        chunk = rows[k * per:(k + 1) * per]
        if chunk:
            pq.write_table(pa.Table.from_pylist(chunk), d / f"proteins_{k:05d}.parquet", row_group_size=row_group_size)


@pytest.fixture
def vault(tmp_path):
    """600 known proteins; kofam_stack annotates the first 300, rast (unsorted) the first 100."""
    aq = tmp_path / "aq"
    seqs = make_seqs(600, 1)
    hashes = [protein_hash(s) for s in seqs]
    write_stack(aq, "proteins", [{"hash": h, "sequence": s, "size": len(s)} for h, s in zip(hashes, seqs)])
    write_stack(aq, "kofam_stack", [{"hash": h, "n_hits": 1, "best_ko": "K00001",
                                     "hits": [{"ko": "K00001", "score": 50.0, "rank": 1}]} for h in hashes[:300]]
                + [{"hash": "gene_1", "n_hits": 0, "best_ko": None, "hits": []}])
    write_stack(aq, "rast", [{"hash": h, "function": f"role {i}"} for i, h in enumerate(hashes[:100])],
                sort=False, row_group_size=5)
    return {"aq": aq, "seqs": seqs, "hashes": hashes}


@pytest.fixture
def settings(tmp_path, vault):
    return Settings(aq_root=vault["aq"], data_dir=tmp_path / "data", runner="mock", mock_delay_s=0.2,
                    batch_threshold=4000, max_wait_s=60, flush_interval_s=0.1)
