"""
Presence index of one stack: which hashes have a row, and where that row is.

A stack lookup by row-group statistics costs one ~0.2 s NFS read per row group, so checking a
random 4k protein request against a 1.4 B-row stack reads ~3.5k row groups. The index answers
"is it annotated?" without touching the stack, and points at the one row group to read
for the record.

Layout, in <data_dir>/index/<stack>/:
  keys.npy   uint64, sorted: the first 16 hex digits of each hash
  locs.npy   uint64, same order: file_number << 32 | row_in_file
  meta.json  files (name, size, mtime, row-group row offsets), build time, skipped keys

A 64-bit prefix can collide (~5% chance of one pair somewhere in 1.4 B hashes), so readers
confirm the full hash when they fetch the row. Keys that are not 64-char hex hashes (e.g. the
14,857 `gene_N` ids in kofam_stack) are left out and counted in meta.json.

    uv run va-index build kofam_stack bakta ...
    uv run va-index status
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from .config import get_settings

# ascii -> nibble; 255 marks a non-hex byte
_HEX = np.full(256, 255, dtype=np.uint8)
for _i, _c in enumerate(b"0123456789abcdef"):
    _HEX[_c] = _i


def hash_prefixes(values: pa.Array | pa.ChunkedArray | list[str]) -> tuple[np.ndarray, np.ndarray]:
    """
    :return: (uint64 prefixes, bool mask of the values that are 64-char lowercase hex hashes)
    """
    if isinstance(values, list):
        values = pa.array(values, type=pa.string())
    if isinstance(values, pa.ChunkedArray):
        values = values.combine_chunks() if values.num_chunks else pa.array([], type=pa.string())
    if pa.types.is_large_string(values.type):
        values = values.cast(pa.string())
    n = len(values)
    if n == 0:
        return np.zeros(0, np.uint64), np.zeros(0, bool)
    validity, offsets, data = values.buffers()
    off = np.frombuffer(offsets, dtype=np.int32, count=n + 1, offset=values.offset * 4)
    raw = np.frombuffer(data, dtype=np.uint8) if data is not None else np.zeros(0, np.uint8)
    ok = np.diff(off) == 64
    if values.null_count:
        ok &= np.asarray(values.is_valid())
    # first 16 bytes of each value (index clipped so non-hash rows stay in bounds; masked later)
    starts = off[:-1].astype(np.int64)
    idx = np.clip(starts[:, None] + np.arange(16), 0, max(len(raw) - 1, 0))
    nib = _HEX[raw[idx]] if len(raw) else np.full((n, 16), 255, np.uint8)
    ok &= (nib != 255).all(axis=1)  # 64 chars with a hex prefix: the stacks hold sha256 hex or ids like gene_N
    nib = np.where(nib == 255, 0, nib).astype(np.uint64)
    shifts = np.arange(60, -1, -4, dtype=np.uint64)
    keys = (nib << shifts).sum(axis=1, dtype=np.uint64)
    return keys, ok


def stack_files(stack_dir: Path) -> list[Path]:
    return sorted(stack_dir.glob("proteins_*.parquet"))


def _file_meta(path: Path) -> dict:
    st = path.stat()
    md = pq.ParquetFile(path).metadata
    rg_offsets = [0]
    for g in range(md.num_row_groups):
        rg_offsets.append(rg_offsets[-1] + md.row_group(g).num_rows)
    return {"name": path.name, "size": st.st_size, "mtime": st.st_mtime, "rg_offsets": rg_offsets}


def _scan_file(k: int, path: Path) -> tuple[np.ndarray, np.ndarray, int]:
    pf = pq.ParquetFile(path)
    keys, locs, skipped, offset = [], [], 0, 0
    for g in range(pf.metadata.num_row_groups):  # one row group at a time keeps memory per thread small
        col = pf.read_row_group(g, columns=["hash"]).column("hash")
        kk, ok = hash_prefixes(col)
        rows = np.flatnonzero(ok).astype(np.uint64) + np.uint64(offset)
        keys.append(kk[ok])
        locs.append((np.uint64(k) << np.uint64(32)) | rows)
        skipped += int((~ok).sum())
        offset += len(col)
    return np.concatenate(keys), np.concatenate(locs), skipped


def build(stack: str, aq_root: Path, index_dir: Path, workers: int = 32) -> dict:
    src = aq_root / stack
    files = stack_files(src)
    if not files:
        raise SystemExit(f"{src}: no proteins_*.parquet")
    t0 = time.time()
    with ThreadPoolExecutor(workers) as ex:
        metas = list(ex.map(_file_meta, files))
        parts = list(ex.map(lambda a: _scan_file(*a), enumerate(files)))
    keys = np.concatenate([p[0] for p in parts])
    locs = np.concatenate([p[1] for p in parts])
    skipped = sum(p[2] for p in parts)
    if np.any(keys[1:] < keys[:-1]):
        order = np.argsort(keys, kind="stable")
        keys, locs = keys[order], locs[order]
    building = index_dir / f".{stack}.building"
    shutil.rmtree(building, ignore_errors=True)
    building.mkdir(parents=True)
    np.save(building / "keys.npy", keys)
    np.save(building / "locs.npy", locs)
    meta = {"stack": stack, "source": str(src), "built": time.strftime("%Y-%m-%dT%H:%M:%S"),
            "n_keys": int(len(keys)), "n_skipped_non_hash": skipped,
            "n_duplicate_prefix": int(np.count_nonzero(keys[1:] == keys[:-1])),
            "seconds": round(time.time() - t0, 1), "files": metas}
    (building / "meta.json").write_text(json.dumps(meta))
    target = index_dir / stack
    old = index_dir / f".{stack}.old"
    if target.exists():
        os.replace(target, old)
    os.replace(building, target)
    shutil.rmtree(old, ignore_errors=True)
    return {k: v for k, v in meta.items() if k != "files"}


@dataclass
class StackIndex:
    stack: str
    keys: np.ndarray
    locs: np.ndarray
    files: list[dict]
    stale: bool

    @classmethod
    def load(cls, stack: str, aq_root: Path, index_dir: Path) -> StackIndex | None:
        d = index_dir / stack
        if not (d / "meta.json").exists():
            return None
        meta = json.loads((d / "meta.json").read_text())
        current = {p.name: p.stat() for p in stack_files(aq_root / stack)}
        recorded = {f["name"]: f for f in meta["files"]}
        stale = set(current) != set(recorded) or any(
            current[n].st_size != f["size"] or current[n].st_mtime != f["mtime"]
            for n, f in recorded.items() if n in current)
        return cls(stack, np.load(d / "keys.npy", mmap_mode="r"), np.load(d / "locs.npy", mmap_mode="r"),
                   meta["files"], stale)

    def candidates(self, hashes: list[str]) -> dict[str, list[tuple[str, int, int]]]:
        """
        :return: hash -> [(file name, row group, row in group)] for every row whose prefix matches
                 (usually one; confirm the full hash when reading)
        """
        keys, ok = hash_prefixes(hashes)
        lo = np.searchsorted(self.keys, keys, side="left")
        hi = np.searchsorted(self.keys, keys, side="right")
        out: dict[str, list[tuple[str, int, int]]] = {}
        for h, good, a, b in zip(hashes, ok, lo, hi):
            if not good or a == b:
                continue
            spots = []
            for loc in self.locs[a:b]:
                f = self.files[int(loc) >> 32]
                row = int(loc) & 0xFFFFFFFF
                g = int(np.searchsorted(f["rg_offsets"], row, side="right")) - 1
                spots.append((f["name"], g, row - f["rg_offsets"][g]))
            out[h] = spots
        return out

    def contains(self, hashes: list[str]) -> np.ndarray:
        """Presence by prefix (a false positive needs a 64-bit prefix collision)."""
        keys, ok = hash_prefixes(hashes)
        if not len(self.keys):
            return np.zeros(len(hashes), bool)
        pos = np.clip(np.searchsorted(self.keys, keys), 0, len(self.keys) - 1)
        return ok & (np.asarray(self.keys[pos]) == keys)


def main() -> None:
    s = get_settings()
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build", help="build or rebuild stack indexes")
    b.add_argument("stacks", nargs="+")
    b.add_argument("--workers", type=int, default=32)
    sub.add_parser("status", help="list indexes and whether their stack changed since")
    a = p.parse_args()
    if a.cmd == "build":
        for st in a.stacks:
            print(json.dumps(build(st, s.aq_root, s.index_dir, a.workers)), flush=True)
    else:
        for d in sorted(s.index_dir.glob("[!.]*")):
            ix = StackIndex.load(d.name, s.aq_root, s.index_dir)
            if ix:
                print(f"{d.name}: {len(ix.keys):,} keys, {'STALE' if ix.stale else 'current'}")


if __name__ == "__main__":
    main()
