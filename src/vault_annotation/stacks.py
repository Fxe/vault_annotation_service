"""
Read-only access to the vault annotation stacks (one row per protein hash).

"Row present" means the tool ran on the protein (possibly with no hit); "row absent" means it has
not run yet. Presence comes from the stack's index (index.py) when one is built; without one,
sorted stacks fall back to row-group min/max statistics (slow: one NFS read per row group).
"""

from __future__ import annotations

import logging
import math
from bisect import bisect_right
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pyarrow.parquet as pq

from .index import StackIndex, stack_files

log = logging.getLogger(__name__)

# API method -> stack folder under annotation_quality/
STACKS: dict[str, str] = {
    "rast": "rast",
    "kofam": "kofam_stack",
    "bakta": "bakta",
    "interproscan": "interproscan",
    "signalp6": "signalp6_stack",
    "tmbed": "tmbed_stack",
    "membrane": "membrane_stack",
    "psortb": "psortb_stack",  # keyed (hash, flag): several rows per hash
}
PROTEINS = "proteins"


class IndexRequired(RuntimeError):
    pass


def _clean(v: Any) -> Any:
    if isinstance(v, float) and (math.isnan(v) or math.isinf(v)):
        return None
    if isinstance(v, dict):
        return {k: _clean(x) for k, x in v.items()}
    if isinstance(v, list):
        return [_clean(x) for x in v]
    return v


@dataclass
class _RowGroup:
    file: str
    group: int
    lo: str
    hi: str


class StackReader:
    def __init__(self, stack: str, aq_root: Path, index_dir: Path, workers: int = 32):
        self.stack = stack
        self.dir = aq_root / stack
        self.index_dir = index_dir
        self.aq_root = aq_root
        self.workers = workers
        self.index: StackIndex | None = None
        self._groups: list[_RowGroup] | None = None
        self.reload()

    def reload(self) -> None:
        self.index = StackIndex.load(self.stack, self.aq_root, self.index_dir)
        if self.index and self.index.stale:
            log.warning("%s: index is older than the stack; rebuild with `va-index build %s`",
                        self.stack, self.stack)
        self._groups = None

    @property
    def available(self) -> bool:
        return self.dir.is_dir() and any(stack_files(self.dir))

    def info(self) -> dict:
        return {"stack": self.stack, "available": self.available,
                "index": None if self.index is None else {"keys": int(len(self.index.keys)),
                                                          "stale": self.index.stale}}

    # -- row-group statistics fallback -------------------------------------------------------
    def _row_groups(self) -> list[_RowGroup]:
        if self._groups is None:
            groups = []
            for path in stack_files(self.dir):
                md = pq.ParquetFile(path).metadata
                i = md.schema.names.index("hash")
                for g in range(md.num_row_groups):
                    st = md.row_group(g).column(i).statistics
                    groups.append(_RowGroup(path.name, g, st.min, st.max))
            groups.sort(key=lambda r: r.lo)
            self._los = [g.lo for g in groups]
            # running max of `hi`: lets the search stop once no earlier group can reach a hash
            self._max_hi, top = [], ""
            for g in groups:
                top = max(top, g.hi)
                self._max_hi.append(top)
            self._groups = groups
        return self._groups

    # beyond this many row groups per hash the stack is effectively unsorted (rast/): use an index
    MAX_GROUPS_PER_HASH = 8

    def _groups_for(self, hashes: list[str]) -> dict[tuple[str, int], list[str]]:
        groups = self._row_groups()
        out: dict[tuple[str, int], list[str]] = defaultdict(list)
        for h in hashes:
            k = bisect_right(self._los, h) - 1
            hits = 0
            while k >= 0 and self._max_hi[k] >= h:
                if groups[k].hi >= h:
                    out[(groups[k].file, groups[k].group)].append(h)
                    hits += 1
                    if hits > self.MAX_GROUPS_PER_HASH:
                        raise IndexRequired(f"{self.stack} is not hash-sorted: build its index "
                                            f"(va-index build {self.stack})")
                k -= 1
        return out

    # -- reads -----------------------------------------------------------------------------
    def _read(self, file: str, group: int, rows: list[int] | None, wanted: set[str],
              columns: list[str] | None = None) -> list[dict]:
        pf = pq.ParquetFile(self.dir / file)
        if rows is not None and columns is None:
            # only the index's rows: a cheap check of the hash column first
            t = pf.read_row_group(group).take(rows)
        else:
            t = pf.read_row_group(group, columns=columns)
        hcol = t.column("hash").to_pylist()
        keep = [i for i, h in enumerate(hcol) if h in wanted]
        return t.take(keep).to_pylist() if keep else []

    def _plan(self, hashes: list[str]) -> list[tuple[str, int, list[int] | None, set[str]]]:
        if self.index is not None:
            spots: dict[tuple[str, int], tuple[list[int], set[str]]] = {}
            for h, places in self.index.candidates(hashes).items():
                for file, g, row in places:
                    rows, want = spots.setdefault((file, g), ([], set()))
                    rows.append(row)
                    want.add(h)
            return [(f, g, rows, want) for (f, g), (rows, want) in spots.items()]
        return [(f, g, None, set(hs)) for (f, g), hs in self._groups_for(hashes).items()]

    def present(self, hashes: list[str]) -> set[str]:
        """Hashes that have a row in the stack."""
        if not hashes or not self.available:
            return set()
        if self.index is not None:
            mask = self.index.contains(hashes)
            return {h for h, m in zip(hashes, mask) if m}
        found: set[str] = set()
        plan = self._plan(hashes)
        with ThreadPoolExecutor(self.workers) as ex:
            for rows in ex.map(lambda p: self._read(p[0], p[1], None, p[3], ["hash"]), plan):
                found.update(r["hash"] for r in rows)
        return found

    def get(self, hashes: list[str]) -> dict[str, list[dict]]:
        """hash -> its stack rows (one, or one per flag for psortb)."""
        if not hashes or not self.available:
            return {}
        out: dict[str, list[dict]] = defaultdict(list)
        plan = self._plan(hashes)
        with ThreadPoolExecutor(self.workers) as ex:
            for rows in ex.map(lambda p: self._read(*p), plan):
                for r in rows:
                    out[r["hash"]].append(_clean(r))
        # a prefix collision can point at another hash's row: _read keeps exact hashes only
        return dict(out)


class Vault:
    """All stacks plus the protein universe."""

    def __init__(self, aq_root: Path, index_dir: Path):
        self.proteins = StackReader(PROTEINS, aq_root, index_dir)
        self.stacks = {m: StackReader(s, aq_root, index_dir) for m, s in STACKS.items()}

    def sequences(self, hashes: list[str]) -> dict[str, str]:
        return {h: rows[0]["sequence"] for h, rows in self.proteins.get(hashes).items()}
