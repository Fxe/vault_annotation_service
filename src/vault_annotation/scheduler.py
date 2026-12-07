"""
The barrier and the pending stack (TASK.md).

One Scheduler per method. A /run request goes through the method's barrier (an asyncio.Lock), one
request at a time. Inside the barrier, each protein of the request is sorted into exactly one group:

  annotated  the vault stack or the overlay already has a row        -> nothing to do
  joined     already on the pending stack, or in a running batch      -> wait for that result
  rejected   the tool cannot take it (alphabet, length, no sequence)  -> reported
  queued     pushed onto the pending stack

Then, still inside the barrier: if the pending stack holds >= batch_threshold proteins, they are
launched as one batch. A flush loop launches the whole pending stack once its oldest protein has
waited max_wait_s. Example: user A (4k) and user B (5k, overlapping) send at the same time. Whichever request
gets the barrier first queues its proteins and launches them. The other request then sees those
proteins as `joined`, and only queues the ones that are new.

The barrier lives in one process: run the API with a single worker.
"""

from __future__ import annotations

import asyncio
import logging
import time
import uuid
from collections import OrderedDict
from dataclasses import dataclass, field

from .config import Settings
from .hashing import is_hash, normalize, protein_hash
from .overlay import Overlay
from .runners import Runner, rejection
from .stacks import StackReader, Vault

log = logging.getLogger(__name__)


class MethodDisabled(RuntimeError):
    pass


@dataclass
class ProteinInput:
    sequence: str | None = None
    hash: str | None = None


@dataclass
class SubmitResult:
    job_id: str
    counts: dict[str, int]
    launched: list[str] = field(default_factory=list)


class Scheduler:
    def __init__(self, method: str, vault: Vault, overlay: Overlay, runner: Runner, settings: Settings,
                 enabled: bool = True):
        self.method = method
        # disabled: no new /run and no launches; batches already sent are still collected
        self.enabled = enabled
        self.vault = vault
        self.stack: StackReader = vault.stacks[method]
        self.overlay = overlay
        self.runner = runner
        self.s = settings
        self.barrier = asyncio.Lock()
        self.pending: OrderedDict[str, str] = OrderedDict()  # hash -> sequence, oldest first
        self.enqueued: dict[str, float] = {}  # hash -> when it was pushed
        self.in_flight: dict[str, str] = {}  # hash -> batch_id
        self._tasks: set[asyncio.Task] = set()

    # -- restart -------------------------------------------------------------------------------
    def restore(self) -> None:
        rows = self.overlay.load_pending(self.method)
        for h, seq, t in rows:
            self.pending[h] = seq
            self.enqueued[h] = t
        for b in self.overlay.open_batches(self.method):
            proteins = self.overlay.batch_proteins(b["batch_id"])
            if b["status"] == "submitting" or not b["task_id"]:
                # crashed between recording the batch and sending it: put the proteins back on the stack
                self.overlay.update_batch(b["batch_id"], status="failed", finished=time.time(),
                                          error="service restarted before the batch was sent")
                self._push(proteins, time.time())
                continue
            for h in proteins:
                self.in_flight[h] = b["batch_id"]
            self._spawn(self._watch(b["batch_id"], b["task_id"], b["name"], proteins))
        if self.pending or self.in_flight:
            log.info("%s: restored %d pending, %d in flight", self.method, len(self.pending), len(self.in_flight))

    # -- the barrier -----------------------------------------------------------------------------
    async def submit(self, proteins: list[ProteinInput]) -> SubmitResult:
        if not self.enabled:
            raise MethodDisabled(f"{self.method} is disabled (VA_ENABLED_METHODS)")
        items: dict[str, tuple[str, str | None]] = {}
        seqs: dict[str, str] = {}
        need_lookup: list[str] = []
        for i, p in enumerate(proteins):
            if p.sequence:
                seq = normalize(p.sequence)
                h = protein_hash(seq)
                if p.hash and p.hash != h:
                    items[p.hash] = ("rejected", f"hash does not match sequence (sha256 is {h})")
                    continue
                seqs[h] = seq
            elif p.hash and is_hash(p.hash):
                need_lookup.append(p.hash)
            else:
                items[p.hash or f"input[{i}]"] = ("rejected", "neither a sequence nor a 64-char sha256 hash")

        all_hashes = list(dict.fromkeys([*seqs, *need_lookup]))
        # outside the barrier: drop what is already annotated (fast with the index), then fetch the
        # sequences of hash-only inputs from proteins/ (slow NFS reads; only for the remaining hashes)
        done = await asyncio.to_thread(self._annotated, all_hashes)
        lookup = [h for h in need_lookup if h not in done and h not in seqs]
        if lookup:
            seqs.update(await asyncio.to_thread(self.vault.sequences, lookup))

        launched: list[str] = []
        async with self.barrier:
            # check again inside the barrier: a batch may have finished while we were outside it
            remaining = [h for h in all_hashes if h not in done]
            done |= await asyncio.to_thread(self.overlay.present, self.method, remaining)
            new: dict[str, str] = {}
            for h in all_hashes:
                if h in done:
                    items[h] = ("annotated", None)
                elif h in self.pending or h in self.in_flight:
                    items[h] = ("joined", self.in_flight.get(h))
                elif h not in seqs:
                    items[h] = ("rejected", "unknown hash: not in proteins/, send the sequence")
                elif (why := rejection(self.method, seqs[h])) is not None:
                    items[h] = ("rejected", why)
                else:
                    items[h] = ("queued", None)
                    new[h] = seqs[h]
            self._push(new, time.time())
            while len(self.pending) >= self.s.batch_threshold:
                launched.append(self._launch("threshold"))

            job_id = str(uuid.uuid4())
            counts = {k: 0 for k in ("annotated", "joined", "queued", "rejected")}
            for st, _ in items.values():
                counts[st] += 1
            counts["total"] = len(items)
            self.overlay.create_request(job_id, self.method, items, counts)
        log.info("%s: request %s %s, launched %s", self.method, job_id, counts, launched or "none")
        return SubmitResult(job_id, counts, launched)

    def _annotated(self, hashes: list[str]) -> set[str]:
        return self.stack.present(hashes) | self.overlay.present(self.method, hashes)

    def _push(self, proteins: dict[str, str], now: float) -> None:
        if not proteins:
            return
        self.overlay.push_pending(self.method, proteins, now)
        for h, s in proteins.items():
            self.pending[h] = s
            self.enqueued[h] = now

    @property
    def pending_since(self) -> float | None:
        """Enqueue time of the oldest pending protein."""
        return self.enqueued[next(iter(self.pending))] if self.pending else None

    # -- launching (call with the barrier held) ------------------------------------------------------
    def _launch(self, reason: str) -> str:
        """Pop the pending stack (oldest first, up to max_batch) into one batch and send it."""
        proteins = {}
        while self.pending and len(proteins) < self.s.max_batch:
            h, seq = self.pending.popitem(last=False)
            del self.enqueued[h]
            proteins[h] = seq
        batch_id = uuid.uuid4().hex[:12]
        name = f"vas_{self.method}_{time.strftime('%Y%m%d_%H%M%S')}_{batch_id}"
        self.overlay.create_batch(batch_id, self.method, name, proteins, reason)
        for h in proteins:
            self.in_flight[h] = batch_id
        try:
            task_id = self.runner.start(name, proteins)
        except Exception as e:  # broker down, bad arguments: the batch fails, proteins can be re-requested
            self._finish(batch_id, proteins, error=f"send failed: {type(e).__name__}: {e}")
            log.exception("%s: batch %s not sent", self.method, batch_id)
            return batch_id
        self.overlay.update_batch(batch_id, status="running", task_id=task_id)
        log.info("%s: launched batch %s (%s, %d proteins)", self.method, name, reason, len(proteins))
        self._spawn(self._watch(batch_id, task_id, name, proteins))
        return batch_id

    async def flush_if_due(self, now: float | None = None) -> str | None:
        now = time.time() if now is None else now
        if not self.enabled or self.pending_since is None or now - self.pending_since < self.s.max_wait_s:
            return None
        async with self.barrier:
            launched = None
            # the whole stack goes, in batches of at most max_batch
            while self.pending_since is not None and now - self.pending_since >= self.s.max_wait_s:
                launched = self._launch("timeout")
            return launched

    # -- results --------------------------------------------------------------------------------
    def _spawn(self, coro) -> None:
        t = asyncio.get_running_loop().create_task(coro)
        self._tasks.add(t)
        t.add_done_callback(self._tasks.discard)

    async def _watch(self, batch_id: str, task_id: str, name: str, proteins: dict[str, str]) -> None:
        try:
            records = await self.runner.wait(task_id, name, proteins)
        except asyncio.CancelledError:
            raise  # shutdown: the batch stays 'running' and is resumed on restart
        except Exception as e:
            log.exception("%s: batch %s failed", self.method, name)
            self._finish(batch_id, proteins, error=f"{type(e).__name__}: {e}")
            return
        await asyncio.to_thread(self.overlay.put_results, self.method, batch_id, records)
        self._finish(batch_id, proteins)
        log.info("%s: batch %s done, %d records", self.method, name, len(records))

    def _finish(self, batch_id: str, proteins: dict[str, str], error: str | None = None) -> None:
        self.overlay.update_batch(batch_id, status="failed" if error else "completed",
                                  finished=time.time(), error=error)
        for h in proteins:
            if self.in_flight.get(h) == batch_id:
                del self.in_flight[h]

    async def close(self) -> None:
        for t in list(self._tasks):
            t.cancel()
        await asyncio.gather(*self._tasks, return_exceptions=True)

    # -- status --------------------------------------------------------------------------------------
    def status_of(self, h: str) -> tuple[str, str | None]:
        if h in self.in_flight:
            return "running", self.in_flight[h]
        if h in self.pending:
            return "pending", None
        return "missing", None

    def info(self) -> dict:
        return {"enabled": self.enabled, "pending": len(self.pending), "in_flight": len(self.in_flight),
                "oldest_pending_s": None if self.pending_since is None else round(time.time() - self.pending_since, 1)}


async def flush_loop(schedulers: dict[str, Scheduler], interval: float) -> None:
    while True:
        await asyncio.sleep(interval)
        for sch in schedulers.values():
            try:
                await sch.flush_if_due()
            except Exception:
                log.exception("%s: flush failed", sch.method)
