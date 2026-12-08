"""The barrier rule from TASK.md, with the mock runner."""

import asyncio

from conftest import make_seqs

from vault_annotation.overlay import Overlay
from vault_annotation.runners import MockRunner
from vault_annotation.scheduler import ProteinInput, Scheduler
from vault_annotation.stacks import Vault


def sched(settings, method="kofam"):
    vault = Vault(settings.aq_root, settings.index_dir)
    ov = Overlay(settings.overlay_db)
    return Scheduler(method, vault, ov, MockRunner(method, settings.mock_delay_s), settings), ov


def inputs(seqs):
    return [ProteinInput(sequence=s) for s in seqs]


async def test_two_users_overlap_never_sent_twice(settings):
    """User A sends 4000, user B 5000, 3500 shared: each protein goes out exactly once, whoever is first."""
    s, ov = sched(settings)
    seqs = make_seqs(5500, 7)
    a, b = seqs[:4000], seqs[500:5500]
    ra, rb = await asyncio.gather(s.submit(inputs(a)), s.submit(inputs(b)))
    sent = [h for batch in s.runner.sent for h in batch]
    assert len(sent) == len(set(sent)), "a protein was sent twice"
    # either request may reach the barrier first; the first queues all of its proteins and launches them
    first, second = (ra, rb) if ra.launched else (rb, ra)
    overlap = 3500
    assert len(first.launched) == 1 and first.counts["queued"] == first.counts["total"]
    assert first.counts["joined"] == 0 and first.counts["annotated"] == 0
    # the second joins the overlap already in flight and queues only its own new proteins
    assert second.counts["joined"] == overlap
    assert second.counts["queued"] == second.counts["total"] - overlap
    if second.counts["queued"] < settings.batch_threshold:
        assert second.launched == [] and len(s.pending) == second.counts["queued"]
    await s.close()


async def test_already_annotated_not_queued(settings, vault):
    s, _ = sched(settings)
    r = await s.submit([ProteinInput(hash=h) for h in vault["hashes"][250:350]])
    # 250-299 are in kofam_stack; 300-349 are known proteins whose sequences come from proteins/
    assert r.counts["annotated"] == 50 and r.counts["queued"] == 50
    assert set(s.pending) == set(vault["hashes"][300:350])
    await s.close()


async def test_timeout_flushes_whole_stack(settings):
    settings.max_wait_s = 0.3
    s, ov = sched(settings)
    r = await s.submit(inputs(make_seqs(10, 3)))
    assert r.launched == [] and len(s.pending) == 10
    assert await s.flush_if_due() is None  # not due yet
    await asyncio.sleep(0.35)
    bid = await s.flush_if_due()
    assert bid and not s.pending and len(s.runner.sent[0]) == 10
    await asyncio.sleep(settings.mock_delay_s + 0.2)
    assert ov.batch(bid)["status"] == "completed" and not s.in_flight
    # results are now served from the overlay: a second request finds them annotated
    r2 = await s.submit(inputs(make_seqs(10, 3)))
    assert r2.counts["annotated"] == 10
    await s.close()


async def test_rejections(settings):
    s, _ = sched(settings, "interproscan")  # standard amino acids only
    r = await s.submit([ProteinInput(sequence="MKXV"), ProteinInput(hash="0" * 64),
                        ProteinInput(sequence="MKV", hash="f" * 64), ProteinInput(hash="nope")])
    assert r.counts["rejected"] == 4 and r.counts["queued"] == 0
    await s.close()


async def test_restart_restores_pending(settings):
    s, ov = sched(settings)
    await s.submit(inputs(make_seqs(20, 9)))
    await s.close()
    s2 = Scheduler("kofam", s.vault, ov, MockRunner("kofam"), settings)
    s2.restore()
    assert list(s2.pending) == list(s.pending) and s2.pending_since == s.pending_since


async def test_disabled_keeps_pending_until_enabled(settings):
    settings.max_wait_s = 0
    s, _ = sched(settings)
    await s.submit(inputs(make_seqs(5, 11)))
    s.enabled = False
    assert await s.flush_if_due() is None and len(s.pending) == 5  # nothing launches while off
    s.enabled = True
    assert await s.flush_if_due() and not s.pending
    await s.close()


def test_routing_is_configurable(settings):
    from vault_annotation.runners import CeleryRunner
    settings.queues = {"signalp6": "signalp6_kg01"}
    settings.tasks = {"signalp6": "signalp6_kg01.run"}
    r = CeleryRunner("signalp6", settings)
    assert (r.queue, r.task, r.get_task, r.delete_task) == (
        "signalp6_kg01", "signalp6_kg01.run", "signalp6_kg01.get_result", "signalp6_kg01.delete")
    k = CeleryRunner("kofam", settings)
    assert (k.queue, k.task) == ("kofam_scan", "kofam_scan.exec_annotation")
