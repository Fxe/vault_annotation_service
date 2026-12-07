import numpy as np
import pytest

from vault_annotation.hashing import normalize, protein_hash
from vault_annotation.index import build, hash_prefixes
from vault_annotation.stacks import IndexRequired, StackReader


def test_hash_convention():
    assert normalize("mkv*") == "MKV"
    assert normalize("MK*V*") == "MK*V"  # only one trailing '*' is stripped; internal kept
    assert protein_hash("mkv*") == protein_hash("MKV")


def test_hash_prefixes():
    h = protein_hash("MKV")
    keys, ok = hash_prefixes([h, "gene_1", None, "z" * 64])
    assert ok.tolist() == [True, False, False, False]
    assert keys[0] == np.uint64(int(h[:16], 16))


def test_stats_fallback_sorted(vault, settings):
    r = StackReader("kofam_stack", vault["aq"], settings.index_dir)
    assert r.index is None
    hs = vault["hashes"]
    assert r.present(hs[250:350]) == set(hs[250:300])
    got = r.get([hs[0], hs[400]])
    assert list(got) == [hs[0]] and got[hs[0]][0]["best_ko"] == "K00001"


def test_unsorted_needs_index(vault, settings):
    r = StackReader("rast", vault["aq"], settings.index_dir)
    with pytest.raises(IndexRequired):
        r.present(vault["hashes"][:5])
    meta = build("rast", vault["aq"], settings.index_dir, workers=2)
    assert meta["n_keys"] == 100
    r.reload()
    hs = vault["hashes"]
    assert r.present(hs[90:110]) == set(hs[90:100])
    got = r.get([hs[5], hs[99], hs[300]])
    assert {h: v[0]["function"] for h, v in got.items()} == {hs[5]: "role 5", hs[99]: "role 99"}


def test_index_matches_fallback_and_skips_non_hash(vault, settings):
    meta = build("kofam_stack", vault["aq"], settings.index_dir, workers=2)
    assert meta["n_keys"] == 300 and meta["n_skipped_non_hash"] == 1
    r = StackReader("kofam_stack", vault["aq"], settings.index_dir)
    assert r.index is not None and not r.index.stale
    hs = vault["hashes"]
    assert r.present(hs) == set(hs[:300])
    assert set(r.get(hs[295:305])) == set(hs[295:300])
