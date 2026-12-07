import time

from conftest import make_seqs
from fastapi.testclient import TestClient

from vault_annotation.app import create_app
from vault_annotation.index import build


def client(settings):
    return TestClient(create_app(settings))


def test_protein_and_annotations(settings, vault):
    build("rast", vault["aq"], settings.index_dir, workers=2)
    h = vault["hashes"][0]
    with client(settings) as c:
        r = c.get(f"/api/v1/proteins/{h}")
        assert r.status_code == 200 and r.json()["sequence"] == vault["seqs"][0]
        assert c.get("/api/v1/proteins/" + "0" * 64).status_code == 404
        assert c.get("/api/v1/proteins/xyz").status_code == 422
        a = c.get(f"/api/v1/proteins/{h}/annotations").json()["annotations"]
        assert a["kofam"]["status"] == "annotated" and a["rast"]["status"] == "annotated"
        assert a["bakta"]["status"] == "missing"
        k = c.get(f"/api/v1/proteins/{h}/annotations/kofam").json()
        assert k["source"] == "stack" and k["record"]["best_ko"] == "K00001"
        assert c.get(f"/api/v1/proteins/{h}/annotations/bakta").status_code == 404
        assert c.get(f"/api/v1/proteins/{h}/annotations/nope").status_code == 404


def test_run_then_collect(settings, vault):
    settings.max_wait_s = 0.2
    seqs = make_seqs(5, 42)
    with client(settings) as c:
        r = c.post("/api/v1/proteins/annotations/kofam/run",
                   json={"proteins": [{"sequence": s} for s in seqs] + [{"hash": vault["hashes"][0]}]})
        assert r.status_code == 202
        job = r.json()
        assert job["counts"]["queued"] == 5 and job["counts"]["annotated"] == 1
        h = c.get(f"/api/v1/jobs/{job['job_id']}").json()
        assert h["status"] == "running"
        from vault_annotation.hashing import protein_hash
        ph = protein_hash(seqs[0])
        assert c.get(f"/api/v1/proteins/{ph}/annotations/kofam").status_code == 202
        deadline = time.time() + 5
        while time.time() < deadline:
            j = c.get(f"/api/v1/jobs/{job['job_id']}?include_hashes=true").json()
            if j["status"] != "running":
                break
            time.sleep(0.1)
        assert j["status"] == "completed" and j["progress"]["finished"] == 5
        got = c.get(f"/api/v1/proteins/{ph}/annotations/kofam").json()
        assert got["source"] == "service" and got["record"]["mock"]
        # per-protein run endpoint: already annotated now
        one = c.post(f"/api/v1/proteins/{ph}/annotations/kofam/run").json()
        assert one["counts"]["annotated"] == 1
        assert c.post(f"/api/v1/proteins/{ph}/annotations/rast/run").status_code == 501


def test_cors(settings):
    with client(settings) as c:
        r = c.options("/health", headers={"Origin": "http://x", "Access-Control-Request-Method": "GET"})
        assert r.headers.get("access-control-allow-origin") in ("*", "http://x")


def test_disabled_method(settings, vault):
    """signalp6 is runnable but off by default: reads work, /run is refused with 503."""
    assert "signalp6" not in settings.enabled
    h = vault["hashes"][0]
    with client(settings) as c:
        r = c.post(f"/api/v1/proteins/{h}/annotations/signalp6/run")
        assert r.status_code == 503 and "disabled" in r.json()["detail"]
        assert c.get(f"/api/v1/proteins/{h}/annotations/signalp6").status_code == 404  # read path still answers
        assert c.post(f"/api/v1/proteins/{h}/annotations/kofam/run").status_code == 202
        health = c.get("/health").json()
        assert health["enabled_methods"] == ["bakta", "interproscan", "kofam"]
        assert health["schedulers"]["signalp6"]["enabled"] is False


def test_enable_signalp6(settings, vault):
    settings.enabled_methods = "kofam,signalp6"
    with client(settings) as c:
        assert c.post(f"/api/v1/proteins/{vault['hashes'][0]}/annotations/signalp6/run").status_code == 202
        assert c.post(f"/api/v1/proteins/{vault['hashes'][0]}/annotations/bakta/run").status_code == 503
