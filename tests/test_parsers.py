"""Tool-output parsers on tiny fixtures (real-format lines)."""

from vault_annotation import parsers

H1, H2, H3 = "a" * 64, "b" * 64, "c" * 64


def test_kofam(tmp_path):
    (tmp_path / "tabular").mkdir()
    (tmp_path / "output").write_text(f"{H1}\tK00001\n{H2}\n")
    (tmp_path / "tabular/tabular.txt").write_text(
        "# hmmsearch\nK00001\n"
        f"{H1} - K00001 - 1e-50 200.0 0.1 rest\n"
        f"{H2} - K00001 - 1e-2 10.0 0.0 rest\n"
        "# [ok]\nK00002\n"
        f"{H1} - K00002 - 1e-60 250.0 0.2 rest\n"
        "# [ok]\n")
    r = parsers.kofam_records(tmp_path, "job1", [H1, H2, H3])
    assert set(r) == {H1, H2}  # H3 absent from the output: reported missing by the runner
    assert r[H1]["best_ko"] == "K00002" and r[H1]["n_hits"] == 2 and r[H1]["second_score"] == 200.0
    assert r[H1]["hits"] == [{"ko": "K00001", "score": 200.0, "evalue": 1e-50, "bias": 0.1, "rank": 2}]
    assert r[H2]["hits"] == [] and r[H2]["n_hits"] == 1  # scanned, nothing above threshold


def test_interproscan(tmp_path):
    tsv = tmp_path / "output.tsv"
    tsv.write_text(f"{H1}\tmd5\t120\tPfam\tPF00001\tdesc\t3\t90\t1.2E-10\tT\t01-01-2026\tIPR000001\tipr desc\t-\t-\n")
    r = parsers.interproscan_records(tsv, "job1", [H1, H2])
    assert r[H2] == {"hash": H2, "n_hits": 0, "hits": [], "jobs": ["job1"]}
    hit = r[H1]["hits"][0]
    assert (hit["sig_accession"], hit["start"], hit["evalue"], hit["go_terms"]) == ("PF00001", 3, 1.2e-10, None)


def test_signalp():
    text = ("# SignalP-6.0\n# ID\tPrediction\tOTHER\tSP(Sec/SPI)\tLIPO\tTAT\tTATLIPO\tPILIN\tCS Position\n"
            f"{H1}\tSP\t0.01\t0.95\t0.02\t0.01\t0.005\t0.005\tCS pos: 22-23. Pr: 0.9\n"
            f"{H2}\tOTHER\t1.0\t0.0\t0.0\t0.0\t0.0\t0.0\t\n")
    r = parsers.signalp_records(text, "job1")
    assert r[H1]["sp_pred"] == "SP" and r[H1]["sp_prob"] == 0.95 and r[H1]["sp_cs"] == 22
    assert r[H2]["sp_cs"] is None and r[H2]["p_other"] == 1.0


def test_tmbed():
    text = f">{H1}\nMKVLAAAAAAAAAAAA\nSSSiiiHHHHHHoooo\n"
    r = parsers.tmbed_records(text, "job1")[H1]
    assert (r["n_helix"], r["tm_sp"], r["n_side"], r["c_side"], r["first_tm_start"], r["last_tm_end"]) == \
        (1, True, "i", "o", 6, 12)
