"""
Parsers for raw tool output, copied from FuncFinder/scripts so the service runs without that repo.
Keep in step with the originals; rows must match the stacks those scripts build.

  kofam         extract_kofam.read_assignments / scan_tabular      (mapper `output` + tabular/tabular.txt)
  interproscan  extract_interproscan.read_tsv / dash / TSV_COLUMNS (InterProScan 5 TSV)
  signalp6      memloc.read_signalp                                (SignalP 6 prediction_results.txt)
  tmbed         memloc.read_tmbed / tmbed_row                      (TMbed out_format 4)
"""

from __future__ import annotations

import re
from array import array
from pathlib import Path

import pyarrow as pa
import pyarrow.csv as pcsv

# -- kofam -------------------------------------------------------------------------------------------
KO_SEP = re.compile(r"^K\d{5}$")  # the bare-KO line between tblout blocks


def kofam_read_assignments(job_dir: Path) -> dict[str, set[str]]:
    """mapper output -> {hash: {KO, ...}}. A bare hash line means nothing passed threshold."""
    assigned: dict[str, set[str]] = {}
    with open(job_dir / "output") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            kos = assigned.setdefault(parts[0], set())
            if len(parts) > 1 and parts[1]:
                kos.add(parts[1])
    return assigned


def kofam_scan_tabular(job_dir: Path, assigned: dict[str, set[str]]):
    """
    One pass over the concatenated tblout.
    :return: (hash -> every profile score, hash -> (best score, ko), (hash, ko) -> (score, evalue, bias) for
              assigned pairs, n_blocks, n_ok)
    """
    hits: dict[str, array] = {}
    best: dict[str, tuple[float, str]] = {}
    picked: dict[tuple[str, str], tuple[float, float, float]] = {}
    n_blocks = n_ok = 0
    with open(job_dir / "tabular" / "tabular.txt") as fh:
        for line in fh:
            head = line[0]
            if head == "#":
                if line.startswith("# [ok]"):
                    n_ok += 1
                continue
            if head == "\n":
                continue
            if head == "K" and KO_SEP.match(line.rstrip("\n")):
                n_blocks += 1
                continue
            # target(0) acc(1) query(2) acc(3) E-value(4) score(5) bias(6) ...
            f = line.split(None, 7)
            if len(f) < 7:
                continue
            h, ko, score = f[0], f[2], float(f[5])
            arr = hits.get(h)
            if arr is None:
                arr = hits[h] = array("d")
            arr.append(score)
            top = best.get(h)
            if top is None or score > top[0]:
                best[h] = (score, ko)
            kos = assigned.get(h)
            if kos and ko in kos:
                picked[(h, ko)] = (score, float(f[4]), float(f[6]))
    return hits, best, picked, n_blocks, n_ok


def kofam_records(job_dir: Path, job: str, hashes) -> dict[str, dict]:
    """kofam_stack rows (hash, n_hits, best_ko, best_score, second_score, hits, jobs) for the hashes sent."""
    assigned = kofam_read_assignments(job_dir)
    hits, best, picked, n_blocks, n_ok = kofam_scan_tabular(job_dir, assigned)
    if n_blocks != n_ok:
        raise RuntimeError(f"{job}: tabular truncated ({n_ok}/{n_blocks} blocks ok)")
    out = {}
    for h in hashes:
        if h not in assigned:
            continue  # absent from the mapper output: the caller reports it missing
        scores = sorted(hits.get(h, []), reverse=True)
        rows = []
        for ko in sorted(assigned[h]):
            if (h, ko) in picked:
                score, evalue, bias = picked[(h, ko)]
                rows.append({"ko": ko, "score": score, "evalue": evalue, "bias": bias,
                             "rank": 1 + sum(1 for x in scores if x > score)})
        out[h] = {"hash": h, "n_hits": len(scores), "best_ko": best[h][1] if scores else None,
                  "best_score": scores[0] if scores else None,
                  "second_score": scores[1] if len(scores) > 1 else None,
                  "hits": sorted(rows, key=lambda r: r["rank"]), "jobs": [job]}
    return out


# -- interproscan ------------------------------------------------------------------------------------
# InterProScan 5 TSV columns (GO / pathways are '-' unless --goterms / --pathways)
IPR_COLUMNS = ["protein_id", "md5", "length", "analysis", "sig_accession", "sig_description",
               "start", "stop", "evalue", "status", "date", "ipr_accession", "ipr_description",
               "go_terms", "pathways"]


def ipr_read_tsv(path: Path) -> dict[str, list]:
    if path.stat().st_size == 0:
        return {c: [] for c in IPR_COLUMNS}
    t = pcsv.read_csv(path, read_options=pcsv.ReadOptions(autogenerate_column_names=True),
                      parse_options=pcsv.ParseOptions(delimiter="\t", quote_char=False),
                      convert_options=pcsv.ConvertOptions(
                          column_types={f"f{i}": pa.string() for i in range(len(IPR_COLUMNS))}))
    if t.num_columns > len(IPR_COLUMNS) or t.num_columns < 13:
        raise ValueError(f"{path}: {t.num_columns} columns")
    cols = {c: t.column(i).to_pylist() for i, c in enumerate(IPR_COLUMNS[:t.num_columns])}
    for c in IPR_COLUMNS[t.num_columns:]:
        cols[c] = [None] * t.num_rows
    return cols


def dash(v):
    return None if v in (None, "", "-") else v


def interproscan_records(tsv: Path, job: str, hashes) -> dict[str, dict]:
    """interproscan stack rows (hash, n_hits, hits, jobs); a protein with no match gets hits = []."""
    cols = ipr_read_tsv(tsv)
    hits: dict[str, list] = {h: [] for h in hashes}
    for r in zip(*(cols[c] for c in IPR_COLUMNS)):
        r = dict(zip(IPR_COLUMNS, r))
        if r["protein_id"] not in hits:
            continue
        ev = dash(r["evalue"])
        hits[r["protein_id"]].append({
            "analysis": r["analysis"], "sig_accession": r["sig_accession"],
            "sig_description": dash(r["sig_description"]), "start": int(r["start"]), "stop": int(r["stop"]),
            "evalue": None if ev is None else float(ev), "status": r["status"], "date": r["date"],
            "ipr_accession": dash(r["ipr_accession"]), "ipr_description": dash(r["ipr_description"]),
            "go_terms": dash(r["go_terms"]), "pathways": dash(r["pathways"])})
    return {h: {"hash": h, "n_hits": len(v), "hits": v, "jobs": [job]} for h, v in hits.items()}


# -- signalp6 / tmbed --------------------------------------------------------------------------------
SIGNALP_PROBS = ["p_other", "p_sp", "p_lipo", "p_tat", "p_tatlipo", "p_pilin"]
_CS = re.compile(r"CS pos: (\d+)-")
TM_SEGMENT = re.compile("[Hh]+")
STRAND_SEGMENT = re.compile("[Bb]+")


def signalp_records(text: str, job: str) -> dict[str, dict]:
    """prediction_results.txt -> signalp6_stack rows (hash, sp_pred, p_*, sp_prob, sp_cs, jobs)."""
    out = {}
    for line in text.splitlines():
        if line.startswith("#") or not line.strip():
            continue
        f = line.split("\t")
        f += [""] * (2 + len(SIGNALP_PROBS) + 1 - len(f))
        probs = {k: float(v) if v not in ("", None) else None
                 for k, v in zip(SIGNALP_PROBS, f[2:2 + len(SIGNALP_PROBS)])}
        sp = [probs[k] for k in SIGNALP_PROBS[1:] if probs[k] is not None]
        cs = _CS.search(f[2 + len(SIGNALP_PROBS)] or "")
        out[f[0]] = {"hash": f[0], "sp_pred": f[1], **probs, "sp_prob": max(sp) if sp else None,
                     "sp_cs": int(cs.group(1)) if cs else None, "jobs": [job]}
    return out


def tmbed_row(h: str, lab: str) -> dict:
    helices = [(m.start(), m.end()) for m in TM_SEGMENT.finditer(lab)]
    first_io = re.search("[io]", lab)
    last_io = re.search("[io][^io]*$", lab)
    return dict(
        hash=h, length_tm=len(lab), n_helix=len(helices), n_strand=len(STRAND_SEGMENT.findall(lab)),
        tm_sp="S" in lab,
        n_side=first_io.group(0) if first_io else None, c_side=last_io.group(0)[0] if last_io else None,
        first_tm_start=(helices[0][0] if helices else None), last_tm_end=(helices[-1][1] if helices else None),
        labels=lab)


def tmbed_records(text: str, job: str) -> dict[str, dict]:
    """output.pred (3 lines per protein: >id, sequence, labels) -> tmbed_stack rows."""
    lines = text.splitlines()
    out = {}
    for k in range(0, len(lines) - 2, 3):
        row = tmbed_row(lines[k][1:].split()[0], lines[k + 2])
        out[row["hash"]] = {**row, "jobs": [job]}
    return out
