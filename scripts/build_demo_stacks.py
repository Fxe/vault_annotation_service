"""
Build a small demo copy of the annotation stacks for one genome (default: E. coli K-12 MG1655).

  1. protein FASTAs of the genome from MinIO (NCBI protein.faa + the genemark and pyrodigal calls),
     hashed with the vault convention (upper-case, one trailing '*' stripped, sha256)
  2. every stack row whose hash is one of them (row-group min/max stats skip the rest of sorted
     stacks; unsorted ones such as rast/ are scanned in full)
  3. written to <out>/<stack>/proteins_NNNNN.parquet with the same schema, sorted by hash, and
     --rows-per-file rows per part (small on purpose: many parts, many row groups, for tests)

    /opt/env/modelseed/bin/python is needed only for step 1 (MinIO client); run with:
    uv run python scripts/build_demo_stacks.py --hashes-from <faa dir>     # after fetching
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

AQ = Path("/storage/fliu/data/vault/annotation_quality")
OUT = Path("/storage/fliu/data/vault/annotation_quality_demo")
GENOME = "GCF_000005845.2_ASM584v2"
FLAVORS = {"ncbi": "protein.faa.gz", "genemark": "genemark.faa.gz", "pyrodigal": "pyrodigal.faa.gz"}
STACKS = ["proteins", "kofam_stack", "rast", "bakta"]

FETCH = """
import sys
sys.path.insert(0, '/home/fliu/FuncFinder/scripts')
from ncbi_xml import minio_client
c = minio_client()
genome, out, names = sys.argv[1], sys.argv[2], sys.argv[3:]
acc = genome.split('_')[0] + '_' + genome.split('_')[1]
num = acc.split('_')[1].split('.')[0]
folder = f"ncbi/genomes/all/{acc[:3]}/{num[0:3]}/{num[3:6]}/{num[6:9]}/{genome}"
for n in names:
    c.fget_object('biodb', f"{folder}/{genome}_{n}", f"{out}/{genome}_{n}")
    print('fetched', n)
"""


def fetch(genome: str, dest: Path, python: str) -> None:
    dest.mkdir(parents=True, exist_ok=True)
    subprocess.run([python, "-c", FETCH, genome, str(dest), *FLAVORS.values()], check=True)


def read_faa(path: Path) -> dict[str, str]:
    seqs, name, buf = {}, None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def vault_hash(seq: str) -> str:
    s = seq.upper()
    s = s[:-1] if s.endswith("*") else s
    return hashlib.sha256(s.encode()).hexdigest()


def genome_hashes(faa_dir: Path, genome: str) -> dict[str, set[str]]:
    out = {}
    for flavor, suffix in FLAVORS.items():
        out[flavor] = {vault_hash(s) for s in read_faa(faa_dir / f"{genome}_{suffix}").values()}
    return out


def extract(stack_dir: Path, wanted: set[str], workers: int) -> pa.Table:
    lo, hi = min(wanted), max(wanted)
    wanted_arr = pa.array(sorted(wanted), type=pa.string())
    sorted_wanted = sorted(wanted)

    def any_in(a: str, b: str) -> bool:
        from bisect import bisect_left
        k = bisect_left(sorted_wanted, a)
        return k < len(sorted_wanted) and sorted_wanted[k] <= b

    def one_file(path: Path) -> list[pa.Table]:
        pf = pq.ParquetFile(path)
        md = pf.metadata
        i = md.schema.names.index("hash")
        parts = []
        for g in range(md.num_row_groups):
            st = md.row_group(g).column(i).statistics
            if st is not None and st.has_min_max and (st.max < lo or st.min > hi or not any_in(st.min, st.max)):
                continue
            h = pf.read_row_group(g, columns=["hash"]).column("hash")
            if pa.types.is_large_string(h.type):
                h = h.cast(pa.string())
            mask = pc.is_in(h, value_set=wanted_arr)
            if pc.any(mask).as_py():
                parts.append(pf.read_row_group(g).filter(mask))
        return parts

    files = sorted(stack_dir.glob("proteins_*.parquet"))
    with ThreadPoolExecutor(workers) as ex:
        tables = [t for ts in ex.map(one_file, files) for t in ts]
    schema = pq.read_schema(files[0])
    if not tables:
        return schema.empty_table()
    t = pa.concat_tables(tables).cast(schema)
    return t.sort_by("hash")


def write_stack(t: pa.Table, out_dir: Path, rows_per_file: int, row_group_size: int) -> int:
    building = out_dir.parent / f".{out_dir.name}.building"
    shutil.rmtree(building, ignore_errors=True)
    building.mkdir(parents=True)
    n = 0
    for k, start in enumerate(range(0, max(t.num_rows, 1), rows_per_file)):
        part = t.slice(start, rows_per_file)
        pq.write_table(part, building / f"proteins_{k:05d}.parquet", row_group_size=row_group_size,
                       compression="zstd")
        n += 1
    if out_dir.exists():
        shutil.rmtree(out_dir)
    building.rename(out_dir)
    return n


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--genome", default=GENOME, help="NCBI assembly folder name (accession_asmname)")
    p.add_argument("--aq", type=Path, default=AQ)
    p.add_argument("--out", type=Path, default=OUT)
    p.add_argument("--stacks", nargs="+", default=STACKS)
    p.add_argument("--faa-dir", type=Path, required=True, help="where the genome's FASTAs are (or go)")
    p.add_argument("--fetch-python", default="/opt/env/modelseed/bin/python",
                   help="python with the minio client; skip fetching with --no-fetch")
    p.add_argument("--no-fetch", action="store_true")
    p.add_argument("--rows-per-file", type=int, default=1000)
    p.add_argument("--row-group-size", type=int, default=100)
    p.add_argument("--workers", type=int, default=48)
    a = p.parse_args()

    if not a.no_fetch:
        fetch(a.genome, a.faa_dir, a.fetch_python)
    per_flavor = genome_hashes(a.faa_dir, a.genome)
    wanted = set().union(*per_flavor.values())
    print(json.dumps({f: len(h) for f, h in per_flavor.items()} | {"union": len(wanted)}), flush=True)

    a.out.mkdir(parents=True, exist_ok=True)
    report = {"genome": a.genome, "source": str(a.aq), "built": time.strftime("%Y-%m-%dT%H:%M:%S"),
              "rows_per_file": a.rows_per_file, "row_group_size": a.row_group_size,
              "hashes_per_flavor": {f: len(h) for f, h in per_flavor.items()}, "n_hashes": len(wanted),
              "stacks": {}}
    for stack in a.stacks:
        t0 = time.time()
        t = extract(a.aq / stack, wanted, a.workers)
        n_files = write_stack(t, a.out / stack, a.rows_per_file, a.row_group_size)
        hashes = t.column("hash").to_pylist()
        st = {"rows": t.num_rows, "distinct_hashes": len(set(hashes)), "files": n_files,
              "missing_hashes": len(wanted - set(hashes)), "seconds": round(time.time() - t0, 1)}
        report["stacks"][stack] = st
        # same manifest.json file name as the real stacks, describing this demo copy
        (a.out / stack / "manifest.json").write_text(json.dumps(
            {"demo": True, "genome": a.genome, "source": str(a.aq / stack), **st}, indent=1))
        print(stack, json.dumps(st), flush=True)
    (a.out / "demo_manifest.json").write_text(json.dumps(report, indent=1))


if __name__ == "__main__":
    sys.exit(main())
