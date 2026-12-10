"""Split a speciesabundance samplesheet into one folder per sample.

Each folder, named after the sample id, holds meta.env (id, irida_id,
single_end), the reads under the names Nextflow stages them with, and
reads.txt (fastq_1, then fastq_2). Reads are URLs or local paths (relative
to the samplesheet). Stdlib only.
"""

import argparse
import csv
import os
import re
import shlex
import shutil
import sys
import tempfile
import time
import urllib.request
from pathlib import Path

FASTQ = re.compile(r"^\S+\.f(ast)?q(\.gz)?$")


def sample_ids(rows):
    """meta.id as SpAnce sets it: sanitized sample_name, else sample; repeats get _<sample>."""
    seen, ids = set(), []
    for row in rows:
        irida = row["sample"]
        name = row.get("sample_name") or ""
        sid = re.sub(r"[^A-Za-z0-9_.\-]", "_", name) if name else irida
        while sid in seen:
            sid = f"{sid}_{irida}"
        seen.add(sid)
        ids.append(sid)
    return ids


def validate(rows):
    """The checks assets/schema_input.json makes."""
    for n, row in enumerate(rows, start=2):
        if not re.fullmatch(r"\S+", row.get("sample") or ""):
            sys.exit(f"line {n}: sample must be provided and cannot contain spaces")
        if not FASTQ.match(row.get("fastq_1") or ""):
            sys.exit(f"line {n}: fastq_1 must end in .fq, .fastq, .fq.gz or .fastq.gz")
        if (row.get("fastq_2") or "") and not FASTQ.match(row["fastq_2"]):
            sys.exit(f"line {n}: fastq_2 must end in .fq, .fastq, .fq.gz or .fastq.gz")


def fetch(src, dest, base, tries=3):
    """Copy a URL or a local path to dest through a .part file."""
    part = dest.with_name(dest.name + ".part")
    if "://" in src:
        for attempt in range(tries):
            try:
                with urllib.request.urlopen(src, timeout=120) as r, open(part, "wb") as f:
                    shutil.copyfileobj(r, f)
                break
            except OSError:
                if attempt == tries - 1:
                    raise
                time.sleep(5 * (attempt + 1))
    else:
        shutil.copyfile(base / src, part)
    os.replace(part, dest)


def stage(samplesheet, out):
    samplesheet = Path(samplesheet)
    with open(samplesheet, newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        sys.exit("samplesheet has no rows")
    validate(rows)
    out = Path(out)
    shutil.rmtree(out, ignore_errors=True)
    out.mkdir(parents=True)
    for sid, row in zip(sample_ids(rows), rows):
        d = out / sid
        d.mkdir()
        reads = [r for r in (row["fastq_1"], row.get("fastq_2") or "") if r]
        names = []
        for src in reads:
            name = src.rstrip("/").rsplit("/", 1)[-1]
            fetch(src, d / name, samplesheet.parent)
            names.append(name)
        (d / "reads.txt").write_text("".join(n + "\n" for n in names))
        single = "true" if len(names) == 1 else "false"
        (d / "meta.env").write_text(
            f"id={shlex.quote(sid)}\nirida_id={shlex.quote(row['sample'])}\nsingle_end={single}\n"
        )


def selftest():
    rows = [
        {"sample": "S1", "sample_name": "a b", "fastq_1": "x.fq"},
        {"sample": "S2", "sample_name": "a_b", "fastq_1": "x.fq"},
        {"sample": "S3", "sample_name": "", "fastq_1": "x.fq"},
        {"sample": "S4", "sample_name": "a_b", "fastq_1": "x.fq"},
    ]
    assert sample_ids(rows) == ["a_b", "a_b_S2", "S3", "a_b_S4"], sample_ids(rows)
    with tempfile.TemporaryDirectory() as t:
        t = Path(t)
        (t / "r1.fastq.gz").write_bytes(b"1")
        (t / "r2.fastq.gz").write_bytes(b"2")
        (t / "ss.csv").write_text(
            "sample,sample_name,fastq_1,fastq_2\n"
            "S1,A1,r1.fastq.gz,r2.fastq.gz\nS3,C3,r1.fastq.gz,\n"
        )
        stage(t / "ss.csv", t / "out")
        assert sorted(p.name for p in (t / "out").iterdir()) == ["A1", "C3"]
        assert (t / "out/A1/reads.txt").read_text() == "r1.fastq.gz\nr2.fastq.gz\n"
        assert (t / "out/A1/r2.fastq.gz").read_bytes() == b"2"
        assert "single_end=true" in (t / "out/C3/meta.env").read_text()
        assert "irida_id=S1" in (t / "out/A1/meta.env").read_text()
    print("selftest ok")  # noqa: T201


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--samplesheet")
    p.add_argument("--out")
    p.add_argument("--selftest", action="store_true")
    a = p.parse_args()
    if a.selftest:
        selftest()
    else:
        stage(a.samplesheet, a.out)
