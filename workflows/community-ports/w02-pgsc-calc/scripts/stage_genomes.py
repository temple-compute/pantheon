"""Split a pgsc_calc samplesheet into one genotype folder and one meta file per row.

usage: stage_genomes.py --samplesheet CSV --geno DIR --rows DIR
       stage_genomes.py --selftest

Checks the samplesheet as lib/SamplesheetParser.groovy does (one sampleset,
no '_' or 'reference' in its name, at most one row without a chromosome, no
repeated chromosomes), then fetches each row's path_prefix.{pgen,psam,pvar}
(a URL prefix, or a path relative to the samplesheet), preferring
pvar.zst as the pipeline does. Writes geno/<sampleset>_<chrom>/ and
rows/<sampleset>_<chrom> (bash-sourceable: sampleset, chrom). A row without a
chromosome is chrom ALL; a leading "chr" is dropped, as plink does.
"""

import argparse
import csv
import os
import shutil
import sys
import tempfile
import time
import urllib.error
import urllib.request
from pathlib import Path


def fetch(src: str, dest: Path, tries: int = 3) -> bool:
    """Copy src (URL or path) to dest through dest.part; False if it does not exist."""
    part = dest.with_name(dest.name + ".part")
    for attempt in range(1, tries + 1):
        try:
            if "://" in src:
                with urllib.request.urlopen(src, timeout=120) as r, open(part, "wb") as f:
                    shutil.copyfileobj(r, f)
            elif Path(src).is_file():
                shutil.copyfile(src, part)
            else:
                return False
            break
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return False
            if attempt == tries:
                raise
        except OSError:
            if attempt == tries:
                raise
        time.sleep(5 * attempt)
    os.replace(part, dest)
    return True


def check(rows: list[dict]) -> None:
    if not rows:
        sys.exit("samplesheet has no rows")
    samplesets = {r["sampleset"] for r in rows}
    if len(samplesets) > 1:
        sys.exit(f"{len(samplesets)} samplesets detected! Maximum is 1. Check your samplesheet.")
    name = rows[0]["sampleset"]
    if name == "reference" or "_" in name:
        sys.exit("Reserved sampleset name/character detected. DO NOT call your sampleset 'reference' or use underscores ('_') in the name.")
    chroms = [r.get("chrom") or "" for r in rows]
    if chroms.count("") > 1:
        sys.exit(f"{chroms.count('')} missing chromosomes detected! Maximum is 1. Check your samplesheet.")
    if len(set(chroms)) != len(chroms):
        sys.exit("Duplicated chromosome entries detected in samplesheet. Check your samplesheet.")
    for r in rows:
        if r["format"] != "pfile":
            # shortcut: the test route reads plink2 pfiles; PLINK2_VCF and PLINK2_RELABELBIM are not ported.
            sys.exit(f"format {r['format']}: only pfile is supported by this port")


def stage(samplesheet: Path, geno: Path, rows_dir: Path) -> None:
    with open(samplesheet, newline="") as f:
        rows = list(csv.DictReader(f))
    check(rows)
    for d in (geno, rows_dir):
        shutil.rmtree(d, ignore_errors=True)
        d.mkdir(parents=True)
    base = samplesheet.parent
    for r in rows:
        chrom = r["chrom"].replace("chr", "", 1) if r.get("chrom") else "ALL"
        key = f"{r['sampleset']}_{chrom}"
        prefix = r["path_prefix"]
        if "://" not in prefix:
            prefix = str(base / prefix)
        out = geno / key
        out.mkdir()
        stem = Path(prefix).name
        for ext in ("pgen", "psam"):
            if not fetch(f"{prefix}.{ext}", out / f"{stem}.{ext}"):
                sys.exit(f"{prefix}.{ext} not found")
        if not (fetch(f"{prefix}.pvar.zst", out / f"{stem}.pvar.zst") or fetch(f"{prefix}.pvar", out / f"{stem}.pvar")):
            sys.exit(f"{prefix}.pvar(.zst) not found")
        (rows_dir / key).write_text(f"sampleset={r['sampleset']}\nchrom={chrom}\n")


def selftest() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        t = Path(tmp)
        (t / "g").mkdir()
        for ext in ("pgen", "psam", "pvar"):
            (t / "g" / f"x.{ext}").write_text(ext)
        (t / "s.csv").write_text("sampleset,path_prefix,chrom,format\ncineca,g/x,chr22,pfile\n")
        stage(t / "s.csv", t / "geno", t / "rows")
        assert (t / "rows" / "cineca_22").read_text() == "sampleset=cineca\nchrom=22\n"
        assert sorted(p.name for p in (t / "geno" / "cineca_22").iterdir()) == ["x.pgen", "x.psam", "x.pvar"]
        (t / "s.csv").write_text("sampleset,path_prefix,chrom,format\na_b,g/x,,pfile\n")
        try:
            stage(t / "s.csv", t / "geno", t / "rows")
            raise AssertionError("underscore accepted")
        except SystemExit as e:
            assert "Reserved" in str(e)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--samplesheet")
    ap.add_argument("--geno")
    ap.add_argument("--rows")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest()
    else:
        stage(Path(a.samplesheet), Path(a.geno), Path(a.rows))
