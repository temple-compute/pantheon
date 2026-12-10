"""Copy one input (URL or local path) into a folder, through a .part file.

usage: fetch.py --src URL_OR_PATH --out DIR
       fetch.py --selftest
"""

import argparse
import os
import shutil
import sys
import tempfile
import time
import urllib.request
from pathlib import Path


def fetch(src: str, out: Path, tries: int = 3) -> Path:
    out.mkdir(parents=True, exist_ok=True)
    dest = out / Path(src.split("?")[0]).name
    part = dest.with_name(dest.name + ".part")
    for attempt in range(1, tries + 1):
        try:
            if "://" in src:
                with urllib.request.urlopen(src, timeout=120) as r, open(part, "wb") as f:
                    shutil.copyfileobj(r, f)
            else:
                shutil.copyfile(src, part)
            break
        except OSError:
            if attempt == tries:
                raise
            time.sleep(5 * attempt)
    os.replace(part, dest)
    return dest


def selftest() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp) / "genome.fna.gz"
        src.write_bytes(b"x" * 10)
        got = fetch(str(src), Path(tmp) / "out")
        assert got.name == "genome.fna.gz" and got.read_bytes() == b"x" * 10
        assert not list((Path(tmp) / "out").glob("*.part"))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--src")
    ap.add_argument("--out")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        selftest()
        sys.exit(0)
    shutil.rmtree(a.out, ignore_errors=True)
    fetch(a.src, Path(a.out))
