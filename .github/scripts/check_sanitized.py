"""Fail if a workflow.yaml still has un-promoted root inputs (not sanitized).

Mirrors `horus sanitize` idempotency: a sanitized workflow has no root inputs
left, so `find_root_inputs` returns []. A workflow with no top-level `edges:`
block can't be sanitized at all (fan-out/map) and is skipped, not failed.
"""

import sys
import tempfile
from pathlib import Path

import yaml

from horus_runtime.cli import HorusContext
from horus_runtime.core.workflow.base import BaseWorkflow
from horus_runtime.sanitize import SanitizeError, apply_promotions, find_root_inputs


# Managed-node targets need horus-terraform, which is not on PyPI. Targets do
# not change a workflow's root inputs, so load a copy with them set to local.
def load(path: Path) -> BaseWorkflow:
    doc = yaml.safe_load(path.read_text(encoding="utf-8"))
    targets = doc.get("targets") or {}
    managed = [k for k, t in targets.items() if isinstance(t, dict) and t.get("kind") == "terraform"]
    if not managed:
        return BaseWorkflow.from_yaml(path)
    for k in managed:
        targets[k] = {"kind": "local"}
    with tempfile.NamedTemporaryFile("w", suffix=".yaml", dir=path.parent, encoding="utf-8") as tmp:
        yaml.safe_dump(doc, tmp, sort_keys=False)
        tmp.flush()
        return BaseWorkflow.from_yaml(Path(tmp.name))


def status(path: Path) -> str:
    wf = load(path)
    roots, _missing = find_root_inputs(wf)
    if not roots:
        return "clean"
    text = path.read_text(encoding="utf-8")
    try:
        out = apply_promotions(text, roots)
    except SanitizeError:
        return "skip"  # no edges block to extend; nothing to enforce
    return "dirty" if out != text else "clean"


def main(argv: list[str]) -> int:
    ctx = HorusContext.boot()
    dirty: list[Path] = []
    try:
        for arg in argv:
            p = Path(arg)
            s = status(p)
            print(f"{s:5} {p}")
            if s == "dirty":
                dirty.append(p)
    finally:
        ctx.shutdown()
    if dirty:
        print("\nNot sanitized. Run: horus sanitize <file> -o <file> -y")
        for p in dirty:
            print(f"  {p}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
