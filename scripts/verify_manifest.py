#!/usr/bin/env python3
"""Generate or verify SHA-256 manifest.json for PC-841 repository.

Refuses -O / PYTHONOPTIMIZE.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("ERROR: refusing to run under -O or PYTHONOPTIMIZE\n")
    sys.exit(2)

ROOT = Path(__file__).resolve().parent.parent
MANIFEST = ROOT / "manifest.json"
EXCLUDE_DIRS = {".git", "__pycache__"}
EXCLUDE_FILES = {"manifest.json", "cpp/crosscheck", "cpp/crosscheck_tmp"}
EXCLUDE_SUFFIXES = {".pyc", ".pyo"}


def collect_files() -> list[Path]:
    files = []
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = sorted(d for d in dirnames if d not in EXCLUDE_DIRS)
        for fn in sorted(filenames):
            p = Path(dirpath) / fn
            rel = p.relative_to(ROOT).as_posix()
            if rel in EXCLUDE_FILES or p.suffix in EXCLUDE_SUFFIXES:
                continue
            files.append(p)
    return sorted(files, key=lambda p: p.relative_to(ROOT).as_posix())


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    mode = sys.argv[1] if len(sys.argv) > 1 else "verify"
    if mode == "generate":
        entries = {p.relative_to(ROOT).as_posix(): sha256_file(p) for p in collect_files()}
        MANIFEST.write_text(json.dumps({"algorithm": "sha256", "count": len(entries), "files": entries}, indent=2, sort_keys=True) + "\n")
        print(f"MANIFEST GENERATED | files={len(entries)}")
        return
    if mode != "verify":
        sys.stderr.write(f"Unknown mode: {mode}\n")
        sys.exit(1)
    assert MANIFEST.exists(), "manifest.json missing"
    data = json.loads(MANIFEST.read_text())
    expected: dict[str, str] = data["files"]
    actual_paths = {p.relative_to(ROOT).as_posix(): p for p in collect_files()}
    extra = sorted(set(actual_paths) - set(expected))
    missing = sorted(set(expected) - set(actual_paths))
    mismatched = []
    for rel, exp_h in sorted(expected.items()):
        if rel in actual_paths:
            got_h = sha256_file(actual_paths[rel])
            if got_h != exp_h:
                mismatched.append((rel, exp_h, got_h))
    assert not extra, f"Unexpected files not in manifest: {extra}"
    assert not missing, f"Missing files listed in manifest: {missing}"
    assert not mismatched, f"SHA-256 mismatch: {mismatched}"
    print(f"MANIFEST OK | verified={len(expected)} files")


if __name__ == "__main__":
    main()
