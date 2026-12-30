#!/usr/bin/env python3
"""Hygiene, math-delimiter, leak, and issue-body format checker for PC-841.

Refuses -O / PYTHONOPTIMIZE.
"""
from __future__ import annotations

import os
import re
import sys
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("ERROR: refusing to run under -O or PYTHONOPTIMIZE\n")
    sys.exit(2)

ROOT = Path(__file__).resolve().parent.parent
LEAK_PATTERNS = [
    r"/pscratch/",
    r"/global/homes/",
    r"/global/u1/",
    r"answer_keys/",
    r"private_cache",
    r"OPENAI_API_KEY",
    r"GITHUB_TOKEN",
    r"ghp_[A-Za-z0-9]{20,}",
]
FORBIDDEN_EXTS = {".pdf", ".tex", ".bib", ".aux", ".dvi"}


def check_math_balanced(text: str, label: str) -> None:
    # Strip fenced code blocks and inline code spans before counting $ / $$
    cleaned = re.sub(r"```.*?```", "", text, flags=re.S)
    cleaned = re.sub(r"`[^`\n]*`", "", cleaned)
    # Remove escaped \$
    cleaned = cleaned.replace(r"\$", "")
    dd_count = cleaned.count("$$")
    assert dd_count % 2 == 0, f"{label}: unbalanced $$ ({dd_count})"
    no_dd = cleaned.replace("$$", "")
    d_count = no_dd.count("$")
    assert d_count % 2 == 0, f"{label}: unbalanced $ ({d_count})"
    assert "> ```math" not in text, f"{label}: forbidden '> ```math' blockquote"


def check_issue_body(path: Path) -> None:
    text = path.read_text()
    check_math_balanced(text, str(path.name))
    lines = text.splitlines()
    h3 = [l for l in lines if l.startswith("### ")]
    h4 = [l for l in lines if l.startswith("#### ")]
    assert len(h3) == 18, f"{path.name}: expected exactly 18 '### ' headers, got {len(h3)}: {h3}"
    assert len(h4) == 0, f"{path.name}: forbidden nested #### header: {h4}"
    # Check no nested ### inside code blocks or indented ###
    in_fence = False
    for ln in lines:
        if ln.startswith("```"):
            in_fence = not in_fence
            continue
        if in_fence and re.match(r"^\s*#{3,4}\s", ln):
            raise AssertionError(f"{path.name}: nested header inside fence: {ln}")
        if re.match(r"^\s+###", ln):
            raise AssertionError(f"{path.name}: indented nested ### header: {ln}")
    print(f"ISSUE BODY OK | h3={len(h3)}, h4={len(h4)}, balanced math")


def main() -> None:
    pyc_count = 0
    leak_hits = 0
    forbidden_files = []
    for dirpath, dirnames, filenames in os.walk(ROOT):
        if ".git" in dirnames:
            dirnames.remove(".git")
        for fn in filenames:
            p = Path(dirpath) / fn
            if p.suffix in (".pyc", ".pyo") or "__pycache__" in p.parts:
                pyc_count += 1
            if p.suffix.lower() in FORBIDDEN_EXTS:
                forbidden_files.append(p.relative_to(ROOT).as_posix())
            if p.name == "check_hygiene.py":
                continue
            if p.suffix in (".md", ".py", ".cpp", ".sh", ".json", ".jsonl", ".txt") or p.name in (".gitignore", "LICENSE"):
                txt = p.read_text(errors="ignore")
                for pat in LEAK_PATTERNS:
                    if re.search(pat, txt):
                        sys.stderr.write(f"LEAK HIT [{pat}] in {p.relative_to(ROOT)}\n")
                        leak_hits += 1
                if p.suffix == ".md":
                    check_math_balanced(txt, p.relative_to(ROOT).as_posix())

    assert pyc_count == 0, f"PYC_COUNT={pyc_count}"
    assert leak_hits == 0, f"LEAK_HITS={leak_hits}"
    assert not forbidden_files, f"Forbidden redistributed files: {forbidden_files}"

    if len(sys.argv) > 1 and sys.argv[1] == "--issue-body":
        check_issue_body(Path(sys.argv[2]))

    print(f"HYGIENE OK | PYC_COUNT={pyc_count} LEAK_HITS={leak_hits} FORBIDDEN_FILES=0")


if __name__ == "__main__":
    main()
