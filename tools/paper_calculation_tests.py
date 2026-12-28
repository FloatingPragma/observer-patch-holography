#!/usr/bin/env python3
"""List the tests of the calculations that a current paper cites.

A paper cites a calculation with \\coderef{path}, a path under code/. For a cited Python file the tests are the
test files beside it, or in its tests/ folder, that name its module. For a cited README, receipt or data file they are
every test file in that folder and its tests/ folder. When a cited folder holds no test file, the parent folder is
read the same way. CI runs exactly these tests; the other tests under code/ stay in the tree and run locally.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CODE = ROOT / "code"
SOURCES = ("paper/*.tex", "paper/tex_fragments/*.tex", "flagship/*.tex", "extra/*.tex", "cosmology/*.tex")
CODEREF = re.compile(r"\\coderef\{([^}]+)\}")


def cited(root: Path = ROOT) -> list[str]:
    paths = {m.group(1) for pattern in SOURCES for tex in root.glob(pattern)
             for m in CODEREF.finditer(tex.read_text(encoding="utf-8", errors="ignore"))}
    return sorted(paths)


def test_files(code: Path = CODE) -> list[Path]:
    return sorted(set(code.rglob("test_*.py")) | set(code.rglob("*_test.py")))


def selection(root: Path = ROOT) -> list[Path]:
    code = root / "code"
    tests = test_files(code)
    near = lambda folder: [t for t in tests if t.parent in (folder, folder / "tests")]
    chosen: set[Path] = set()
    for ref in cited(root):
        path = code / ref
        if not path.exists():
            continue
        candidates = near(path.parent)
        if not candidates and path.parent.parent != code:
            candidates = near(path.parent.parent)
        if path.suffix == ".py":
            name = re.compile(rf"\b{re.escape(path.stem)}\b")
            candidates = [t for t in candidates if name.search(t.read_text(encoding="utf-8", errors="ignore"))]
        chosen.update(candidates)
    return sorted(chosen)


def main() -> int:
    chosen = selection()
    if not chosen:
        print("no cited calculation has a test", file=sys.stderr)
        return 1
    print("\n".join(str(t.relative_to(ROOT)) for t in chosen))
    return 0


if __name__ == "__main__":
    sys.exit(main())
