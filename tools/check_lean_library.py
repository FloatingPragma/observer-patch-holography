#!/usr/bin/env python3
"""Reject a Lean file that admits a proof, declares an axiom or trusts compiled evaluation.

The build would also accept a module nobody imports, so the check requires that a library root reaches every
module under Lean/.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

if __package__:
    from .lean_source import code_view
else:
    from lean_source import code_view

ROOT = Path(__file__).resolve().parents[1]
LEAN = ROOT / "Lean"
FORBIDDEN = {
    "admission": re.compile(r"\b(sorry|admit)\b"),
    "axiom": re.compile(r"^\s*(?:@\[[^\]]*\]\s*)?(?:(?:private|protected|noncomputable|unsafe)\s+)*axiom\s+\S", re.M),
    "compiled evaluation": re.compile(r"\bnative_decide\b"),
}
IMPORT = re.compile(r"^\s*(?:public\s+)?import\s+([\w.']+)", re.M)


def lean_files(root: Path) -> list[Path]:
    return sorted(p for p in root.rglob("*.lean") if ".lake" not in p.parts)


def findings(files: list[Path], root: Path = ROOT) -> list[str]:
    found = []
    for path in files:
        code = code_view(path.read_text(encoding="utf-8"))
        for kind, pattern in FORBIDDEN.items():
            for match in pattern.finditer(code):
                line = code.count("\n", 0, match.start()) + 1
                found.append(f"{path.relative_to(root)}:{line}: {kind}")
    return found


def unreached(lean: Path = LEAN) -> list[str]:
    """Modules that no library root in the lakefile builds."""
    modules = {}
    for path in lean_files(lean):
        modules[".".join(path.relative_to(lean).with_suffix("").parts)] = path
    lakefile = (lean / "lakefile.lean").read_text(encoding="utf-8")
    queue = [name for name in re.findall(r"`([\w.]+)", lakefile)]
    seen = set()
    while queue:
        name = queue.pop()
        if name in seen or name not in modules:
            continue
        seen.add(name)
        queue += IMPORT.findall(code_view(modules[name].read_text(encoding="utf-8")))
    return sorted(set(modules) - seen - {"lakefile"})


def main() -> int:
    beside = [p for area in ("model", "code", "openwave") for p in lean_files(ROOT / area)]
    problems = findings(lean_files(LEAN) + beside) + [f"{name}: no library builds this module" for name in unreached()]
    print("\n".join(problems) if problems else "Lean sources: no admission, no axiom, every module built")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
