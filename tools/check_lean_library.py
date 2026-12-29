#!/usr/bin/env python3
"""Reject a Lean file that admits a proof, declares an axiom or trusts compiled evaluation.

The build passes over a file that belongs to no library, so the check also requires that the lakefile builds the
folder of every module under Lean/. Beside the library it reads the proofs of the reference repair law and of the
calculations under code/.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

if __package__:
    from .lean_source import CURRENT_PROOF_AREAS, code_view
else:
    from lean_source import CURRENT_PROOF_AREAS, code_view

ROOT = Path(__file__).resolve().parents[1]
LEAN = ROOT / "Lean"
FORBIDDEN = {
    # A constructor or case may be named admit (`| admit …`, `Staged.admit`); the build reports a real admit as sorry.
    "admission": re.compile(r"\bsorry\b|(?<![.|])(?<!\|\s)\badmit\b"),
    "axiom": re.compile(r"^\s*(?:@\[[^\]]*\]\s*)?(?:(?:private|protected|noncomputable|unsafe)\s+)*axiom\s+\S", re.M),
    "compiled evaluation": re.compile(r"\bnative_decide\b"),
}
LIBRARY = re.compile(r"\.submodules `(\w+)")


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


def unbuilt(lean: Path = LEAN) -> list[str]:
    """Modules in a folder that the lakefile does not build."""
    built = set(LIBRARY.findall((lean / "lakefile.lean").read_text(encoding="utf-8")))
    paths = [path.relative_to(lean) for path in lean_files(lean)]
    return [path.as_posix() for path in paths if path.parts[0] not in built | {"lakefile.lean"}]


def main() -> int:
    beside = [p for area in CURRENT_PROOF_AREAS for p in lean_files(ROOT / area)]
    problems = findings(lean_files(LEAN) + beside) + [f"Lean/{name}: no library builds this module" for name in unbuilt()]
    print("\n".join(problems) if problems else "Lean sources: no admission, no axiom, every module built")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
