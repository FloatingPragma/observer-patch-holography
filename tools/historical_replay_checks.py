"""Identify frozen checks that run with the December 17 research checkout."""

from hashlib import sha256
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
MANIFEST = Path(__file__).with_suffix(".txt")


def historical_checks() -> dict[str, str]:
    return {
        name: digest
        for digest, name in (line.split("  ", 1) for line in MANIFEST.read_text().splitlines())
    }


def is_frozen(path: Path, checks: dict[str, str]) -> bool:
    resolved = path.resolve()
    if not resolved.is_relative_to(ROOT):
        return False
    name = resolved.relative_to(ROOT).as_posix()
    expected = checks.get(name)
    return expected is not None and sha256(path.read_bytes()).hexdigest() == expected
