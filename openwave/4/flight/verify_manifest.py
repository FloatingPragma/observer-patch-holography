"""Verify the active packet from any directory. No writes."""

from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
MANIFEST = HERE / "MANIFEST.sha256"


def entries():
    files = [BASE / n for n in ("PR.md", "README.md")]
    files.extend(
        p
        for p in HERE.rglob("*")
        if p.is_file() and p != MANIFEST and "__pycache__" not in p.parts
    )
    return "".join(
        f"{sha256(p.read_bytes()).hexdigest()}  {p.relative_to(BASE).as_posix()}\n"
        for p in sorted(files)
    )


if __name__ == "__main__":
    actual = entries()
    if actual.encode() != MANIFEST.read_bytes():
        raise SystemExit("active package differs from MANIFEST.sha256")
    print("verified", len(actual.splitlines()), "active files")
