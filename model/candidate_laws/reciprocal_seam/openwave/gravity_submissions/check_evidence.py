"""Verify bounded research receipts, not filing or scientific gates."""
import argparse
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
ROWS = (19, 26, 27, 28)


def check(row):
    manifest = HERE.parent / f"row_{row}" / "submission_preparation" / "EVIDENCE.sha256"
    count = 0
    for line in manifest.read_text().splitlines():
        expected, name = line.split("  ", 1)
        file = (ROOT / name).resolve(strict=True)
        if not file.is_relative_to(ROOT):
            raise ValueError(f"Manifest path outside the source repo: {name}")
        if sha256(file.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Digest mismatch: {name}")
        count += 1
    if not count:
        raise ValueError(f"Empty evidence manifest: {row}")
    print(f"OW-{row}: verified {count} bounded research files")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("row", nargs="*", type=int, choices=ROWS)
    args = parser.parse_args()
    for row in args.row or ROWS:
        check(row)
