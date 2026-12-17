#!/usr/bin/env python3
"""The frozen predictions keep their original bytes.

``evidence/custody/SHA256SUMS`` lists every custody file. The check compares the folder with the list, confirms that
each file named by the register is in custody, that the page for readers quotes every frozen text word for word, and
that the Bitcoin proofs lead to their blocks.
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CUSTODY = ROOT / "evidence" / "custody"
SUMS = CUSTODY / "SHA256SUMS"
REGISTER = ROOT / "claims" / "frozen_prediction_register.json"
PAGE = ROOT / "docs" / "FROZEN_PREDICTION_LADDER.md"


def contents(folder: Path = CUSTODY) -> dict[str, str]:
    return {p.relative_to(folder).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(folder.rglob("*")) if p.is_file() and p.name not in ("SHA256SUMS", "README.md", ".DS_Store")}


def listed(text: str) -> dict[str, str]:
    return {name: digest for digest, name in (line.split("  ", 1) for line in text.splitlines() if line)}


def named_files(value) -> set[str]:
    """Every custody path the register names."""
    if isinstance(value, dict):
        return set().union(*map(named_files, value.values())) if value else set()
    if isinstance(value, list):
        return set().union(*map(named_files, value)) if value else set()
    return set(re.findall(r"evidence/custody/[\w./-]*\w", value)) if isinstance(value, str) else set()


def misquoted(register: dict, page: str) -> list[str]:
    """Frozen rows whose registered wording the page does not repeat."""
    return [f"{row['id']}: {key} differs from the register in {PAGE.name}" for row in register["rows"]
            if row["status"].startswith("frozen") for key in ("content", "kill_band", "comparison_protocol", "content_sha256")
            if row[key] not in page]


def main() -> int:
    register = json.loads(REGISTER.read_text(encoding="utf-8"))
    have, want = contents(), listed(SUMS.read_text(encoding="utf-8"))
    problems = [f"{name}: {'changed' if name in have and name in want else 'missing' if name in want else 'not listed'}"
                for name in sorted(have.keys() | want.keys()) if have.get(name) != want.get(name)]
    problems += [f"{name}: named by the register and not in custody"
                 for name in sorted(named_files(register))
                 if not (ROOT / name).exists()]
    problems += misquoted(register, PAGE.read_text(encoding="utf-8"))
    print("\n".join(problems) if problems else f"custody: {len(want)} files keep their bytes")
    if problems:
        return 1
    sys.path.insert(0, str(ROOT / "tools"))
    import verify_bitcoin_upgrade_receipt
    audit = verify_bitcoin_upgrade_receipt.verify()
    print(f"custody: {len(audit['proofs'])} upgraded proofs agree with {len(audit['blocks'])} Bitcoin block headers")
    return 0


if __name__ == "__main__":
    sys.exit(main())
