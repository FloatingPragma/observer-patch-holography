"""Repeat all source-reversal trials with the fourth commissioning payment at 3035."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
from unittest.mock import patch


HERE = Path(__file__).resolve().parent
ORIGINAL = run_path(str(HERE.parent / "acquire.py"))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a new archive.")
    # The parent experiment uses SPARE only for the commissioned fourth
    # purchase and its reservation. Every original run and control is repeated.
    with patch.dict(ORIGINAL["setup"].__globals__, {"SPARE": 3035}):
        data = ORIGINAL["capture"]()
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:] and not file.exists():
        with file.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(file.read_bytes())
    print("All 16 relocated-buyer trials agree on both service enumerations.")
