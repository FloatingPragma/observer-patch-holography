"""Independently prepared controls with the same number of paid contacts to capture."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
REG = run_path(str(HERE / "region.py"))
DONORS = [1838, 1624, 2022, 500, 1818, 496, 1760, 6086, 5734]
LENGTHS = [106] * 3 + [154] * 3 + [408] * 3


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    payload = json.dumps(
        REG["collect"](DONORS, LENGTHS), sort_keys=True, separators=(",", ":")
    ).encode()
    archive = HERE / "triples.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as stream:
            stream.write(gzip.compress(payload, mtime=0))
    assert payload == gzip.decompress(archive.read_bytes())
