"""Repeat the short commands at both placements with two units at Y."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use [--record].")
    app = run_path(str(HERE.parents[1] / "disturbed/offset/acquire.py"))
    labs = list(app["acquire"](["E301", "E302", "E303"], second_y=True))
    raw = json.dumps(labs, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if "--record" in sys.argv:
        with path.open("xb") as file:
            file.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
