"""Repeat the original experiment, extending the grant count through sixteen."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    acquire = run_path(str(HERE / "acquire.py"))["acquire"]
    data = acquire(range(9, 17))
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "sixteen.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
