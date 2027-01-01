"""Acquire or verify both balanced walks on both physical mountings."""

from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
DESIGN = run_path(str(HERE / "design.py"))
PACK = run_path(str(DESIGN["CLOCK"] / "run_later.py"))["pack"]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record writes missing archives.")
    for name, pairs in DESIGN["preparations"]().items():
        path = HERE / (name + ".json.gz")
        raw = PACK(pairs)
        if sys.argv[1:]:
            with path.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert decompress(path.read_bytes()) == raw
        print(name, sha256(raw).hexdigest(), flush=True)
