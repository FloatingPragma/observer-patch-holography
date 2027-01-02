"""Directly repeat the strongest single-batch example on the whole menu."""

from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
PLANS = {"before": (1, 2), "after": (1, 2, 27)}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once.")
    out = HERE / "within.json.gz"
    encode = LAB["PEER"]["encode"]
    raw = encode(LAB["capture"](10, False, PLANS))
    assert raw == encode(LAB["capture"](14, True, PLANS))
    if sys.argv[1:] and not out.exists():
        with out.open("xb") as file:
            file.write(compress(raw, mtime=0))
    assert decompress(out.read_bytes()) == raw
    print(len(raw), len(out.read_bytes()), sha256(raw).hexdigest())
