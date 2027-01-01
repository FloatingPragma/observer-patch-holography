"""Buy three issues on copies at the matching stops in the two 4204 intervals."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
OUT = HERE / "nested.json.gz"


def check(record):
    test = run_path(str(HERE / "nested.py"))
    measure = run_path(str(HERE / "prices.py"))["measure"]
    row = test["load"]("visits/books")
    stops = test["STOPS"]
    bills = measure(row, stops, False)
    assert bills == measure(row, stops, True)
    test["purchases"](bills)
    raw = json.dumps(bills, sort_keys=True, separators=(",", ":")).encode()
    print(sha256(raw).hexdigest())
    if record:
        with OUT.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(OUT.read_bytes())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Pass --record to save.")
    check(bool(sys.argv[1:]))
