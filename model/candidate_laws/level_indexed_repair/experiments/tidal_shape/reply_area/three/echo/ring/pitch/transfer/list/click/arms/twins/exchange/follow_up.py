"""Reacquire the common panel reserved for both later readings."""

from gzip import decompress
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "six.py"))
OUT = HERE / "follow_up.json.gz"
DIGEST = "bb078ea88890e34ee2590ebe6e725ef8950ed7d611c4a87ad9322d391f976e71"
SHIFTS = (1, 5, 12, 18)


def cases():
    return product((False, True), SHIFTS, (0, 1), (0, 1), (110, 114, 115, 116))


def acquire():
    yield from G["acquire"](cases())


def records():
    data = decompress(OUT.read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    rows = json.loads(data)
    assert [tuple(r[:5]) for r in rows] == list(cases())
    if "--native" in sys.argv:
        assert list(acquire()) == rows
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(len(records()), "matched preparations")
