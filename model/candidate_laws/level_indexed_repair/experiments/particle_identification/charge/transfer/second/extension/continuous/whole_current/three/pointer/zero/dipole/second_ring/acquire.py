"""Replay each source on the original openings and with all six source homes occupied."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
p = run_path(str(HERE / "program.py"))
parent = run_path(str(HERE.parent / "acquire.py"))
native = parent["base"]
residents = native["menu"]["residents"]
extras = {u: 1 for u in p["ring"] if u not in residents}
assert len(extras) == 2


def acquire(width):
    def inquire(after, pay):
        result = {}
        for key, program in p["menus"]().items():
            final, old = pay(after, program)
            result[key] = [old, parent["inquire"](final, pay)]
        return result

    return {
        m: x["rows"]
        for m, x in native["acquire"](
            width, {"original": {}, "occupied": extras}, inquiry=inquire, tail=100
        ).items()
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    cases = acquire(2)
    assert cases == acquire(3)
    raw = json.dumps(cases, sort_keys=True, separators=(",", ":")).encode()
    f = HERE / "books.json.gz"
    if sys.argv[1:]:
        with f.open("xb") as target:
            target.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(f.read_bytes()) == raw
    print("Two collars, 128 preparations.")
