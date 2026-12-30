"""Deposit the same work at successively earlier inlets on the intact original guide."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE / "acquire.py"))
native = lab["native"]
WITNESS = 32674353
keys = ("BBB", "2B+U", "2B+D", "3B+W", "3B+T", "3B+TT", "3B+LR")


def acquire(width):
    modes = iter(("pulse", "opposite", "empty", "local"))

    def test(bank, pay):
        mode = next(modes)
        if mode != "empty":
            return None
        trials = {}
        for steps in range(17):
            opening, flight = pay(bank, {native["guide"][-1 - steps]: 1})
            rows = {}
            for key in keys:
                source, prep = pay(opening, lab["lab"]["programs"][key])
                quote = lab["quote"](source, pay, WITNESS)
                _, fresh = pay(source, {lab["PROBE"]: 12})
                rows[key] = [prep, quote, fresh]
            trials[str(steps)] = [flight, rows]
        return trials

    data = native["acquire"](width, {"blank": {}}, inquiry=test, tail=100)
    return data["empty"]["rows"]["blank"][1]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    results = acquire(2)
    assert results == acquire(3)
    path = HERE / "nearby.json.gz"
    raw = json.dumps(results, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("17 starting sites, seven preparations each, checked at both collars.")
