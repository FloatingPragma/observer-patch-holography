"""Vary the number of complete extra turns on the same two mounted collars."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
APP = run_path(str(HERE.parents[1] / "blind/acquire.py"))


def acquire(direct):
    access = APP["F"]
    base, ids, _ = access["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    for sites in APP["APP"]["SITES"]:
        pair = (sites[0 if direct else 4], sites[1])
        a, lookup = access["REG"]["register"](base, ids, readers=pair)
        lab = dict(sites=sites, chart={}, runs={})
        cases = (
            (("A30", 24), ("A30", 25), ("U30", 24))
            if direct
            else [("A30", 3 * h) for h in range(11)]
        )
        for name, size in cases:
            key = f"{name}-{size}"
            for reverse in (False, True):
                chart, run = APP["release"](a, lookup, sites, name, size, reverse)
                for u, doors in chart.items():
                    assert lab["chart"].setdefault(u, doors) == doors
                assert lab["runs"].setdefault(key, run) == run
            print(sites[0], key, flush=True)
        yield lab


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in (
        [],
        ["--record"],
        ["--direct"],
        ["--direct", "--record"],
    ):
        raise SystemExit("Enable assertions. Use [--direct] [--record].")
    direct = "--direct" in sys.argv
    raw = json.dumps(
        list(acquire(direct)), sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / ("direct.json.gz" if direct else "books.json.gz")
    if "--record" in sys.argv:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
