"""Run the native three-issue command at one of two adjacent ordinary intakes."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / "books.json.gz"


def acquire():
    # Reuse the original trial unchanged in its own private module namespace.
    # These are its two schedule parameters, otherwise fixed for the old drive.
    turn = run_path(str(HERE.parents[2] / "acquire.py"))
    trial = turn["trial"]
    field = turn["F"]
    base, ids, _ = field["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    (sites,) = (s for s in turn["APP"]["SITES"] if s[0] == 662994)
    lab = dict(sites=sites, chart={}, runs={})
    for tag in ("X", "Y"):
        a, lookup = field["REG"]["register"](
            base, ids, readers=(sites[4 if tag == "X" else 6], sites[1])
        )
        for key, first in (("FS", 38), ("VS", 35)):
            cuts = first, first + 1, first + 2, 128
            for position, reverse in product(cuts[:2], (False, True)):
                trial.__globals__.update(PULSES=(position,), CUTS=cuts)
                chart, record, marks, bills = trial(
                    a, lookup, sites, key + "1", True, reverse, True, False
                )
                for u, v in chart.items():
                    assert lab["chart"].setdefault(u, v) == v
                run = lab["runs"].setdefault(
                    f"{key}{position}", dict(record=record, bills=bills, marks={})
                )
                assert (run["record"], run["bills"]) == (record, bills)
                assert run["marks"].setdefault(tag, marks) == marks
    return lab


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use [--record].")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with ARCHIVE.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(ARCHIVE.read_bytes()) == raw
    print(sha256(raw).hexdigest())
