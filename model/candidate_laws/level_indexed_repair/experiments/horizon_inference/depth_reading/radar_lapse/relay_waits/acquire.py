"""Repeat the near and corner beacons with a longer emission interval on the same bank."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
native = run_path(str(HERE.parents[1] / "acquire.py"))


def acquire():
    rows = []
    for level in (4, 5):
        opening = native["engine"].prepare(level, stock=1, seed=1477)
        for role, target in (("near", 2), ("corner", 2 * 4 ** (level - 1))):
            for condition in ("prompt", "wait"):
                row = native["contact"](
                    opening,
                    target,
                    condition,
                    native["CYCLES"],
                    question_credits=(9, 105),
                    include_relays=True,
                )
                assert row["caller"]["degree"] == row["responder"]["degree"] == 3
                rows.append(dict(mount=role, **row))
    return rows


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    rows = acquire()
    encoded = json.dumps(rows, separators=(",", ":")).encode()
    path = HERE / "long-period.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(encoded, mtime=0))
    assert gzip.decompress(path.read_bytes()) == encoded
    print(
        "Eight complete-sphere beacon mounts reproduced with a 96-credit emission interval."
    )
