"""Reacquire the old working windows with W and record the six transfer windows."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def check(create):
    acquire = run_path(str(HERE / "acquire.py"))["acquire"]
    # Keep exactly the four earlier full trials and every new preparation.
    old_gaps = {52: 2, 60: 6}
    data = {}
    for radius in (50, 58, 64, 52, 60):
        for rev in (0, 1):
            for gap in (2, 4, 6):
                for arm in ("three", "first_two", "blank"):
                    key = f"{radius}/{rev}/{gap}/{arm}"
                    if radius in old_gaps and (gap != old_gaps[radius] or arm != "three"):
                        continue
                    data[key] = acquire(radius, rev, gap, arm, extra=(63119, 63112))
        print(radius, len(data), "settled continuations so far", flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "pair.json.gz"
    if create:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    check(bool(sys.argv[1:]))
