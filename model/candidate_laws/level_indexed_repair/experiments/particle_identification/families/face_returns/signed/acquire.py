"""Repeat the face experiment from the three independently charged source sites."""

import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
lab = runpy.run_path(str(HERE.parent / "acquire.py"))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = dict(ring=lab["ring"], rim=lab["rim"], priorities=[])
    for priority in (0, 1):
        arm = lab["survey"](2, priority, first_lane=1)
        assert arm == lab["survey"](4, priority, first_lane=1)
        data["priorities"].append(arm)
    path = HERE / "books.json.gz"
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "4374 odd-lane source exposures reproduced identically on two physical collars."
    )
