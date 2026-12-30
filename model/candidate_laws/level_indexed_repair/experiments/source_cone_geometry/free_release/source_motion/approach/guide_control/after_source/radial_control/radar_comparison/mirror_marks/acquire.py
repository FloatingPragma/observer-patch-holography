"""Add a second and third motor to time the two native reflectors."""

from functools import partial
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))


def pilots(landmarks, register):
    c, p, y, f, o = landmarks
    suffixes = (788049, 788063) if p == 12 else (788056, 788146)
    homes = []
    for station, suffix in zip((f, o), suffixes, strict=True):
        (driver,) = [h for h in register(station)["doors"] if h % 10**6 == suffix]
        assert station in register(driver)["doors"]
        homes.append(driver)
    return homes


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. --record creates a missing archive.")
    panel = {
        w: LAB["acquire"](w, timed=partial(LAB["measure"], mirrors=pilots))
        for w in (14, 18)
    }
    raw = json.dumps(panel, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "clocked.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All three motors and both reflectors reproduce on both collars.")
