"""Clock both source histories after exactly two earlier fork jobs."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE.parent / "clocked.py"))


def acquire():
    panels = {}
    for w in (14, 18):
        box = RIG["NATIVE"]["acquire"](w, 0, timed=RIG["measure"], timed_after_two=True)
        for sources in box["trials"].values():
            for source in sources.values():
                for row in source["trials"].values():
                    del row["survey"]
        panels[str(w)] = box
    return panels


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions enabled, optionally with --record.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "clocked.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print("Two-job clocks reproduced on both mounts and source preparations.")
