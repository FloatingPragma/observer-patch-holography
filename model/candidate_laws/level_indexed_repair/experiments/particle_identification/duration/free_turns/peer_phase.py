"""Rotate station 221 for two complete turns. Keep both services and all controls."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "peer_pulse.py"))
S = LAB["S"]


def trials():
    for j in range(9):
        for s in range(5):
            for n in range(max(1, j+s), min(13, j+s+2)+1):
                doors = dict(S["mount"](n, j, s, memory=True))
                doors.update({178: 221, 225: 274, 56: 83})
                for start in (270, 176, 178):
                    doors[221] = start
                    yield f"{j}/{s}/{n}/{start}", tuple(doors.items()), 221, 3


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="Create a missing archive.")
    args = parser.parse_args()
    if not __debug__:
        sys.exit("Enable assertions.")
    data = LAB["acquire"](trials)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "peer_phase.json.gz"
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(len(data["cases"]), "openings agree in both orders.", sha256(path.read_bytes()).hexdigest())
