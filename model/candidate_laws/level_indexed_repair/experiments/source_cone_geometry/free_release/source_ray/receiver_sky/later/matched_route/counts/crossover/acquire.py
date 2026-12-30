"""Run reversible source changes between complete echoes on the same two clocks."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SETTINGS = {
    "vacant-occupied-vacant": {2: (0, 1), 107: (1, -1), 212: (-1, 1)},
    "occupied-vacant-occupied": {2: (1, 0), 107: (-1, 1), 212: (1, -1)},
    "parked": {2: (0, 1)},
}


def acquire(repark=False):
    mount = run_path(str(HERE.parent / "transfer/acquire.py"))
    programs = {
        name: {"base": "blank", "switches": switches, "active": True}
        for name, switches in (
            {
                "reparked": {
                    2: (0, 1),
                    106: (0, -1),
                    107: (0, 1),
                    211: (0, -1),
                    212: (0, 1),
                }
            }
            if repark
            else SETTINGS
        ).items()
    }
    return {
        str(width): mount["capture"](
            width, programs, requests=tuple(range(3, 304, 15)), end_mark=313
        )
        for width in (14, 18)
    }


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--repark"}:
        raise SystemExit("Enable assertions.")
    repark = "--repark" in sys.argv
    data = json.dumps(acquire(repark), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / ("reparked.json.gz" if repark else "books.json.gz")
    if "--record" in sys.argv:
        with target.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(target.read_bytes()) == data
    print("Both collars reproduce the source protocol.", target.name)
