"""Challenge both calibrated clocks on a single parked P cut."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
P, Y = A["P"], A["Y"]
DOSES = {
    "empty": (),
    "three-P": ((P, 3),),
    "eight-Y": ((Y, 8),),
    "414-P": ((P, 414),),
    "three-P-one-Y": ((P, 3), (Y, 1)),
}


def campaign(width, sense):
    flight, cuts = A["flight"](width, sense)
    rows = {
        mode: {key: A["survey"](cuts[P], P, mode, dose) for key, dose in DOSES.items()}
        for mode in A["PERIOD"]
    }
    return dict(tickets=flight, rows=rows)


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = {
        f"{width}/{sense}": campaign(width, sense) for width, sense in ((3, 1), (4, -1))
    }
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "batches.json.gz"
    if sys.argv[1:] and not dest.exists():
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
