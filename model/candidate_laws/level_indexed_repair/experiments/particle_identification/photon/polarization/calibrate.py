"""Repeat the four-donor sequential protocol on the bounded Level 202 patch."""

import argparse
import gzip
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from calibration import experiment  # noqa: E402


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    options = parser.parse_args()
    paths = ((0, 3), (12, 3), (0, 12), (42, 40), (3,), (12,), (40,))
    data = {
        str(seed): experiment(202, seed, (5, 25, 27, 128), paths, [0, 12])
        for seed in (1478, 1477)
    }
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "patch-books.json.gz"
    if options.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert raw == gzip.decompress(path.read_bytes())
    print("Verified the bounded-202 preparation and fixed positive readouts.")
