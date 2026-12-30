"""Fresh equal-budget preparations of the two longest indistinguishable C histories."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    collect = run_path(str(HERE / "acquire.py"))["collect"]
    programs = {
        "offset-23": (1, 1, 1, 1, 1, 2) + (None,) * 144,
        "offset-78": (0, 1, 1, 2, 2, 4) + (None,) * 144,
    }
    evidence = {}
    for priority in (False, True):
        first = collect(4, priority, programs=programs)
        assert first == collect(7, priority, programs=programs)
        evidence[int(priority)] = first
    raw = json.dumps(evidence, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "local_books.json.gz"
    if args.record:
        with out.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(
        "The two held C clock comparisons match on both priorities and collar widths."
    )
