"""Finish the exterior census on the other twelve registered bounded openings."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
N = run_path(str(HERE.parent / "all_native.py"))
FORECAST = N["PRE"]
HELD = tuple(i for i in range(1510, 1526) if i not in FORECAST["SEEDS"])


def acquire():
    warm_archive = run_path(str(FORECAST["FRESH"] / "acquire.py"))["warm_archive"]
    spec = json.loads((FORECAST["FRESH"] / "warm-manifest.json").read_bytes())
    prior = {}

    def verify(seed, warm, homes, expected):
        assert warm_archive(warm, homes, spec[str(seed)], None, False) == expected
        prior[str(seed)] = FORECAST["ledger"](warm)

    books = N["acquire"](HELD, verify)
    return dict(prior=prior, books=books)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    path = HERE / "held.json.gz"
    result = FORECAST["raw"](acquire())
    if args.record:
        path.write_bytes(gzip.compress(result, mtime=0))
    assert gzip.decompress(path.read_bytes()) == result
