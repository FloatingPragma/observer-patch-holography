"""Acquire a chronological holdout on the continuous ordinary Level 5 bank."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=HERE.parent)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    native = run_path(str(args.source.resolve() / "eight/acquire.py"))
    baseline = json.loads(gzip.decompress((args.source / "books.json.gz").read_bytes()))
    prepared = native["SOURCE"]["prepare"](5, placement=1, seed=87491, stock=4)
    train = native["run"](prepared, 0)
    first, second = train["shots"][:2]
    assert train["opening_issues"] == baseline["opening_issues"]
    assert {str(u): word for u, word in first.items()} == baseline["arms"]["original"][
        "books"
    ]
    count = sum(
        sum(c % 8 < 3 for c in bytes.fromhex(word[3])) for word in second.values()
    )
    observation = {
        "issues": count,
        "books": {str(u): word for u, word in second.items()},
    }
    data = json.dumps(observation, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "second.json.gz"
    if args.record:
        with path.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print("Chronological second flight:", count, "issues including absorption")


if __name__ == "__main__":
    assert __debug__
    main()
