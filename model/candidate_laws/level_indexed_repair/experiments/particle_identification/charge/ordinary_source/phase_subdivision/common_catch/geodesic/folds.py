"""Reach the folded path bounds by ordinary preparation grants before a release."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
LAB = A["LAB"]
PRIMERS = {
    800: [
        576,
        576,
        577,
        582,
        582,
        583,
        800,
        801,
        801,
        963,
        963,
        967,
        976,
        982,
        988,
        1003,
        3265,
        3265,
        3265,
        3265,
    ],
    23753: [
        23696,
        23697,
        23703,
        23752,
        23753,
        23786,
        23787,
        23787,
        23788,
        23791,
        23792,
        23793,
        23797,
        23801,
        23804,
        23805,
        23805,
    ],
    40352: [
        40257,
        40257,
        40260,
        40284,
        40285,
        40355,
        40355,
        40362,
        40362,
        40364,
        40364,
        40367,
        40378,
        40378,
        40379,
    ],
}


def main():
    start = LAB["Settlement"](
        LAB["prepare"](5, placement=1, seed=87491, stock=4)
    ).advance()
    assert start.settled and start.debit.sum() == 83561081
    result = {}
    for u, grants in PRIMERS.items():
        parent, prep = A["run"](start, Counter(grants))

        result[u] = dict(
            grants=grants,
            prep=prep,
            first=A["run"](parent, {u: 1})[1],
            other=A["run"](parent, {u ^ 1: 1})[1],
        )
        print(u, len(grants), prep["issues"], flush=True)
        del parent
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "folds.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    main()
