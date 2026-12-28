"""Infer all new endpoint fractions from the open training tickets alone."""

from fractions import Fraction
from math import lcm
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PARENT = HERE.parents[1]
sys.path.insert(0, str(HERE.parent))
from read_range import observed_counts  # noqa: E402
from read_beams import AMP, CUT, GATES, after_source, book, load  # noqa: E402

SHUTTERS = {6: 1, 9: 2, 13: 4, 28: 15, 47: 30}


def site_books(seed, mask):
    archive = load(
        CUT / "nested_sources/books-202-1501.json.gz"
        if seed == 1501
        else AMP / "parity_report/recovery/held/books.json.gz"
    )
    cold = {int(key): row for key, row in archive["sites"].items()}
    return after_source(
        cold, book(archive["modes"]["location"]["runs"][str(mask)]["words"])
    )


def measurements():
    state = site_books(1501, 0)
    trials = load(PARENT / "books.json.gz")["1501/0"]
    rows = observed_counts(state, trials)
    return {
        g: {k: Fraction(n, sum(row)) for k, n in zip(GATES, row, strict=True)}
        for g, row in zip(GATES, rows, strict=True)
    }


def forecasts():
    p = measurements()
    result = {}
    for j, home in SHUTTERS.items():
        rows = {}
        for i in GATES:
            stop = p[i][j] / p[j][j]
            probabilities = {k: p[i][k] - stop * p[j][k] for k in GATES}
            probabilities[home] = stop
            assert all(0 <= q <= 1 for q in probabilities.values())
            assert sum(probabilities.values()) == 1
            rows[i] = probabilities
        dose = lcm(*(q.denominator for row in rows.values() for q in row.values()))
        result[home] = (
            dose,
            {i: {k: int(q * dose) for k, q in row.items()} for i, row in rows.items()},
        )
    return result


if __name__ == "__main__":
    print({h: n for h, (n, _) in forecasts().items()})
