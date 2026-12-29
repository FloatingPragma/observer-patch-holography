"""Exact normalized first-exit frequencies for arbitrarily long funded surveys."""

import argparse
import json
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
survey = run_path(str(HERE / "read.py"))


def solve(matrix, width):
    """Fraction-free elimination on a positive definite integer Dirichlet matrix."""
    n = len(matrix)
    last = 1
    for k in range(n - 1):
        pivot = matrix[k][k]
        assert pivot > 0
        for i in range(k + 1, n):
            factor = matrix[i][k]
            for j in range(k + 1, n + width):
                value = pivot * matrix[i][j] - factor * matrix[k][j]
                matrix[i][j], remainder = divmod(value, last)
                assert remainder == 0
            matrix[i][k] = 0
        last = pivot
    den = matrix[-1][n - 1]
    assert den > 0
    sol = []
    for j in range(width):
        col = [0] * n
        for i in reversed(range(n)):
            rhs = den * matrix[i][n + j] - sum(
                matrix[i][k] * col[k] for k in range(i + 1, n)
            )
            col[i], remainder = divmod(rhs, matrix[i][i])
            assert remainder == 0
        sol.append(col)
    return den, sol


def run():
    _, sites, cuts, gates, *_ = next(
        row for row in survey["cases"]() if row[0] == "1500/0/baseline"
    )
    region, _ = cuts[8]
    homes = sorted(region)
    # Every measured inward arrival from one of the five rim emitters starts
    # at its one interior neighbour. Interior callers start at their own home.
    anchors = survey["choose"](sites, region, gates)
    starts = [next(v for v in sites[h]["near"] if v in region) for h in anchors] + [
        4,
        43,
    ]
    index = {h: i for i, h in enumerate(homes)}
    lhs = []
    for h in homes:
        row = [0] * len(homes)
        row[index[h]] = 3
        near = sites[h]["near"]
        assert len(set(near)) == 3
        for v in near:
            if v in region:
                assert h in sites[v]["near"]
                row[index[v]] -= 1
            else:
                assert v in gates
        lhs.append(row)
    matrix = [
        r + [int(h == s) for s in starts] for r, h in zip(lhs, homes, strict=True)
    ]
    det, cols = solve(matrix, len(starts))
    profiles = []
    for start, col in zip(starts, cols, strict=True):
        for h, row in zip(homes, lhs, strict=True):
            assert sum(a * b for a, b in zip(row, col, strict=True)) == det * int(
                h == start
            )
        counts = [
            sum(col[index[h]] for h in sites[v]["near"] if h in region) for v in gates
        ]
        assert min(counts) >= 0 and sum(counts) == det
        profiles.append(counts)
    factor = gcd(det, *(n for row in profiles for n in row))
    den = det // factor
    profiles = [[n // factor for n in row] for row in profiles]
    shape = survey["shape"](profiles, den)
    residual = shape["residual"]
    assert all(x > 0 for x in residual)
    return dict(
        emitters=[*anchors, 4, 43],
        inwardStarts=starts,
        gates=gates,
        commonDenominator=str(den),
        numerators=[[str(x) for x in row] for row in profiles],
        area=survey["fmt"](shape["area"]),
        volume=survey["fmt"](shape["volume"]),
        squaredOffPlane={
            str(h): str(x) for h, x in zip([231, 4, 43], residual, strict=True)
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    opts = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    result = run()
    path = HERE / "limiting-readings.json"
    raw = json.dumps(result, sort_keys=True, indent=2) + "\n"
    if opts.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print(result["area"], result["volume"], "positive residuals at 231, 4 and 43")
