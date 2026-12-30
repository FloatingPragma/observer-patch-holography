"""Certify squared-range errors for five named observers using rational arithmetic."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
STATIONS = (0, 1, 2, 4, 6)


def positive_definite(matrix):
    """Symmetric elimination with exact pivots."""
    while matrix:
        pivot = matrix[0][0]
        if pivot <= 0:
            return False
        matrix = [
            [
                matrix[i][j] - matrix[i][0] * matrix[0][j] / pivot
                for j in range(1, len(matrix))
            ]
            for i in range(1, len(matrix))
        ]
    return True


def excludes(table, error):
    """Any Euclidean 3D chart must annihilate one centred unit direction."""
    assert len(table) == 5
    a = 4
    # Columns of B are e_i-e_a. Compare B'(-D/2)B with 2*error*B'B.
    # An entrywise error <= error in the four off-diagonals per row has
    # operator norm <= 4*error before dividing by two.
    form = [
        [
            (table[i][a] + table[a][j] - table[i][j]) / 2
            - 2 * error * (1 + int(i == j))
            for j in range(a)
        ]
        for i in range(a)
    ]
    return positive_definite(form)


def bound(table):
    """Largest excluded millistep in squared work units, rounded down."""
    lo, hi = 0, 1
    if not excludes(table, Q(0)):
        return Q(0)
    while excludes(table, Q(hi, 1000)):
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if excludes(table, Q(mid, 1000)):
            lo = mid
        else:
            hi = mid
    return Q(lo, 1000)


def main():
    points = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)]
    flat = [
        [Q(sum((a - b) ** 2 for a, b in zip(x, y))) for y in points] for x in points
    ]
    assert not excludes(flat, Q(0))
    simplex = [[Q(i != j) for j in range(5)] for i in range(5)]
    assert excludes(simplex, Q(249, 1000)) and not excludes(simplex, Q(1, 4))

    book = R["load"](HERE / "bids.json.gz")["202/1477"]
    for arm in ("blank", "0/96"):
        for k in (24, 96):
            observations = {
                u: R["debit_totals"](book, book["ruler"][arm][f"{u}/{k}"], u, k)
                for u in STATIONS
            }

            def value(u, v):
                a, b = observations[u], observations[v]
                return Q(a[u] + b[v] - a[v] - b[u], 3 * k)

            table = [[value(u, v) for v in STATIONS] for u in STATIONS]
            assert all(table[i][i] == 0 for i in range(5))
            assert all(
                table[i][j] == table[j][i] > 0 for i in range(5) for j in range(i)
            )
            limit = bound(table)
            largest = max(max(row) for row in table)
            assert limit > Q(8, 100) * largest
            print(
                arm,
                k,
                "squared-range error >",
                limit,
                "fraction of largest >",
                limit / largest,
            )
            print(
                "  ten readings", [str(table[i][j]) for i in range(5) for j in range(i)]
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
