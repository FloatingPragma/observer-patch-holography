"""Equal flight on all internal directed contacts of the 85 train books."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

F = run_path(str(Path(__file__).with_name("flight.py")))
A, B, C, U, V = (F[k] for k in "ABCUV")
X, Y, Z = (1, 0), (-1, -1), (-2, -1)
G, H, W = (-3, 0), (-3, -2), (-1, -2)


def upper():
    """Check three paths of strict comparisons entirely on mask 19."""
    edges, _ = F["constraints"](None, only=19)

    def path(first, *steps):
        shifts = 0
        x, i = first
        for y, j, s in steps:
            assert (F["station"](19, x), i, F["station"](19, y), j, s) in edges
            shifts += s
            x, i = y, j
        return shifts

    # A6 + 3d < B7 and B9 + 3d < A9.
    assert path((A, 6), (X, 5, 1), (V, 6, 0), (Y, 7, 0), (Z, 6, 1),
                (Z, 7, 0), (Y, 8, 1), (B, 7, 0)) == 3
    assert path((B, 9), (G, 7, 1), (Z, 8, 0), (U, 8, 0), (U, 9, 0),
                (V, 8, 1), (V, 9, 0), (A, 9, 1)) == 3
    # A3 + 4d < A4.
    assert path((A, 3), (X, 2, 1), (V, 3, 0), (Y, 4, 0), (Z, 2, 1),
                (Z, 3, 0), (Z, 4, 0), (H, 4, 1), (Y, 6, 0), (W, 4, 1),
                (A, 4, 0)) == 4


def check():
    upper()
    edges, sends = F["constraints"](None)
    assert len(sends) == 8436
    sites = {x for x, _, _, _, _ in edges}
    assert len(sites) == 3 + 4 * 82
    period = 14400
    periods = dict.fromkeys(sites, period)
    results = {}
    for shape in ((2, 2, 2), (1, 1, 4), (1, 4, 1), (4, 1, 1)):
        gaps = {(0, x): (period // 12,) * 12 for x in (B, C)}
        gaps[0, A] = tuple(s * (period // 24) for s in shape) * 4
        room = sum(gaps[0, A][5:8]) - sum(gaps[0, B][6:8])
        bound = min(Fraction(room, 6), Fraction(gaps[0, A][2], 4))
        assert bound.denominator == 1
        for delay, margin in ((0, 0), (period // 120, 1), (int(bound), 0)):
            F["witness"](edges, periods, delay, margin, gaps)
        results[shape] = bound / period
    return len(sends), results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    number, answers = check()
    print(number, "matched internal dispatches")
    for shape, bound in answers.items():
        print(shape, "0 < d/P <", bound)
