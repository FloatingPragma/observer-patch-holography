"""Observer enclosures and action budgets on 28 trials. See INTERVAL_ACTION.md."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

P = run_path(str(Path(__file__).with_name("common_window.py")))
# Reader, first and last receipts, inclusive group ends, additive action.
TESTS = (
    (19, 5, 10, (25, 36, 38), Q(137, 12)),
    (19, 5, 11, (25, 36, 37, 43), Q(1321, 84)),
    (40, 4, 9, (17, 21, 25, 36), Q(989, 60)),
    (40, 4, 10, (17, 21, 25, 36, 39, 40), Q(577, 30)),
)


def enclosures(ends, labels, edges):
    assert len(ends) == 48
    for u, start, end, boundary, cost in TESTS:
        left = edges[u, 23][start]
        (right,) = [i for i, pos in edges[23, u].items() if pos == end]
        first, last = boundary[0], boundary[-1]
        assert left <= ends[first - 1] and right >= ends[last - 1]
        assert all(len(set(labels[i - 1 : i + 2])) == 3 for i in range(first, last - 1))
        assert all(labels[i - 1][1] * labels[i][1] < 0 for i in range(first, last))
        total = Q(0)
        for a, b in zip(boundary, boundary[1:]):
            assert len(set(labels[a - 1 : b])) == b - a + 1
            total += Q((b - a) ** 2, b - a + 1)
        assert total == cost


def check():
    P["check"](enclosures)
    margin = Q(1, 10000)
    # At or below the low-cost cutoff, the 11 equal gaps have length < 1.
    assert Q(121, 12) + margin < 11
    for k, minimum in ((1, Q(11, 12)), (2, Q(11, 6)), (4, Q(10, 3))):
        assert minimum > Q(k * k, k + 1) + margin
    assert 2 * Q(11, 12) + 2 > Q(10, 3)
    assert 4 * Q(11, 12) > Q(10, 3)
    assert Q(11, 12) + 2 + Q(1, 2) > Q(10, 3)
    # Rank-one drive in units hbar=1 over duration pi.
    for k in (1, 2, 13, 18, 19, 23):
        for eps in (Q(1), Q(1, 100), Q(1, 10**9)):
            omega = Q(k, 2)
            B = eps + omega**2 / eps
            assert eps * (B - eps) == Q(k * k, 4)
    print(
        "Four intervals, all blocks, sign reversals, margin and variable-drive controls pass."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
