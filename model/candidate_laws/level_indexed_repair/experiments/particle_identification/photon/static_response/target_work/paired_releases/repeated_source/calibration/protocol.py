"""Fixed calibration inputs and reimbursement readings for the occupied ring."""

from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "route.py"))
PAIRS = list(combinations_with_replacement(range(6), 2))
TARGET = R["HANDS"][188]
CONFIRM = tuple(s for s in (1, 3, 5, 0, 2, 4) for _ in range(3))
DESCENDING = R["SCAN"][::-1]


def price_exit(panel):
    prices = [attempts.count(8) for attempts in panel["turns"]]
    assert sorted(prices) == [1, 2, 2, 2, 2, 2]
    return prices.index(1)


def enroll():
    return (
        [(47 * j % 729, p) for j, p in enumerate(PAIRS)]
        + [(0, p) for p in PAIRS]
        + [(531, (0, 1)), (619, (0, 1))]
    )


def check_confirmation():
    words = {}
    for h in R["STABLE"]:
        signature, after = R["scan"](h, CONFIRM)
        assert after == h and signature not in words
        words[signature] = h
    return words
