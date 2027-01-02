"""Independent entropy and purity constraints on the paired-admission clocks."""

from fractions import Fraction as Q
from itertools import accumulate
from math import ceil
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BOOKS = run_path(str(HERE / "books.py"))


def readings():
    """Recompute the two cyclic single-hit records from both intake priorities."""
    initial = BOOKS["archives"]()
    cycles = BOOKS["D"]["loads"](
        HERE / "cycles.json.gz",
        "e28c0ed162301200042b44fa5514c11dd88c4a62b44c1279f4c6e2832779f3fc",
    )
    assert BOOKS["IDS"][5] == 10 and BOOKS["LINKS"][5][1] == 8
    found = {}
    for key, _, pair in cycles:
        if key[3] != 0:
            continue
        priority = key[0]
        first, issues = BOOKS["read"](initial[tuple(key)], pair, priority, True)
        admissions = bytes(door == 1 for door in first)
        assert len(admissions) == 20 and admissions[3] == 1
        assert len(issues) == 39
        for w in (admissions, issues):
            assert sum(w) == 1
            assert BOOKS["lags"](w) == (1,) + (0,) * (len(w) - 1)
        found[priority] = admissions, issues
    assert set(found) == {False, True} and found[False] == found[True]
    return found[False]


def normalize(row):
    total = sum(row)
    assert total > 0
    return [x / total for x in row]


def purity(row):
    return sum(x * x for x in row)


def check_mixing(n, lists):
    """Each list has a common energy offset and one representative per residue."""
    p = normalize([Q(1, 2**j) for j in range(n)])
    rows = []
    for factor, energies in lists:
        assert sorted(x % n for x in energies) == list(range(n))
        row = sorted([factor / 2**x for x in energies], reverse=True)
        rows.append(row)
        b = normalize(row)
        assert all(b[j] >= 2 * b[j + 1] for j in range(n - 1))
        assert all(s >= t for s, t in zip(accumulate(b), accumulate(p), strict=True))

    actual = normalize([x for row in rows for x in row])
    equal = [x / len(rows) for x in p for _ in rows]
    assert sum(actual) == sum(equal) == 1
    a = accumulate(sorted(actual, reverse=True))
    assert all(s >= t for s, t in zip(a, accumulate(equal), strict=True))
    assert purity(actual) >= purity(equal) == purity(p) / len(rows)
    return purity(actual)


def test(n):
    """At z=1/2 use rational comparisons, including for the log inequalities."""
    q = Q(2**n + 1, 3 * (2**n - 1))
    assert Q(3, 10) < q < Q(4, 10)
    assert ceil(10 * q) == 4
    # log 4 - H_1(p) <= (n+1)/(2^n-1) < 1/10 <= log(10/9).
    # Therefore 18/5 < exp(H_1(p)) < 4.
    assert Q(n + 1, 2**n - 1) < Q(1, 10)
    assert 4 * 4 < 18 and 5 * Q(18, 5) == 18

    for m in (1, 3, 4, 5):
        value = check_mixing(n, [(Q(1), range(n))] * m)
        assert value == q / m and (value <= Q(1, 10)) == (m >= 4)

    # Unequal list masses, then lift a single energy by a full turn.
    shifted = [(Q(1), range(n)), (Q(3, 5), range(n))]
    assert check_mixing(n, shifted) > q / 2
    lifted = list(range(n))
    lifted[1] += n
    assert check_mixing(n, [(Q(1), lifted)]) > q
    print(n, "samples, dimensions (alone, purity, entropy, both)", n, 4 * n, 5 * n, 5 * n)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for record in readings():
        test(len(record))
