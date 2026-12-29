"""Exact exposure tests for every combination of the observed door and stock changes."""

from fractions import Fraction as F
from itertools import product
from math import gcd, lcm
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CHECK = run_path(str(HERE / "read.py"))


def inverse(contacts, ids):
    """Exact inverse of the retained principal minor of the turn equations."""
    rows = [
        [F(3 * (u == v) - (v in contacts[u])) for v in ids] + [F(u == v) for v in ids]
        for u in ids
    ]
    for k, row in enumerate(rows):
        row[:] = [z / row[k] for z in row]
        for j, other in enumerate(rows):
            if j != k and other[k]:
                other[:] = [x - other[k] * y for x, y in zip(other, row, strict=True)]
    return {
        u: {v: row[len(ids) + i] for i, v in enumerate(ids)}
        for row, u in zip(rows, ids, strict=True)
    }


def laplace(contacts, z, u):
    return 3 * z.get(u, 0) - sum(z.get(v, 0) for v in contacts[u])


def period(contacts, ground, expected, entry):
    ids = sorted(set(contacts) - ground)
    mat = inverse(contacts, ids)
    n = lcm(*(x.denominator for row in mat.values() for x in row.values()))
    assert n == expected
    # Each row gives integral coefficients for N times one basis vector.
    for u in ids:
        z = {k: int(n * v) for k, v in mat[u].items()}
        assert all(laplace(contacts, z, j) == n * (u == j) for j in ids)
    # This column is itself a modular meter. A primitive entry proves sharpness.
    i, j = entry
    meter = {u: int(mat[u][j] * n) % n for u in ids}
    assert gcd(meter[i], n) == 1
    active = contacts if len(ground) == 1 else ids
    assert all(laplace(contacts, meter, u) % n == 0 for u in active)
    return mat


def joint(contacts, mat):
    """Shorten 240 to 120 when five more registers have zero weight."""
    fixed = (30, 31, 32, 33, 39)
    # For each row, add multiples of the grounded rows to clear denominators.
    # Every denominator divides 240=16*15. The factor 15 already clears the odd part.
    rows = {u: tuple(int(x * 240) % 16 for x in row.values()) for u, row in mat.items()}

    def sums(ids):
        return {
            tuple(
                sum(a * b for a, b in zip(v, k, strict=True)) % 16
                for v in zip(*(rows[u] for u in ids), strict=True)
            ): k
            for k in product(range(0, 16, 2), repeat=len(ids))
        }

    left, right = sums(fixed[:2]), sums(fixed[2:])
    for u, row in mat.items():
        for v, p in left.items():
            rem = tuple((8 * b - a) % 16 for a, b in zip(v, rows[u], strict=True))
            if rem in right:
                coeff = dict(zip(fixed, p + right[rem], strict=True))
                break
        else:
            raise AssertionError(u)
        z = {
            i: 120 * x - 15 * sum(k * mat[j][i] for j, k in coeff.items())
            for i, x in row.items()
        }
        assert all(x.denominator == 1 for x in z.values())
        assert all(
            laplace(contacts, z, j) == 120 * (u == j) for j in mat if j not in fixed
        )
    # The earlier paid reader checks the matching lower witness g=1 modulo 120.
    assert (CHECK["WEIGHTS"][8] - CHECK["WEIGHTS"][5]) % 120 == 1


def audit():
    full = CHECK["certificate"]()
    survey = CHECK["load"](HERE.parents[2] / "receipts.json.gz")
    for m, entry in ((19, (2, 8)), (16, (0, 12)), (15, (0, 8))):
        roster = survey[str(m)]["roster"]
        assert all(
            peers == [v if v // 2 != m else 40 for v in full[int(u)]]
            for u, (peers, _) in roster.items()
        )
        period(full, {2 * m, 2 * m + 1}, 6480, entry)
    rel = period(full, {38}, 240, (2, 9))
    joint(full, rel)
    for n, k in ((120, 8), (240, 16), (6480, 16)):
        assert min(abs(F(1, 2 * k) - F(j, n)) for j in range(n)) == F(1, 2 * n)
        assert n % k == 0 and n // k % 2 == 1
        # A primitive cyclic meter permits a half after any smaller repeat count.
        assert all(n // 2 % gcd(j, n) == 0 for j in range(1, k))
        print(f"Period {n}. First repeat count excluding a half: {k}.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    audit()
