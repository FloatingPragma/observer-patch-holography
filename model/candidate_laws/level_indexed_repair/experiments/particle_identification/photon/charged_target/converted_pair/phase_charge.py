"""Test a common sharp electric charge for the two measured recurring phases."""

from fractions import Fraction as F
from itertools import combinations, product
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PROBE = run_path(str(HERE / "b_probe_read.py"))


def angular_distance(turn):
    return abs(turn - round(turn))


def necessary_error(charges, angles):
    error = F(0)
    for readings in angles:
        for n, y in zip(charges, readings, strict=True):
            if n == 0:
                error = max(error, angular_distance(y))
        for i, j in combinations(range(3), 2):
            g = gcd(charges[i], charges[j])
            if g:
                a, b = charges[i] // g, charges[j] // g
                residual = angular_distance(a * readings[j] - b * readings[i])
                error = max(error, residual / (abs(a) + abs(b)))
    return error


def actual_error(charges, angles, strengths):
    return max(
        angular_distance(n * strength - observed)
        for readings, strength in zip(angles, strengths, strict=True)
        for n, observed in zip(charges, readings, strict=True)
    )


def verify(data):
    rows = []
    periods = tuple(data["probes"][name]["period"] for name in ("line", "branch"))
    for ref in data["references"].values():
        pair = []
        for k in ("line", "branch"):

            def word(target):
                return PROBE["pattern"](
                    ref["tests"][target][k],
                    data["receiver"],
                    data["pilot"],
                    data["probes"][k],
                )

            base = word("empty")
            pair.append(tuple(PROBE["shift"](base, word(t)) for t in ("B", "D", "X")))
        rows.append(tuple(pair))
    assert len(rows) == 6 and len(set(rows)) == 1 and periods == (144, 368)
    slots = rows[0]
    t = [(3 * b - d) % p for (b, d, x), p in zip(slots, periods, strict=True)]
    other = [
        (x - 21 * a) % p for (b, d, x), a, p in zip(slots, t, periods, strict=True)
    ]
    assert t == [1, 1] and other == [0, 120]

    def multiple(v, m):
        return tuple(a * m % p for a, p in zip(v, periods, strict=True))

    h = multiple(t, 1656)
    j = multiple(other, 23)
    assert (
        h == (72, 184) and j == (0, 184) and multiple(h, 2) == multiple(j, 2) == (0, 0)
    )
    angles = tuple(
        tuple(F(y, p) for y in r) for p, r in zip(periods, slots, strict=True)
    )
    bounds = {q: necessary_error(q, angles) for q in product(range(-3, 4), repeat=3)}
    assert min(bounds.values()) == F(1, 18)
    assert actual_error((0, 0, 1), angles, (F(21, 144), F(141, 368))) == F(1, 18)
    assert min(e for q, e in bounds.items() if q[1] and q[2]) == F(11, 184)
    assert actual_error((0, 2, 3), angles, (F(7, 144), F(177, 368))) == F(11, 184)
    print(
        "B, D and X generate two distinct elements of order two. One common quantized current cannot give these exact paired advances."
    )
    print(
        "Best possible one-cell error across the six phase readings: 1/18 turn, or 11/184 with D and X charged."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify(PROBE["load"](HERE / "b_probe.json.gz"))
