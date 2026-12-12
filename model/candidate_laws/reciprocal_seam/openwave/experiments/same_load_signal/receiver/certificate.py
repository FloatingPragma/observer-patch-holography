"""Check the witness with integer arithmetic using only the reported sign counts."""

from fractions import Fraction
import json
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def product(u, v):
    return (u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0])


def check(bank):
    """Return the Rayleigh quotient and a simultaneous upper limit, both rational."""
    n = bank["copies_per_sign"]
    z = bank["vector"]
    assert n == isqrt(n) ** 2 and len(z) == 8
    assert all(len(v) == 2 and all(type(j) is int for j in v) for v in z)
    norm = sum(x * x + y * y for x, y in z)
    denominator = n * norm
    value = denominator  # same-setting entries give identity on the input
    labels = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    assert [r[:2] for r in bank["positive"]] == [list(p) for p in labels]
    for i, j, positive in bank["positive"]:
        assert all(type(p) is int and 0 <= p <= n for row in positive for p in row)
        (a, b), (c, d), (e, f), (g, h), (k, y1), (m, o) = positive
        # n times each reconstructed entry. Start from Z+, Z-, X+, X-, Y+, Y-.
        entries = (
            (2 * a - n, 2 * b - n),
            (e - g - y1 + o, f - h + k - m),
            (e - g + y1 - o, f - h - k + m),
            (2 * c - n, 2 * d - n),
        )
        for pos, entry in enumerate(entries):
            x, y = z[(pos // 2) * 4 + i]
            w = z[(pos % 2) * 4 + j]
            value += 2 * product((x, -y), product(entry, w))[0]
    measured = Fraction(value, denominator)
    return measured, measured + Fraction(7, isqrt(n))


def verify(records):
    assert len(records["pairs"]) == 94
    seen = set()
    results = []
    for row in records["pairs"] + [records["echo"]]:
        p = tuple(row["rims"])
        if row is not records["echo"]:
            assert p not in seen
            seen.add(p)
        measured, upper = check(row["counts"])
        assert upper < 0
        results.append((measured, upper))
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without optimization.")
    obs = json.loads((HERE / "banks.json").read_bytes())
    scores = verify(obs)
    print(
        f"{len(scores)} negative certificates. Largest upper limit {float(max(u for _, u in scores)):.10g}"
    )
