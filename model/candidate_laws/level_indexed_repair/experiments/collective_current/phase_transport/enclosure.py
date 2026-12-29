"""A finite support test for a deforming cluster on a regular contact chart."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path


lift = run_path(str(Path(__file__).resolve().with_name("lift.py")))
read = lift["read"]


def project(residual):
    """3 K_even + (1 + X + Y) K_odd in the two translation coordinates."""
    out = Counter()
    for (a, b), k in residual.items():
        n, lane = divmod(a + b, 3)
        m = n - b
        if lane == 0:
            out[m, n] += 3 * k
        elif lane == 1:
            out[m, n] += k
            out[m + 1, n] += k
            out[m, n + 1] += k
        else:
            raise ValueError("outside the chart")
    return lift["reduced"](out)


def evaluate(h, t):
    x = Fraction(-(t - 1) * (2 * t - 1), t + 1)
    y = Fraction(-(t - 1) * (t - 2), t * (t + 1))
    assert (1 + x + y) * (1 + 1 / x + 1 / y) == 9
    return sum(k * x**m * y**n for (m, n), k in h.items())


def bounds(h):
    for axis in (lambda m, n: m, lambda m, n: n, lambda m, n: m + n):
        values = [axis(m, n) for m, n in h]
        yield min(values), max(values)


def witness(h):
    """Return a nonzero sample, or certify the whole rational function is zero."""
    if h:
        degree = sum(hi - lo for lo, hi in bounds(h))
        for t in range(3, 4 + degree):
            if evaluate(h, t):
                return t
    return None


def audit():
    stats = Counter()
    for design, records in read["trials"]():
        level, _, _, mode, setting = design
        partial = setting.startswith(("stock", "side"))
        if partial and level != 202:
            continue
        words = read["local_books"](design, records)
        for t in ((4,) if partial else (4, 8)):
            books = {z: w[:sum(map(int, marks[:t]))]
                     for (z, w), (_, marks) in zip(words.items(), records, strict=True)}
            _, residual = lift["differences"](books)
            h = project(residual)
            sample = witness(h)
            assert (sample is None) == (lift["turns"](residual) is not None)
            if not partial:
                assert sample is None
                stats["zero"] += 1
                continue
            sign = 1 if setting.endswith("+") else -1
            r = read["lab"]["SOURCE"][mode, sign][0]
            sense = sign if setting.startswith("stock") else -sign
            initial = project({(0, 0): sense, r: -sense})
            difference = Counter(h)
            difference.subtract(initial)
            assert witness(lift["reduced"](difference)) is None
            assert sample is not None
            assert all(lo <= a and hi >= b
                       for (lo, hi), (a, b) in zip(bounds(h), bounds(initial), strict=True))
            stats["enclosed"] += 1
    return stats


if __name__ == "__main__":
    print(audit())
