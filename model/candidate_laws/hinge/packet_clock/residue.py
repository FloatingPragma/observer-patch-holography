"""An error-correcting interval readout in the low bits of Hinge odd sums."""

from collections import Counter
from functools import lru_cache

MOD = 256


@lru_cache(maxsize=8)
def polynomials(length):
    """Odd arrival polynomials in 4 A^2 through degree three."""
    rows = [(1, 0, 0, 0), (27, 1, 0, 0)]
    while len(rows) < length:
        a, b = rows[-2:]
        rows.append(
            tuple(
                (18 * y - 81 * x + (b[j - 1] if j else 0)) % MOD
                for j, (x, y) in enumerate(zip(a, b, strict=True))
            )
        )
    return tuple(rows[:length])


def forecast(first, length):
    """Use only the first four odd sums with unchanged gain."""
    if len(first) != 4 or length < 4:
        raise ValueError("Four starting readings required")
    rows = polynomials(length)
    moments = []
    for y, row in zip(first, rows[:4], strict=True):
        m = (int(y) - sum(x * r for x, r in zip(moments, row))) % MOD
        if m % (4 ** len(moments)):
            raise ValueError("Incompatible with integer Hinge launch")
        moments.append(m)
    return tuple(
        sum(x * r for x, r in zip(moments, row, strict=True)) % MOD for row in rows
    )


def candidates(series, received):
    """Every seven-entry prediction within one replacement at fixed gain."""
    if len(received) != 7:
        raise ValueError("Seven later readings required")
    r = [int(x) % MOD for x in received]
    return [
        i
        for i in range(len(series) - 6)
        if sum(x != y for x, y in zip(series[i : i + 7], r, strict=True)) <= 1
    ]


def unit_scale(window):
    """Remove a common power of two using at least three unspoiled odd words."""
    if len(window) != 4:
        raise ValueError("Four readings required")
    factor, n = Counter(abs(int(x)) & -abs(int(x)) for x in window).most_common(1)[0]
    if n < 3 or not factor:
        return None
    return tuple(int(x) // factor if int(x) % factor == 0 else 0 for x in window)


def gain_clock(first, last, *, shifts=12):
    """Unknown integer gains. The second four-sum window may lose one entry."""
    a, b = unit_scale(first), unit_scale(last)
    if a is None or b is None or any(x % 2 == 0 for x in a):
        return None
    try:
        table = forecast(a, shifts + 3)
    except ValueError:
        return None
    inverse = [pow(x, -1, MOD) for x in table]
    matches = []
    for k in range(shifts):
        gains = Counter(x * inverse[k + i] % MOD for i, x in enumerate(b) if x % 2)
        if any(n >= 3 for n in gains.values()):
            matches.append(k)
    return matches[0] if len(matches) == 1 else None
