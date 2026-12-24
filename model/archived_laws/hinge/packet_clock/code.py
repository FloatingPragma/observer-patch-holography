"""Exact block decoding. The symbol is one received three-word triplet."""

from functools import lru_cache
from itertools import combinations


def basis(linear, odd, mean):
    if odd:
        a, b = 1, linear + (9 if mean else -9)
    elif mean:
        a, b = linear // 2, linear**2 // 2 - 81
    else:
        a, b = 1, linear
    c = linear * b - 81 * a
    return a, b, c, linear * c - 81 * b


def minor(odd, mean, i, j):
    x, y = [basis(gain, odd, mean) for gain in (14, -6)]
    return x[i] * y[j] - x[j] * y[i]


@lru_cache(maxsize=12)
def coefficients(odd, i, j):
    rows = []
    m, r = [minor(odd, mean, i, j) for mean in (True, False)]
    assert m and r
    for k in range(4):
        row = []
        for a, b in ((k, j), (i, k)):
            cm = minor(odd, True, a, b) * r
            cr = minor(odd, False, a, b) * m
            row.extend((cm - cr, 3 * cr))
        rows.append((*row, 3 * m * r))
    return rows


def extend(odd, i, j, x, y):
    """Reconstruct an integer book, or reject a nonintegral candidate."""
    if i == j:
        raise ValueError("Use different positions")
    result = []
    for a, b, c, d, den in coefficients(odd, i, j):
        base = a * sum(x) + c * sum(y)
        raw = tuple(base + b * p + d * q for p, q in zip(x, y, strict=True))
        if any(v % den for v in raw):
            return None
        result.append(tuple(v // den for v in raw))
    return tuple(result)


def decode(odd, received):
    """Four known positions. Allow errors e and flagged erasures h with 2e+h < 3."""
    if len(received) != 4:
        raise ValueError("Need four positions")
    keep = [i for i in range(4) if received[i] is not None]
    for i, j in combinations(keep, 2):
        candidate = extend(odd, i, j, received[i], received[j])
        if candidate is None:
            continue
        errors = sum(received[k] != candidate[k] for k in keep)
        if 2 * errors + 4 - len(keep) < 3:
            return candidate
    return None


def locate(seven):
    """List every consistent insertion. Positions with identical books remain distinct."""
    if len(seven) != 7:
        raise ValueError("Expect seven delivered triplets")
    for pos in range(8):
        marked = list(seven)
        marked.insert(pos, None)
        fixed = [decode_no_error(j == 0, marked[j::2]) for j in (0, 1)]
        if None not in fixed:
            yield pos, tuple(fixed[t % 2][t // 2] for t in range(8))


def decode_no_error(odd, marked):
    book = decode(odd, marked)
    if book and all(x is None or x == y for x, y in zip(marked, book, strict=True)):
        return book
    return None
