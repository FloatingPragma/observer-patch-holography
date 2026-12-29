"""Local field readers. All inputs after mask selection are ordered products."""

from functools import cache

from ..janus_carry.reader import parity
from ..janus_carry.trial import neighbours
from ..janus_echo.reader import distances


def apply(near, column, opening=None):
    """Binary Laplacian, optionally restricted to unlike openings."""
    result = 0
    for i, row in enumerate(near):
        for j in row:
            if i < j and ((column >> i) ^ (column >> j)) & 1:
                if opening is None or ((opening >> i) ^ (opening >> j)) & 1:
                    result ^= (1 << i) | (1 << j)
    return result


def dependencies(columns):
    pivots = {}
    for h, row in columns:
        mask = 1 << h
        while row:
            pivot = row.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = row, mask
                break
            v, w = pivots[pivot]
            row ^= v
            mask ^= w
        if not row:
            yield mask


@cache
def masks(centre):
    near = neighbours(1)
    d = distances(near, centre)
    four, five = [], []
    for h, distance in enumerate(d):
        if distance <= 4:
            u = 1 << h
            lu = apply(near, u)
            llu = apply(near, lu)
            four.append((h, llu))
            five.append((h, llu ^ lu ^ u))
    (w,) = dependencies(four)
    (v,) = dependencies(five)
    return v, apply(near, v), w, apply(near, w)


def project(column, pair):
    return tuple(parity(column & m) for m in pair)


def rate(first, second):
    a, b = first
    if not (a or b):
        return None
    if second == (a ^ b, a):
        return 1
    if second == first:
        return 2
    return None


def predict(five, four, repeat, count):
    """Predict both pairs from the launch without consulting later words."""
    a, b = five
    c, d = four
    q = a ^ b, a
    orbit = five, q, (0, 0), q, five
    for t in range(count):
        j = t // repeat
        yield orbit[j % 5], (c ^ (d & ((j + 1) // 2)), d)


def forecast(near, opening, launch, length):
    """Full-book audit only. Eliminate all contacts in favour of earlier columns."""
    rows = [launch]
    for t in range(length - 1):
        prior = rows[max(t - 1, 0)]
        alternate = 0
        for j in range(t - 1, -1, -2):
            alternate ^= rows[j]
        rows.append(prior ^ apply(near, rows[t]) ^ apply(near, alternate ^ rows[t], opening))
    return tuple(rows)
