"""An order-five clock reader supplied only one home's successive even sums."""

from fractions import Fraction as Q
from itertools import combinations
from math import isqrt
from flint import fmpz_mat


def root(n, k):
    lo, hi = 0, 1
    while hi**k < n:
        hi *= 2
    while hi - lo > 1:
        m = (hi + lo) // 2
        if m**k < n:
            lo = m
        else:
            hi = m
    if hi**k != n:
        raise ValueError("No exact positive integer gain")
    return hi


def identify(x):
    """Infer the integer gain per pair and the two cosines independently of geometry."""
    if len(x) != 10:
        raise ValueError("Ten even sums required")
    h = fmpz_mat([x[i : i + 5] for i in range(5)])
    if h.rank() != 5:
        raise ValueError("Five components not identified")
    sol = h.solve(fmpz_mat([[-v] for v in x[5:]]))
    p = [Q(int(z.numerator), int(z.denominator)) for z, in sol.tolist()] + [Q(1)]
    gain = root(-p[0], 5)
    v = [c / gain ** (5 - i) for i, c in enumerate(p)]
    if v != [-t for t in reversed(v)]:
        raise ValueError("Not a reciprocal pair and a constant")
    u = -(1 + v[4]) / 2
    w = (v[3] - 2 - 2 * u) / 4
    gap = u * u - 4 * w
    if gap <= 0:
        raise ValueError("Cosines not distinct")
    r = Q(isqrt(gap.numerator), isqrt(gap.denominator))
    if r * r != gap or not -1 < (u - r) / 2 < (u + r) / 2 < 1:
        raise ValueError("Expected distinct rational cosines")
    return gain, ((u + r) / 2, (u - r) / 2), p


def pair(c, n):
    x, y = Q(1), Q(0)
    for _ in range(n):
        x, y = c * x - (1 - c * c) * y, x + c * y
    return x, y


def read(values, gain, tones):
    """Invert the constant and two quadratures. Cancel the unknown common scale."""
    if len(values) != 5:
        raise ValueError("Five consecutive even sums required")
    rows = [
        [Q(1), *pair(tones[0], n), *pair(tones[1], n), Q(v, gain**n)]
        for n, v in enumerate(values)
    ]
    for i in range(5):
        row = next(j for j in range(i, 5) if rows[j][i])
        rows[row], rows[i] = rows[i], rows[row]
        rows[i] = [x / rows[i][i] for x in rows[i]]
        for j in range(5):
            if i != j:
                rows[j] = [
                    x - rows[j][i] * y for x, y in zip(rows[j], rows[i], strict=True)
                ]
    scale = rows[0][-1]
    if not scale:
        raise ValueError("No constant for normalization")
    return tuple((rows[j][-1] / scale, rows[j + 1][-1] / scale) for j in (1, 3))


def deficits(initial, current, tones, n):
    result = []
    for (a, b), (p, q), c in zip(initial, current, tones, strict=True):
        x, y = pair(c, n)
        t = 1 - c * c
        # A cos(j phi) + B sin(j phi)/sin(phi). The second component has weight 1/t.
        denominator = t * a * a + b * b
        if not denominator:
            raise ValueError("Missing oscillator")
        result.append(
            1 - (t * (a * x + b * y) * p + (b * x - t * a * y) * q) / denominator
        )
    return result


def normalized(values, gain):
    data = [Q(v, gain**n) for n, v in enumerate(values)]
    return [v / max(map(abs, data)) for v in data]


def audit(book):
    gain, tones, polynomial = identify(book[:10])
    predicted = list(book[:10])
    for _ in range(5):
        predicted.append(
            -sum(x * a for x, a in zip(predicted[-5:], polynomial[:5], strict=True))
        )
    if predicted != book:
        raise ValueError("Failed continuation")
    initial = read(book[:5], gain, tones)
    windows = []
    for k in range(11):
        current = read([-7 * v for v in book[k : k + 5]], gain, tones)
        offsets = [
            i for i in range(11) if deficits(initial, current, tones, i) == [0, 0]
        ]
        if offsets != [k]:
            raise ValueError("Ambiguous window")
        windows.append(normalized(book[k : k + 5], gain))
        if k < 10:
            mixed = [
                v + Q(w, gain)
                for v, w in zip(book[k : k + 5], book[k + 1 : k + 6], strict=True)
            ]
            if min(deficits(initial, read(mixed, gain, tones), tones, k)) <= 0:
                raise ValueError("Missed phase mixture")
    sep = min(
        max(abs(x - sign * y) for x, y in zip(a, b, strict=True))
        for a, b in combinations(windows, 2)
        for sign in (-1, 1)
    )
    return gain, tones, sep
