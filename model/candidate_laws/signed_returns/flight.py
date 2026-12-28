"""Read the traces before comparing them. Coordinates specify detector wiring."""

from fractions import Fraction as F
from math import comb

from .chart import modes
from .phase import decode, observe

PORTS = ((0, -1), (-1, 0), (0, 0))
ORIGIN = (0, 0)
STEP = 2**26


def device(adj, coord, root):
    """For each relay put the tested contact first, then its two references."""
    pick = {}
    for v in adj[root]:
        tri = {coord[u]: u for u in adj[v]}
        key = next((x for x in PORTS[:2] if x in tri), ORIGIN)
        assert key not in pick
        pick[key] = v, [tri[key]] + sorted(x for p, x in tri.items() if p != key)
    return [pick[key] for key in PORTS]


def split(triple, coeff):
    probe, first, second = triple
    (a, b), (m, n), (i, j) = coeff
    det = m * j - n * i
    assert det
    alpha = (first * j - second * n) / det
    beta = (second * m - first * i) / det
    return (alpha, beta), probe - a * alpha - b * beta


def detect(rows, coeff, rounded):
    """Report the first inconsistent triple with just two local phase pairs."""
    start = []
    previous = None
    for raw in rows:
        values = [F(round(x * STEP), STEP) for x in raw] if rounded else raw
        current, residual = split(values, coeff)
        if abs(residual) > (F(3, STEP) if rounded else 0):
            if len(start) != 2:
                return None
            # Deliberately withhold elapsed rows. Pairs begin at 0 and t-1.
            match = decode(observe(start, [previous, current]), 7)
            if len(match) != 1:
                return None
            return match[0] + 1, residual
        if len(start) < 2:
            start.append(current)
        previous = current
    return None


def predict(left, right):
    """Locate a single pulse in the enrolled sector, predict the third residual."""
    if left is None or right is None or left[0] != right[0]:
        return None
    t = left[0]
    x, y = [round(9**t * v) for _, v in (left, right)]
    if not (x * y > 0 and 2 <= t <= 7):
        return None
    a = F((t + 1) * y, x + y)
    if a.denominator != 1 or not 1 <= a <= t:
        return None
    a = int(a)
    sign = 1 if x > 0 else -1
    if (x, y) != (sign * comb(t, a), sign * comb(t, a - 1)):
        return None
    return (a, t + 1 - a, sign), (t + 1, F(x + y, 9 ** (t + 1)))


def prepare_probe(coord, case=None):
    report = {u: sum(modes(p)) for u, p in coord.items()}
    if case:
        a, b, sign = case
        location = next(u for u, p in coord.items() if p == (-a, -b))
        report[location] += sign
    return report


def local(d, coord, instrument, radius, rounded):
    v, sources = instrument
    traces = [[q for _, _, q in d[u, v][:radius]] for u in sources]
    return detect(zip(*traces), [modes(coord[u]) for u in sources], rounded)


def forecast(d, adj, root, coord, radius, rounded):
    first, second, third = device(adj, coord, root)
    left = local(d, coord, first, radius, rounded)
    right = local(d, coord, second, radius, rounded)
    guess = predict(left, right)
    withheld = local(d, coord, third, radius, rounded)
    ok = False
    if guess and withheld:
        n, q = guess[1]
        ok = n == withheld[0] and abs(q - withheld[1]) <= (F(3, STEP) if rounded else 0)
    return left, right, guess, withheld, ok
