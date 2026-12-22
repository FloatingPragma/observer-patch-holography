"""How much spendable reserve follows one hand through a Duet transfer?"""

from itertools import product
from math import exp, expm1, log, pi, sqrt

from .. import candidate as d

QUESTIONS = 65536
PRICES2 = range(6, 11)
SCORES = (0, 1, d.GAMMA)


def rate(price2, score):
    return exp(d.BETA * (score - price2 / 2))


def levels(middle):
    """The one optional bit distinguishes the score-one plane."""
    if middle is not None and type(middle) is not bool:
        raise ValueError("the phase class must be a bit")
    return [g for g in SCORES if middle is None or (g == 1) == middle]


def nearest(count, middle):
    if type(count) is not int or not 0 <= count <= QUESTIONS:
        raise ValueError("expected the number of local ready answers")
    distances = {
        (q, g): abs(QUESTIONS * rate(q, g) - count) for q, g in product(PRICES2, levels(middle))
    }
    best = min(distances.values())
    return [key for key, distance in distances.items() if distance <= best + 1e-8]


def forecast(before, after, middle=None):
    """Read the change in halves. Return None on a conflict or unresolved tie."""
    pairs = {
        (x, y)
        for (x, g), (y, h) in product(nearest(before, middle), nearest(after, middle))
        if (g == 1) == (h == 1)
    }
    changes = {y - x for x, y in pairs}
    if len(changes) != 1:
        return None
    result = dict(change2=changes.pop())
    if middle is not None:
        if len(pairs) != 1:
            return None
        x, y = pairs.pop()
        result.update(before2=x, after2=y, payments=y - d.MINIMUM2)
    return result


def upper_tail(p, k):
    """Binomial tail from k up. Bound its first mass and all successive ratios."""
    n = QUESTIONS
    assert n * p < k < n
    z = k / n
    divergence = z * log(z / p) + (1 - z) * log((1 - z) / (1 - p))
    first = exp(1 / (12 * n) - n * divergence) / sqrt(2 * pi * n * z * (1 - z))
    ratio = (n - k) * p / ((k + 1) * (1 - p))
    return first / (1 - ratio)


def error_bound(middle=None):
    """Worst window, rounding each decision boundary towards the true mean."""
    rates = sorted({rate(q, g) for q, g in product(PRICES2, levels(middle))})
    risks = []
    for j, p in enumerate(rates):
        error = 0.0
        if j:
            lower = int(QUESTIONS * (rates[j - 1] + p) / 2) + 1
            error += upper_tail(1 - p, QUESTIONS - lower)
        if j + 1 < len(rates):
            upper = int(QUESTIONS * (rates[j + 1] + p) / 2)
            error += upper_tail(p, upper)
        risks.append(error)
    return max(risks)


def overlap(price2, g, h):
    """Maximum retained fraction of an off-diagonal entry with recorded phases undone."""
    p, q = rate(price2, g), rate(price2, h)
    return (sqrt(p * q) + sqrt((1 - p) * (1 - q))) ** QUESTIONS


def tick_bound(ticks=2**22):
    """Alternative stopping rule in exact arithmetic, without an upper reserve limit."""
    a = 1 / 280
    assert 2 * a < d.BETA * (d.GAMMA - 2.5)
    return 4 * exp(-ticks * (a + expm1(-a)))
