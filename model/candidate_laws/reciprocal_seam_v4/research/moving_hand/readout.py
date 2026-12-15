"""Reduce independent signs, delay fringes and arrivals. The reader sees counts only."""

from math import asin, pi, sin, sqrt

from . import forecast
from .instruments import STOPS, TRIALS, WAVES, interval


def work(gain, odd):
    """Include the possible upward bias from residual delay lines."""
    f, d = (interval(k) for k in odd)
    energy = [2*g*(sqrt(2)*a+b) for g, a, b in zip(gain, f, d, strict=True)]
    return [energy[0]-7e-10, energy[1]+1e-12]


def delay(t, k):
    """Invert the selected low line, allowing leakage in the signed quadrature."""
    a, b = interval(k)
    if a <= .5 or b >= .9:
        raise ValueError("Unresolved delay")
    return [asin(2*p-1+s*7e-8)/t for p, s in ((a, -1), (b, 1))]


def overlap(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def dispersion(rows):
    """Measure the slope against squared chord without a choice of energy origin."""
    rest = rows[0]["clock"]
    slopes = []
    for row in rows[1:]:
        chord = 2*sin(pi*row["k"]/16)
        delta = [a-b for a, b in zip(row["clock"], reversed(rest), strict=True)]
        slopes.append(dict(k=row["k"], shift=delta, slope=[d/chord**2 for d in delta]))
    return slopes


def compare(calibration, waves, localized):
    target = forecast.predict(calibration)
    rows = []
    for (k, t), record, line in zip(WAVES, waves, target["lines"], strict=True):
        reading = work(target["gain"], record["odd"])
        clock = delay(t, record["fringe"])
        low = max(a[0] for a in (line, clock, reading))
        high = min(a[1] for a in (line, clock, reading))
        rows.append(dict(k=k, forecast=line, work=reading, clock=clock, agree=low <= high))
    matches = []
    eps = target["tolerance"]
    for t, counts, predictions in zip(STOPS, localized, target["returns"], strict=True):
        if len(counts) != 17 or sum(counts) != TRIALS:
            raise ValueError("Incomplete arrival records")
        interval(counts[-1])
        hits = [overlap(interval(k), (p-eps, p+eps))
                for k, p in zip(counts[:-1], predictions, strict=True)]
        misses = [i for i, hit in enumerate(hits) if not hit]
        matches.append(dict(stop=t, agreements=sum(hits), misses=misses))
    return dict(lines=rows, local=matches, dispersion=dispersion(rows))
