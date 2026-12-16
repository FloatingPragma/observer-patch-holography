"""Transfer an opening between adjacent occupied ranks on the full N/P release."""

import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from .moving_ten import SOURCE, route

OUT = Path(__file__).with_suffix(".json")


def charges(phases, x, t):
    """Vacant x-1, occupied rank at x. Yield right-side witnesses (site, stop, twice weight)."""
    a = (phases[x - 1] - t) % 7
    b = (phases[x - 2] - t) % 7 if x > 1 else (a + 1) % 7
    assert a != b
    c = (phases[x] - t) % 7 if x < len(phases) else None
    if a < b:
        yield x - 1, t + a, 5
        yield x - 1, t + a + 1, 7
        if c is not None and c < a:
            yield x, t + c, 2
    else:
        yield x - 1, t + a - 6, 5
        yield x - 1, t + a - 7, 7
        if c is not None and c > a:
            yield x, t + c - 6, 2


def stencil(phases):
    """Envelope for a single step towards the next gap, in half units."""
    envelope = Counter()
    for p in (phases, phases[::-1]):
        for t in range(7):
            totals = Counter()
            for x in range(1, len(p) + 1):
                for y, s, w in charges(p, x, t):
                    totals[y, s - t] += w
            for (_, delay), w in totals.items():
                envelope[delay] = max(envelope[delay], w)
    return envelope


def certificate(kernel, coefficients, targets):
    """Horner evaluation of the probability bound as integer convolutions."""
    weights = Counter()
    scale = 1
    for a in reversed(coefficients):
        out = Counter()
        if weights:
            scale *= 2
        for i, w in weights.items():
            for j, v in kernel.items():
                out[i + j] += w * v
        out[0] += a * scale
        weights = out
    return {
        "stop_weights": [weights[t] for t in range(min(weights), max(weights) + 1)],
        "floor": str(Fraction(scale, targets * weights.total())),
    }


def front(phases, steps=15):
    """Furthest possible hole from the packed last nine, before each first crossing."""
    hole = len(phases) - 9
    crossings = []
    for t in range(steps):
        if hole < len(phases) and phases[hole] == t % 7:
            crossings.append([t + 1, hole, hole + 1])
            hole += 1
    return crossings


def report():
    sites, phases = route()
    kernel = stencil(phases)
    assert set(kernel) == set(range(-6, 7)) and max(kernel.values()) == 7
    return {
        "front_gap_sha256": sha256(SOURCE.read_bytes()).hexdigest(),
        "twice_kernel": [kernel[t] for t in range(-6, 7)],
        "gap_3_or_6": certificate(kernel, [1, 2, 1, 1], 2),
        "gap_6": certificate(kernel, [1, 2, 2, 2, 1, 1, 1], 1),
        "packed_crossings": front(phases),
        "packed_final_holder": sites[449],
        "packed_gap_3_bounds": [str(Fraction(24, 49) ** 3), "1/8"],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
