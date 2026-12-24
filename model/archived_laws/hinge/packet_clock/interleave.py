"""An interleaved two-frequency clock for a periodic Hinge patch."""

from collections import Counter
from fractions import Fraction as Q
import json
from math import gcd
from random import Random

import numpy as np

from ..screen import Screen
from .azimuth import bearing
from .field import unfold
from .front import prepare
from .propagation import distance, toggle
from .registration import LOCAL, steps, unseen
from .rings import SITES
from .survey_panel import links, measured, samples

SEED = 14130226


def direction(w):
    if len(w) != 4:
        raise ValueError("Four consecutive odd readings required")
    g = gcd(*w)
    return tuple(int(k) // g for k in w) if g else None


def predict(w, k):
    x = list(w)
    for _ in range(k):
        x.append(12 * x[-1] - 70 * x[-2] + 972 * x[-3] - 6561 * x[-4])
    return tuple(x[-4:])


def clock(first, last):
    """No packet indices, bearing, identifiers or gains."""
    a, b = direction(first), direction(last)
    if a is None or b is None:
        return None
    shifts = [k for k in range(12) if direction(predict(a, k)) == b]
    return shifts[0] if len(shifts) == 1 else None


def project(w):
    """Two consecutive values in the plus band, in the basis (1,sqrt(2)).

    Algebraic conjugation gives the other band.
    """
    x = [Q(y, 9**i) for i, y in enumerate(w)]
    return tuple(
        (x[i] / 2, Q(9, 32) * (x[i - 1] + x[i + 1] - Q(2, 3) * x[i])) for i in (1, 2)
    )


def advance(pair, k):
    x, y = pair
    for _ in range(k):
        a, b = y
        x, y = y, (2 * a / 3 + 16 * b / 9 - x[0], 8 * a / 9 + 2 * b / 3 - x[1])
    return x, y


def fixed(first, last, k):
    if not any(first):
        return False
    measured = project(last)
    return all(
        (a * 9**k, b * 9**k) == m
        for (a, b), m in zip(advance(project(first), k), measured, strict=True)
    )


def report(words, rng):
    # The odd register never enters the bearing decision.
    d = bearing(words[1:28:2], LOCAL)
    if d is None:
        return None
    n = steps(d)
    events = samples(words)
    arrival = 10 + 2 * int(np.flatnonzero(events)[0])
    x = tuple(map(int, words[::2].sum(axis=1)))
    start = x[:4]
    gain = rng.randint(2, 503)
    input_a = tuple(gain * y for y in start)
    readings = {}
    for mark, offset, lag in (("before", -3, 2 * n - 5), ("after", 3, 2 * n - 2)):
        end = (arrival + offset + 1) // 2
        w = x[end - 4 : end]
        gain = rng.randint(2, 503)
        guess = clock(input_a, tuple(gain * y for y in w))
        readings[mark] = (guess, lag, fixed(start, w, lag))
    # Test all remaining marks and mix each with its preceding normalized cut.
    last = []
    for k in range(1, len(x) - 3):
        w = x[k : k + 4]
        mixed = tuple(a + 9 * b for a, b in zip(w, x[k - 1 : k + 3], strict=True))
        last.append(
            (
                clock(start, w) == k,
                fixed(start, w, k),
                fixed(tuple(2 * v for v in start), mixed, k),
            )
        )
    return n, arrival, readings, last


def collect():
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    s = Screen(5)
    patch = unfold(s, SITES[0], 42)
    sources = unseen(SITES, patch)
    tree = links(s, sources)
    opening, _, code, digest = prepare(s, patch, SEED)
    rng = Random(SEED + 1)
    scores = {}
    for flip in (False, True):
        counts = Counter()
        for h in sources:
            (neighbour,) = tree[h]
            distances = distance(s, neighbour)
            launch = toggle(s, opening, h, np.arange(3)) if flip else opening
            book, _ = measured(s, launch, [] if flip else [h], tree, digest, stop=30)
            for receiver in SITES:
                words = book[:, receiver]
                reading = report(words, rng)
                x, y = patch[h][:2]
                u, v = patch[receiver][:2]
                actual = steps(((x - u) // 2, (y - v) // 2))
                counts["eligible"] += int(3 <= actual <= 6)
                if reading is None:
                    continue
                n, arrival, results, series = reading
                counts["read"] += 1
                counts["front"] += int(n == actual and arrival == 4 * n)
                counts["long"] += int(n >= 5)
                counts["early_neighbour"] += int(distances[receiver] == arrival - 1)
                assert abs(distances[receiver] - arrival) == 1
                for key, (guess, lag, amplitude) in results.items():
                    counts[key + "_right"] += int(guess == lag)
                    counts[key + "_missing"] += int(guess is None)
                    counts[key + "_wrong"] += int(guess is not None and guess != lag)
                    counts[key + "_unit"] += int(amplitude)
                    counts[key + "_disjoint"] += int(guess == lag and lag >= 4)
                for ok, unit, mixed in series:
                    counts["windows"] += 1
                    counts["correct"] += int(ok)
                    counts["unit"] += int(unit)
                    counts["mixed_unit"] += int(mixed)
        scores["frame" if flip else "tree"] = dict(counts)
    return dict(seed=SEED, frame=code, sha256=digest.hexdigest(), scores=scores)


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
