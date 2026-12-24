"""What reaches one receiver when every single incoming lane looks unchanged?"""

from collections import Counter
from fractions import Fraction
import json

import numpy as np
from flint import fmpq as Q

from ..hinge.screen import Screen
from . import cut, journal, kernel, prepare, stock
from .interface_trial import require

HOMES = (2, 5, 13, 14, 15, 33, 34, 35)
A, B, C, D = 14, 56, 24, 23
TRAIN = ((C, D), (A, D), (B, C))
BITS = (128, 16, 8, 0)


def read(words, bits):
    # The law returns integers in units of 2^-128.
    scale = 1 << (journal.BITS - bits)
    return tuple((w + scale // 2) // scale for w in words)


def difference(x, y):
    return tuple(a - b for a, b in zip(x, y, strict=True))


def squared(x):
    return sum(t * t for t in x)


def calibrate(blank, left, right):
    a, b = difference(left, blank), difference(right, blank)
    require(all(x * y == 0 for x, y in zip(a, b, strict=True)))
    prediction = tuple(x + y for x, y in zip(left, b, strict=True))
    return prediction, (blank, max(squared(a), squared(b))), min(squared(a), squared(b))


def detect(detector, x):
    blank, threshold = detector
    return int(squared(difference(x, blank)) > threshold)


def measure(detector, rows):
    zero, left, right, both = (detect(detector, row) for row in rows)
    return both + zero - left - right


def forecast(s, h):
    dist = stock.distance(s, h)
    _, region = stock.region(s, {i for i, v in dist.items() if v <= 5})
    hidden = sum(v not in region and d == 6 for v, d in enumerate(stock.corners(s)))
    sign = (int(A in region) - int(C in region)) * (int(B in region) - int(D in region))
    return Fraction(2 * hidden, hidden - 1) ** sign


def observation(s, signs, pair):
    mask = np.zeros(s.n_corners, dtype=bool)
    mask[list(pair)] = True
    op = prepare.prescribe(s, signs, mask)
    books = journal.settle(s, op)
    # Check the wave via the separate vector routing and integer replay.
    waves, _, error = kernel.release(s, op, 6, bits=journal.BITS)
    require(error < Q(1, 2**80))
    observed = {}
    counts = {}
    degree = stock.corners(s)
    for h, book in enumerate(books):
        seen = {}
        for page in book[:6]:
            stock.extend(s, page, seen)
        counts[h] = stock.counts(*stock.remaining(degree, 12, seen))
        raw = book[5].wave
        require(tuple(waves[5, h].flat) == tuple(Q(w, journal.UNIT) for w in raw))
        if h in HOMES:
            for bits in (48, 16, 8, 0):
                for v, w in zip(read(raw, bits), waves[5, h].flat, strict=True):
                    require((abs(w - Q(v, 1 << bits)) + error) * (1 << bits) < Q(1, 2))
        observed[h] = raw
    return observed, counts, cut.digest(books)


def trial(seed, previous=None):
    s = Screen(2)
    signs = stock.signing(s, seed)
    data = [observation(s, signs, p) for p in TRAIN]
    price = [forecast(s, h) for h in range(s.n_homes)]
    detectors = {}
    for h in HOMES:
        for bits in BITS:
            detectors[h, bits] = calibrate(*(read(w[h], bits) for w, _, _ in data))

    data.append(observation(s, signs, (A, B)))
    for h in range(s.n_homes):
        cd, ad, bc, ab = [r[h] for _, r, _ in data]
        require(price[h] == Fraction(ad * bc, ab * cd))
        for k in range(3):
            columns = [w[h][k::3] for w, _, _ in data]
            require(Counter(columns[1:3]) == Counter(columns[::3]))
    results = {}
    for bits in BITS:
        margins = []
        answers = []
        other = []
        for h in HOMES:
            rows = [read(w[h], bits) for w, _, _ in data]
            guess, sensor, margin = detectors[h, bits]
            require(rows[-1] == guess)
            require(squared(difference(guess, sensor[0])) - sensor[1] == margin)
            effect = measure(sensor, rows)
            require(effect == int(margin > 0))
            margins.append(margin)
            answers.append(effect)
            if previous is not None:
                other.append(measure(previous[h, bits][1], rows))
        results[str(bits)] = dict(
            response=answers, minimum_square=str(min(margins)), other_signing=other
        )
    return (
        dict(
            seed=seed,
            spreads=reports(data),
            hashes=[sha for _, _, sha in data],
            ratios={str(h): str(price[h]) for h in range(s.n_homes) if price[h] != 1},
            signals=results,
        ),
        detectors,
    )


def varied(row, bits=48, slots=(1, 2)):
    words = read(row, bits)
    return int(all(len(set(words[k::3])) > 1 for k in slots))


def reports(data):
    groups = [w[5] for w, _, _ in data]
    return {str(bits): [varied(row, bits) for row in groups] for bits in (48, 16, 8, 0)}


def untrained():
    s = Screen(2)
    seed = 14171002
    signs = stock.signing(s, seed)
    data = [observation(s, signs, p) for p in (*TRAIN, (A, B), (A, 125), (20, D))]
    return dict(
        seed=seed,
        spreads=reports(data),
        hashes=[sha for _, _, sha in data],
        reversed=[varied(w[5], slots=(2, 1)) for w, _, _ in data],
        control=[varied(w[5], slots=(0, 2)) for w, _, _ in data],
    )


def survey():
    first, d1 = trial(14170982)
    second, _ = trial(14170992, d1)
    return dict(calibrated=[first, second], untrained=untrained())


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
