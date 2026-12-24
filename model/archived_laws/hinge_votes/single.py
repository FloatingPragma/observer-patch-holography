"""A phase and gain comparison on one lane. Do not feed the event match to the reader."""

from itertools import product
from random import Random
import json
import numpy as np
from flint import fmpq as Q
from . import contact, trial

EPS = Q(1, 131072)


def project(row, u):
    v = np.roll(u, 1) - np.roll(u, -1)
    return sum(row) / 7, (u @ row) / 2, (v @ row) / 6


def squared(A, B, a, b):
    X = A - a * B
    return X**2 + Q(8, 5) * b * X * B + 4 * B**2


def sequence(zero, one, two, three, r, n):
    values = [zero, one, two, three]
    for _ in range(4, n + 1):
        values.append((2 - 4 * r * r) * values[-2] - values[-4])
    return values[1 : n + 1]


def sums(first, second, n):
    b = int(np.sign(first))
    a = b * int(np.sign(1 - second))
    if abs(first) != 1 or a == 0:
        raise ValueError("Invalid sum calibration")
    low = (1 - second) / (2 * b * a)
    if not 0 < low < 1:
        raise ValueError("Missing first phase")
    return (
        a,
        b,
        sequence(Q(1), Q(b), second, b * (1 - 4 * low**2) + 2 * a * low, low, n),
    )


def differences(first, second, n):
    b = -int(sum(np.sign(first)))
    u = b * first
    if sorted(u) != [-1, -1, 2] or sum(second) != 0:
        raise ValueError("Invalid first contact")
    v = np.roll(u, 1) - np.roll(u, -1)
    A, B = (u @ second) / 6, (v @ second) / 18
    high = -b * B
    if not (0 < high < 1):
        raise ValueError("Missing second phase")
    a = (1 - A) / (b * high)
    if abs(a) != 1 or squared(A, B, a, b) != 1:
        raise ValueError("Second contact outside calibration")
    P = sequence(Q(1), Q(b), A, b * (1 - 4 * high**2) + a * high, high, n)
    T = sequence(Q(0), Q(0), B, high, high, n)
    return a, b, u, P, T


def calibration(first, second, n):
    a, b, L = sums(sum(first) / 7, sum(second) / 7, n)
    c, d, u, P, T = differences(3 * first - sum(first), 3 * second - sum(second), n)
    if (a, b) != (c, d):
        raise ValueError("Incompatible signs")
    return a, b, u, list(zip(L, P, T, strict=True))


def compatible(x, y, g2, r):
    """Test |x - y sqrt(g2)| <= r exactly, preserving the sign."""
    if y < 0:
        x = -x
    return (
        max(0, x - r) ** 2 <= y * y * g2 and x + r >= 0 and y * y * g2 <= (x + r) ** 2
    )


def positions(table, row, high, known=False):
    a, b, u, predictions = table
    l, A, B = project(row, u)
    g2 = Q(1) if known else squared(A, B, a, b)
    if not (1 - 5 * EPS) ** 2 <= g2 <= (2 + 5 * EPS) ** 2:
        return []
    spread = 0 if known else 5

    def fits(x, y, err):
        return compatible(x, y, g2, (err + spread * abs(y)) * EPS)

    return [
        i
        for i, (z, r, s) in enumerate(predictions, 1)
        if (fits(A, r, 2) and fits(B, s, 1) if high else fits(l, z, Q(3, 7)))
    ]


def read(words, high, seed):
    table = calibration(*words[:2], len(words))
    a, b, u, predictions = table
    rng = Random(seed)
    order = list(range(2, len(words)))
    rng.shuffle(order)
    out = [1, 2] + [None] * (len(words) - 2)
    ties = 0
    for i in order:
        actual = project(words[i], u)
        if actual != predictions[i] or squared(*actual[1:], a, b) != 1:
            raise ValueError("Incorrect phase or gain forecast")
        if positions(table, trial.quantize(words[i]), high, True) != [i + 1]:
            raise ValueError("Known gain failed")
        gain = Q(rng.randrange(100, 201), 100)
        measured = trial.quantize(gain * words[i])
        hits = positions(table, measured, high)
        if hits != [i + 1]:
            raise ValueError(("Unresolved contact", a, b, i, hits))
        out[i] = hits[0]
        if not high:
            z = sum(measured) / 7
            allowed = [
                j
                for j, (f, _, _) in enumerate(predictions, 1)
                if min(f, 2 * f) - EPS * 3 / 7 <= z <= max(f, 2 * f) + EPS * 3 / 7
            ]
            if i + 1 not in allowed:
                raise ValueError("Control discarded the true position")
            ties += int(len(allowed) > 1)
    return out, ties


def majority(votes):
    for x in votes:
        if x is not None and votes.count(x) >= 2:
            return x
    return None


def fault_test(x, high):
    tables = [calibration(x[0, :, j], x[1, :, j], len(x)) for j in range(3)]

    def decode(group):
        votes = []
        for j, t in enumerate(tables):
            hits = positions(t, group[:, j], high)
            votes.append(hits[0] if len(hits) == 1 else None)
        return majority(votes)

    for i in range(2, len(x)):
        for j in range(3):
            mixed = trial.quantize(x[i])
            mixed[:, j] = trial.quantize(x[i - 1, :, j] * Q(7, 5))
            if decode(mixed) != i + 1:
                raise ValueError("One bad lane changed the clock")
            k = (j + 1) % 3
            mixed[:, k] = trial.quantize(x[i - 1, :, k])
            if decode(mixed) != i:
                raise ValueError("Two faults should defeat the majority")


def channel(x, y, j, k, seed):
    reports = []
    tied = 0
    for index, (L, R) in enumerate(product((1, 2), repeat=2)):
        left, ties = read(x[:, :, (j + L) % 3], False, seed + 2 * index)
        right, _ = read(y[:, :, (k + R) % 3], True, seed + 2 * index + 1)
        tied += ties
        reports.append(contact.exchange(x, y, j, k, left, right, seed + index))
    if any(item != reports[0] for item in reports):
        raise ValueError("Incompatible reports")
    fault_test(x, False)
    fault_test(y, True)
    result = reports[0]
    return dict(
        later=result["outward"]["later"] + result["inward"]["later"],
        returns=result["returns"],
        interval=result["interval"],
        sum_only_ties=tied,
        sum_only_trials=4 * (len(x) - 2),
    )


def survey():
    settings = [(2, c, 0) for c in range(3)] + [
        (3, 0, 0),
        (4, 0, 0),
        (4, 2, 1),
        (4, 1, 2),
    ]
    return [contact.experiment(*s, measure=channel) for s in settings]


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
