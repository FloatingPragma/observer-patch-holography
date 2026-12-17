"""A ten-rate symmetric tensor determination with three positive axial filters."""

from fractions import Fraction as F
from functools import cache
from math import sqrt

import numpy as np

from ..sky import sky
from ..skyboost import double, filters, interval
from ..skysource import paired

N = 1 << 32
AXIAL = (1, 3, 5)
MIXED = ((1, 2), (1, 3), (2, 3))


def charge(f):
    n = f.normal
    return f.gain**2 * np.array(
        [n[i] * n[j] * (1 + (i != j)) for i, j in paired.COORDS], dtype=object
    )


@cache
def design():
    u = np.array([[F(i == j) for i in range(10)] for j in range(10)], dtype=object)
    bank = list(filters.survey(True))
    rows = [u[0], *((u[0] + u[i]) * F(1, 2) for i in range(1, 4))]
    rows.extend(charge(bank[i]) for i in AXIAL)
    for i, j in MIXED:
        f = bank[AXIAL[i - 1]]
        v = charge(f) + f.gain**2 * (
            f.normal[0] * u[j] + f.normal[i] * u[paired.COORDS.index((i, j))]
        )
        rows.append(v * F(1, 4))
    a = np.array(rows, dtype=object)
    b = interval.inverse(a)
    assert np.array_equal(b @ a, u)
    h = charge(bank[-1]) @ b
    return a, b, h


@cache
def detectors():
    """Each entry is one question on the surviving six-seat pair."""
    places, occ, turns = double.apparatus()
    questions = [np.eye(4)]
    for axis in "XYZ":
        word, yes, _ = sky.analysis(2, axis)
        v = np.eye(15, dtype=complex)[:, places]
        for j in word:
            v = turns[j] @ v
        seen = v[occ[:, yes].any(axis=1)]
        questions.append(seen.conj().T @ seen)
    bank = list(filters.survey(True))
    survivors = {}
    for idx in (*AXIAL, 9):
        v = np.eye(15, dtype=complex)[:, places]
        for start in (2, 0):
            for op in bank[idx].code:
                if op in "hj":
                    v[occ[:, start + 2 + int(op == "j")]] = 0
                else:
                    v = turns[start + int(op)] @ v
            for k in double.PARK if start == 2 else double.PARK[::-1]:
                v = turns[k] @ v
        survivors[idx] = v
        if idx != 9:
            questions.append(v.conj().T @ v)
    for i, j in MIXED:
        v = survivors[AXIAL[i - 1]]
        # Y-plus is A after three AC visits. Z-plus is A directly.
        # Swap A to C then ask H after one CH visit.
        for k in ([2] * 3 if j == 2 else []) + [2, 2, 3]:
            v = turns[k] @ v
        seen = v[occ[:, 4]]
        questions.append(seen.conj().T @ seen)
    v = survivors[9]
    questions.append(v.conj().T @ v)
    return np.stack(questions)


def trial(pair, q, rng):
    spare = double.spare()
    _, b, h = design()
    expected = q * np.einsum("kij,ji->k", detectors(), pair).real
    assert abs(h.astype(float) @ expected[:10] - expected[10]) < 1e-12
    banks = []
    for p in expected:
        weights = [
            *spare["misses"],
            spare["ready"] * (1 - q),
            spare["ready"] * (q - p),
            spare["ready"] * p,
        ]
        banks.append(rng.multinomial(N, weights).tolist())
    observed = np.array([t[-1] / N for t in banks])
    inferred = b.astype(float) @ observed[:10]
    return {
        "shots": N,
        "counts": banks,
        "corrected_probabilities": [paired.rat(x) for x in expected],
        "tensor_times_readiness": inferred.tolist(),
        "weights": [str(x) for x in h],
        "prediction": float(h.astype(float) @ observed[:10]),
        "observed": observed[10],
        "weight_norm": sqrt(sum(x * x for x in h)),
    }
