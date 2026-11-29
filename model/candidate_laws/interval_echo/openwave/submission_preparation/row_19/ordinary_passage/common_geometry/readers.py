"""Two ordinary crossing instruments for the same resolved aperture."""

from functools import lru_cache
from math import lcm, prod

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.contrast_memory_spherical_v1 import law
from ..algebra import native_matrices
from ..contacts import instruments

TICKS = 32


def projection_certificate(kappa):
    """Integer columns of each spectral projector, including all head coherences."""
    words, labels, h4, cost2, _ = native_matrices()
    generator = np.array(h4) + 2 * kappa * np.array(cost2)
    heads = [0] + [1 + k for k, (_, d) in enumerate(labels) if abs(d) == 1]
    eye = np.eye(len(generator), dtype=np.int64)
    target = np.diag([1, 0, 0, 0, 0])
    for q in (1, 2):
        energies = (
            (0, kappa, kappa + 1)
            if q == 1
            else (kappa, kappa + 1, 4 * kappa, 4 * kappa + 1)
        )
        denominators = {
            x: prod(4 * (x - y) for y in energies if y != x) for x in energies
        }
        unit = lcm(*(abs(d) for d in denominators.values()))
        gram = np.zeros((5, 5), dtype=np.int64)
        for a, b in ((0, q), (q, 0)):
            start = eye[:, [9 * i + words.index((a, b)) for i in heads]]
            projected, cross = [], {}
            for x in energies:
                v = start.copy()
                for y in energies:
                    if y != x:
                        v = generator @ v - 4 * y * v
                v *= unit // denominators[x]
                np.testing.assert_array_equal(generator @ v, 4 * x * v)
                projected.append(v)
                cross[x] = v[words.index((b, a)) :: 9]
            np.testing.assert_array_equal(sum(projected), unit * start)
            if q == 1:
                for x in energies:
                    for y in energies:
                        if (x - y) % TICKS in (1, TICKS - 1):
                            gram -= 2 * cross[x].T @ cross[y]
            else:
                amp = sum((-1) ** x * v for x, v in cross.items())
                gram += amp.T @ amp
        np.testing.assert_array_equal(gram, 2 * unit**2 * target)
    return target.tolist()


@lru_cache(maxsize=2)
def crossing(kappa):
    """Terminal Born probabilities from actual blank and native write preparations."""
    h, _, _, _, _ = instruments(kappa)
    echo = law.echo()
    heads = [0]
    for word in ((0, 1), (1, 0)):
        written = echo[:, law.SRC.index(word)]
        indices = np.flatnonzero(abs(written) > 1e-10)
        np.testing.assert_allclose(abs(written[indices]) ** 2, [0.5, 0.5], atol=2e-14)
        heads.extend(i // 9 for i in indices)
    assert len(set(heads)) == 5
    readings = {}
    # One held appointment uses the same native swap for both standards.
    step = expm(-2j * np.pi * h / TICKS)
    for q in (1, 2):
        table = np.empty((TICKS, 2, 2))  # time, starting direction, blank or sharp
        for direction, (a, b) in enumerate(((q, 0), (0, q))):
            old, new = (law.SRC.index(word) for word in ((a, b), (b, a)))
            v = np.eye(len(h))[:, [9 * i + old for i in heads]]
            for j in range(TICKS):
                back = np.sum(abs(v[old::9]) ** 2, axis=0)
                across = np.sum(abs(v[new::9]) ** 2, axis=0)
                np.testing.assert_allclose(back + across, 1, rtol=0, atol=8e-12)
                table[j, direction] = [across[0], np.mean(across[1:])]
                v = step @ v
        readings[q] = np.clip(table, 0, 1)
    times = 2 * np.pi * np.arange(TICKS) / TICKS
    single = (-4 * np.cos(times)) @ readings[1].mean(axis=1) / TICKS
    double = readings[2][TICKS // 2].mean(axis=0)
    np.testing.assert_allclose([single, double], [[1, 0], [1, 0]], rtol=0, atol=4e-12)
    return readings
