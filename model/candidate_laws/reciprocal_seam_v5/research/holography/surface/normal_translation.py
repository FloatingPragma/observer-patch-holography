"""Can the 2+1 dimensional surface records support a translation in depth?

Use the positive-frequency measure of the regular patch. For every Wick
contraction add independent *planar* momenta. No 3D direction, sky
quadrature, AdS metric or 3D mass shell enters the frequency reader.
The two and four wave probes are distinct comparisons on the same CFT.
"""

import json
from math import comb, factorial, pi, sqrt

import numpy as np
from scipy.stats import qmc

# Relative surface translations, matched clock lag, and two filter settings.
PROBES = (
    (0.0, 0.0, 0.0, 0.0, 0.0),
    (0.0, 0.0, 0.0, 0.75, 0.75),
    (0.0, 0.0, 0.0, 0.75, -0.75),
    (0.6, 0.0, 0.0, 0.8, 0.0),
    (0.6, 0.0, 0.0, 1.55, 0.75),
    (0.6, 0.8, 0.0, 0.75, 0.75),
    (0.3, 0.4, 0.8, 0.6, 1.2),
    (-0.6, 0.1, -0.4, -0.2, 0.5),
)
SEEDS = (3107, 9811)


def moment(order):
    # Sum of k unit directions with uniform-simplex weights. Integrate
    # the common azimuth and relative phases. Only equal powers of each
    # phase and its conjugate survive. E[(1-|p|^2)^j] follows by expansion.
    from fractions import Fraction as F
    from itertools import combinations_with_replacement

    def radial(k, m):
        total = 0
        for sequence in combinations_with_replacement(range(k), m):
            total += np.prod(
                [comb(2 * sequence.count(i), sequence.count(i)) for i in range(k)],
                dtype=object,
            )
        return F(
            int(total) * factorial(m) ** 2 * factorial(k - 1), factorial(k + 2 * m - 1)
        )

    return {
        k: [
            sum((-1) ** m * comb(j, m) * radial(k, m) for m in range(j + 1))
            for j in range(order + 1)
        ]
        for k in (2, 4)
    }


def waves(k, power, seed):
    # With an exp(-omega) time resolution, each radial frequency is
    # exponential. Ordered uniform spacings sample their conditional shares
    # at fixed total frequency. Each angle is an independent surface angle.
    pts = qmc.Sobol(d=2 * k - 1, scramble=True, seed=seed).random_base2(power)
    shares = np.diff(np.sort(pts[:, : k - 1]), axis=1, prepend=0.0, append=1.0)
    direction = np.exp(2j * np.pi * pts[:, k - 1 :])
    tangent = (shares * direction).sum(axis=1)
    return tangent.real, tangent.imag, np.maximum(0.0, 1 - abs(tangent) ** 2)


def compare(probe, w2, w4):
    # In units of the reference self-reading. Integrate the common energy
    # exactly, using Gamma(2) and Gamma(4) on the two branches. The second
    # divided difference stays regular when the total momentum is null.
    x, y, t, z, w = probe

    def terms(table):
        px, py, s = table
        return (1 + 1j * (t - x * px - y * py)) ** 2, s * (z - w) ** 2, s * (z + w) ** 2

    a, d, e = terms(w2)
    even = np.mean(((a - d) / (a + d) ** 2 + (a - e) / (a + e) ** 2) / 2)
    a, d, e = terms(w4)
    odd = np.mean(
        (2 * z * w / 3)
        * (3 * a * a + a * (d + e) - d * e)
        / ((a + d) ** 2 * (a + e) ** 2)
    )
    return even, odd


def target(row):
    x, y, t, z, w = row
    return 1 / ((1 + 1j * t) ** 2 + x * x + y * y + (z - w) ** 2)


def readings(power, team):
    w2, w4 = (waves(k, power, SEEDS[team] + k) for k in (2, 4))
    z = np.array([compare(row, w2, w4) for row in PROBES])
    return z


def higher(n):
    # Unit equilateral triangle on a common planar slice, distinct points.
    # Count all contractions, normalized by <AA>^(3/2). The derivative
    # under a common normal shift sums the three possible B insertions.
    g = 1 / (4 * pi)
    a, b = sqrt(2), 4 * pi / sqrt(3)
    scale = (2 * a * a * g * g) ** 1.5
    return (
        8 * a**3 * g**3 / (sqrt(n) * scale),
        3 * factorial(4) * b * a * a * g**4 / (sqrt(n) * scale),
    )


def run():
    records = []
    for power in (12, 15, 18):
        readings_by_team = np.array([readings(power, i) for i in range(2)])
        predicted = np.array([target(row) for row in PROBES])
        full = readings_by_team.sum(axis=2)
        mismatch = abs(full - predicted)
        control = abs(readings_by_team[:, :, 0] - predicted)
        records.append(
            {
                "samples_per_branch": 2**power,
                "max_error": float(mismatch.max()),
                "even_only_error": float(control.max()),
                "observer_difference": float(abs(full[0] - full[1]).max()),
                "real": full.real.round(9).tolist(),
                "imaginary": full.imag.round(9).tolist(),
            }
        )
    return {
        "angular_moments": {str(k): [str(x) for x in y] for k, y in moment(6).items()},
        "probes": PROBES,
        "seeds": SEEDS,
        "quadrature": records,
        "triple_and_translation_derivative": {
            str(n): higher(n) for n in (1, 16, 256, 4096)
        },
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
