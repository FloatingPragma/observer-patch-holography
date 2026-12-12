"""Exact unobserved-field overlaps at a straight optically merged row."""

from math import exp, pi, sqrt
import numpy as np
from scipy.special import roots_legendre

HEIGHT = sqrt(3) / 2
KAPPA = 18
G = HEIGHT / (2 * pi * 1.5**1.5)
RANGES = np.array([2, 3, 4, 8, 16, 32, 64])
TAGS = (0, 1, -3)


def response(gram, q):
    # Path cost order is three hops, then the two overlapping double hops.
    t0, t1, t2, aa, bb = np.exp(-q * q * np.asarray(gram) / (4 * KAPPA))
    return dict(
        overlap=[aa, bb],
        inward=HEIGHT * (aa - bb) / 24,
        mobility=HEIGHT**2 * (t0 + 4 * t1 + t2) / 36,
    )


def images(n):
    # Brillouin coordinates are u along the row and v across rows
    # (per row). Opposite signs of u give the same real image factor.
    z, w = roots_legendre(n)
    u = pi * ((z + 1) / 2) ** 3
    weight = w * 1.5 * ((z + 1) / 2) ** 2
    bulk = np.zeros(5)
    image = np.zeros((len(RANGES), 5))
    e = np.exp(1j * u / 2)
    for v, m in zip(u, weight, strict=True):
        lam = (
            4 * np.sin(u / 2) ** 2
            + 8 * np.sin(u / 4) ** 2
            + 8 * np.cos(u / 2) * np.sin(v / 2) ** 2
        )
        filt = weight * m / (lam**1.5 * np.sqrt(1 - lam / 36))

        def amplitudes(x):
            t = np.exp(1j * x)
            # Coefficients on dual faces at (0,0), (1/2,±1), (1,0).
            a = 1 - e / t
            b = 1 - e**2
            c = e * t - e**2
            return np.array([a, b, c, a + b, b + c])

        direct = amplitudes(v)
        reflected = amplitudes(-v)
        bulk += (abs(direct) ** 2 + abs(reflected) ** 2) @ filt / 2
        cross = (direct * reflected.conj()) @ filt
        image += np.real(np.exp(2j * v * RANGES[:, None]) * cross[None, :])
    return bulk, bulk - image


def result():
    bulk, gram = images(576)
    b2, g2 = images(768)
    assert np.max(np.abs(gram - g2)) < 1e-10 and np.max(np.abs(bulk - b2)) < 1e-10
    assert np.ptp(b2[:3]) < 1e-10 and abs(b2[3] - b2[4]) < 1e-10
    rows = []
    for r, values in zip(RANGES, g2, strict=True):
        d = r * HEIGHT
        row = dict(rows=int(r), range=float(d), costs=values.tolist(), tags={})
        for q in TAGS:
            entry = response(values, q)
            target = (
                HEIGHT**2
                * q
                * q
                * G
                * exp(-q * q * b2[3] / (4 * KAPPA))
                / (768 * KAPPA)
            )
            entry["scaled_inward"] = entry["inward"] * d**2
            entry["limit"] = target
            row["tags"][str(q)] = entry
        rows.append(row)
    return dict(bulk=b2.tolist(), measurements=rows)
