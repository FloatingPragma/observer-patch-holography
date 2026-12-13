"""Read both collective dispersion branches using a finite aperture of arrivals."""

from itertools import combinations
from math import asin, atan, cos, hypot, pi, sin

import numpy as np

from ...research.free_records.box import cli
from ...research.strings import study
from ..local_energy.binding import apparatus
from .invariant import align


def parameter(n, k, upper):
    if k == 0:
        assert upper
        return 0.5
    a = n * cos(k) / sin(k)
    u = a + (-1 if upper else 1) * hypot(a, hypot(n, 1))
    return (1 + u) / 2


def sweep(v, words, width):
    idx = {w: i for i, w in enumerate(words)}
    for p in (0, 1):

        def move(j):
            return j + 1 if j % 2 == p else j - 1

        for j in range(p, width - 1, 2):
            i0 = [i for i, w in enumerate(words) if j in w and j + 1 not in w]
            i1 = [idx[tuple(move(x) if x == j else x for x in words[i])] for i in i0]
            tmp = (v[i0] - v[i1]) * (1 + 1j) / 2
            v[i0] -= tmp
            v[i1] += tmp
    return v


def readout(n, k, upper):
    t = parameter(n, k, upper)
    width = n + 4
    words = list(combinations(range(width), n))
    center = words.index(tuple(range(2, n + 2)))
    right = words.index(tuple(range(4, n + 4)))
    u = np.full(len(words), 1 / np.sqrt(len(words)))
    v = np.array([study.amplitude(w, t) for w in words])
    v /= np.linalg.norm(v)
    z = np.array([1, -1, 1j, -1j])
    launches = u[:, None] + v[:, None] * z
    scale = np.linalg.norm(launches, axis=0)
    start = launches / scale
    end = sweep(start.copy(), words, width)
    # The requested central alternative has every predecessor in this window.
    p = abs(np.stack((start[center], start[right], end[center]))) ** 2
    a, b, c = (p * scale**2) @ z.conj() / 4
    lam = c / a
    spatial = b / a
    g = atan(1 / n)
    energy = 2 * (g + (1 if upper else -1) * asin(sin(g) * cos(k)))
    assert abs(lam - np.exp(-1j * energy)) < 2e-12
    assert abs(spatial - np.exp(2j * k)) < 2e-12
    left = n * n / 4 + t * t
    other = n * n / 4 + (t - 1) ** 2
    return dict(
        tags=n,
        branch="upper" if upper else "lower",
        k=k,
        t=t,
        energy=energy,
        signed_inertia_counts=(-1 if upper else 1) * 7 * n / 2,
        mean_span_mode=study.compactness(n, left + other, left * other)[1],
        overlap=float(abs(a)),
        scale_squared=(scale**2).tolist(),
        probabilities=p.tolist(),
        sweep=[float(lam.real), float(lam.imag)],
        cell=[float(spatial.real), float(spatial.imag)],
    )


def read(mounted=False):
    chart = apparatus(mounted)
    assert len(chart["layers"]) == 7 and align(chart["priority"])[1] == 0
    return dict(
        release=chart["release"],
        manifest_sha256=chart["manifest_sha256"],
        window=chart["sites"][220:233],
        settings=["1", "-1", "i", "-i"],
        rows=["central input", "two links right at input", "central after sweep"],
        tests=[
            readout(n, k, upper)
            for n in (1, 2, 3, 9)
            for upper in (False, True)
            for k in ([0.0] if upper else []) + [pi / 24, pi / 12, pi / 6]
        ],
        rest_energy=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
