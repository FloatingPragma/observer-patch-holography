"""Reach of a proposed continuous interpolation within one contact."""

from fractions import Fraction as F
from math import pi, sqrt
import numpy as np

from ...research.free_records.box import cli
from ...source import check_chart
from .vacuum import modes


def read(mounted=False):
    source = check_chart(mounted)
    chart, sites, c, a, k, v, _, _, _ = modes()
    active = sites[0]
    lam = k / 9
    theta = np.arccos(1 - lam / 2)
    # Hamiltonian logarithm in the real normalized electric and flux pairs.
    j = np.array([[0.0, 1.0], [-1.0, 0.0]])
    from scipy.linalg import expm

    for x, t in zip(lam, theta, strict=True):
        r = sqrt(x)
        log = r * t / np.sin(t) * j @ np.array([[1.0, -r / 2], [-r / 2, 1.0]])
        np.testing.assert_allclose(expm(log), [[1 - x, r], [-r, 1]], rtol=0, atol=1e-14)

    # Rational propagation. One coefficient for each normalized face curl.
    def impulse(x):
        y = [F(0)] * len(x)
        for face, area in zip(chart.curl, chart.areas, strict=True):
            z = sum(sign * x[i] for i, sign in face.items()) / (9 * F(area))
            for i, sign in face.items():
                y[i] += sign * z
        return y

    powers = [[F(i == active) for i in range(len(chart.seams))]]
    for _ in range(12):
        powers.append(impulse(powers[-1]))
    ids = [
        r
        for r, pair in enumerate(chart.seams)
        if not set(pair) & {10, 11, 13} and not powers[1][r]
    ]
    receiver = max(ids, key=lambda r: abs(powers[2][r]))
    assert tuple(chart.seams[receiver]) == (6, 20)
    z = [p[receiver] for p in powers[2:]]
    assert all(x < 0 for x in z)
    # F(s)=I-c1 K-c2 K^2-...; c_(j+1)/c_j <= 1/4 for j>=2.
    tail = F(1, 4) ** (len(z)) * F(4, 3)
    low = -z[0] - tail
    high = sum(-x * F(1, 4) ** i for i, x in enumerate(z)) + tail
    assert low > F(14, 1000) and high < F(22, 1000)
    # Comparison against the free field based at the midpoint of the two writes.
    assert F(1, 36) ** 2 * F(5, 4) ** 2 * (F(53, 4) + 32) < F(1, 4) ** 2
    lower = 3 * F(3, 4) * (F(14, 1000) * F(7, 480) - F(11, 1000) * F(17, 1440))
    # Independent modal check of this source column, including the null response.
    u = c / np.sqrt(a) @ v / np.sqrt(k)
    weights = u[active] * u[receiver]
    for s in np.arange(1, 100) / 100:
        actual = weights @ (np.cos((s + 0.5) * theta) / np.cos(theta / 2) - 1)
        c2 = s * (1 + s) * (1 - s) * (2 + s) / 24
        assert float(low) * c2 < actual < float(high) * c2
    return dict(
        manifest=source["manifest_sha256"],
        source=list(chart.seams[active]),
        eligible=len(ids),
        receiver=list(chart.seams[receiver]),
        powers_1_to_12=[str(p[receiver]) for p in powers[1:]],
        lower_kernel=str(low),
        upper_kernel=str(high),
        one_sign=float(lower),
        phase_contrast=float(2 * lower),
        rate=pi / 4,
    )


if __name__ == "__main__":
    cli(read, __file__)
