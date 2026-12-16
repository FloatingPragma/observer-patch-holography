"""Direct angular readings, the rim identity, boundary term and deliberate exclusions."""

import json
from math import pi

import numpy as np
import pytest
import sympy as sp

from . import pair_rim as s


def test_independent_angular_bins():
    # Split every occupied angular interval. The integrands are affine in the
    # direction cosine. Obtain their weights from a direct centred difference.
    for delta in (0, 6):
        idx, g = s.sky.sky.signs.shape(1 / 80, s.N, delta / s.N)
        stops = np.arange(idx.min() - 1, idx.max() + 2)
        labels = 1 / 8 + stops / s.N
        h = (np.pad(g, (0, 2)) - np.pad(g, (2, 0))) * s.N / 2
        for r in (1 / 32, 3 / 32, 1 / 8):
            for m in s.sky.EPOCHS:
                p, mean, current = s.read(delta, r, m)
                gain = 4 * s.N**2 / p**2
                scalar = directed = 0
                for t, amplitude in zip(labels, h, strict=True):
                    lo, hi = (m - t - 0.5 / s.N) / r, (m - t + 0.5 / s.N) / r
                    assert -1 < lo < hi < 1
                    part = (hi - lo) * pi * t * amplitude**2
                    scalar += part
                    directed += part * (lo + hi) / 2
                np.testing.assert_allclose(
                    [mean[0] * gain, current[0] * gain], [scalar, directed], rtol=1e-10
                )


def test_pair_responses_and_outer_control():
    new = s.report()
    old = json.loads(s.OUT.read_text())
    energies = {r["shift"]: r["E"] for r in new["independent_sources"]}
    for entry, prev in zip(new["observations"], old["observations"], strict=True):
        d, r, shift = entry["d"], entry["records"]["R"], entry["shift"]
        ee = energies[0] * energies[shift]
        if abs(d) > r:
            expected = [ee / abs(d), np.sign(d) * ee / d**2, np.sign(d) * ee / d**2]
        else:
            expected = [ee / r, ee * d / r**3, 0]
        for data in (entry, prev, s.rim(d, r, shift, order=72)):
            result = s.decode(data["records"])
            np.testing.assert_allclose(
                list(result.values()), expected, atol=1e-6, rtol=1e-9
            )
            assert data["scores"] == pytest.approx(result)
    first, second, third, shifted, opposite, outer = [
        e["scores"] for e in new["observations"]
    ]
    assert first["dipole"] == pytest.approx(4 * second["dipole"])
    assert shifted["dipole"] == pytest.approx(second["dipole"] * 81 / 80)
    assert opposite["dipole"] == pytest.approx(-shifted["dipole"])
    assert third == pytest.approx(second)
    assert outer["overlap"] == pytest.approx(first["overlap"] * 2 / 3)
    assert abs(outer["cross_flux"]) < 1e-6


def test_single_sphere_identities():
    # r_A=L. After substituting distance t to B, d(cos theta)=-t dt/(Ld).
    radius, d, t = sp.symbols("L d t", positive=True)
    z = (radius * radius + d * d - t * t) / (2 * radius * d)
    for low, monopole, dipole, gradient in (
        (d - radius, 1 / d, radius / d**2, 1 / d**2),
        (radius - d, 1 / radius, d / radius**2, 0),
    ):

        def check(expr, answer):
            actual = sp.integrate(
                sp.cancel(expr * t / (2 * radius * d)), (t, low, radius + d)
            )
            assert sp.factor(actual - answer) == 0

        check(1 / t, monopole)
        check(3 * z / t, dipole)
        check((d - radius * z) / t**3, gradient)
