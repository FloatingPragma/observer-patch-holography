"""Independent inversion, finite-area calibration and finite-precision controls."""

from fractions import Fraction as F
import json
from math import pi
from unittest.mock import patch

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_28.light_area import (
    precision,
    read,
)

SAVED = json.loads((read.HERE / "record.json").read_bytes())


def test_receipt():
    assert read.measure() == SAVED


def test_smaller_aperture_and_blank():
    cols, counts, _ = read.survey.restore()
    areas = [F(n, 6) for n in counts]
    for panel in SAVED["panels"]:
        j = panel["face"]
        earlier = [x for (x,) in read.pulse.readbacks(cols, areas, {j: 1}, [j], 7)]
        assert list(map(str, earlier)) == panel["electric"][:8]
        parked = [x for (x,) in read.pulse.readbacks(cols, areas, {}, [j], 7)]
        assert not any(parked)
        assert read.electric_moments(parked, areas[j]) == [1] * 9


def test_regular_normalization():
    # Enumerate lazy steps directly in primitive triangular coordinates.
    dist = {(0, 0): F(1)}
    for n in range(1, 10):
        nxt = {}
        for (x, y), a in dist.items():
            for u, v in [(0, 0)] * 12 + [
                (1, 0),
                (-1, 0),
                (0, 1),
                (0, -1),
                (1, -1),
                (-1, 1),
            ]:
                nxt[x + u, y + v] = nxt.get((x + u, y + v), F(0)) + a / 18
        dist = nxt
        assert dist[0, 0] == read.regular(n)
    assert 2.63061 < pi * float(F(SAVED["regular_area_over_pi"]["64"])) < 2.63062


def test_every_extension_includes_longer_regular_reference():
    moments = read.chebyshev([read.regular(n) for n in range(25)])
    for m in read.WINDOWS:
        lo, hi = read.interval(m, moments, F(1))
        assert lo <= F(SAVED["regular_area_over_pi"][str(m)]) <= hi


def test_precision_at_every_phase():
    assert precision.verify() == 7
    # Independent rational phase samples, including both spectral endpoints.
    for x in [F(1, 2), F(5, 7), F(79, 80), F(1)]:
        v = [F(1), 2 * x - 1]
        while len(v) < 24:
            v.append(2 * x * v[-1] - v[-2])
        exact = 64 * (x**32 - x**64)
        signal = [18 * (1 - x) * u for u in v]
        lo, hi = map(F, precision.rounded_interval(signal))
        assert lo <= exact <= hi
        residual = (
            sum(c * x**j for j, c in enumerate(precision.residual())) / precision.DEN
        )
        assert (
            residual
            == exact
            - sum(c * y for c, y in zip(precision.W, signal, strict=True))
            / precision.DEN
        )
    for panel in SAVED["panels"]:
        lo, hi = map(F, panel["rounded_m32_over_pi"])
        lower, upper = map(F, panel["area_over_pi"]["32"])
        assert lo <= lower <= upper <= hi and pi * float(hi - lo) < 0.021
    with patch.object(precision, "W", [0] * 24), pytest.raises(AssertionError):
        precision.verify()
