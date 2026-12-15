"""The moving-volume identity, including time-dependent spherical controls."""

import json
from math import exp, hypot, pi, sqrt

import numpy as np
import pytest
import sympy as sp

from . import moving_shell as m


def test_lapse_identity_no_static_assumption():
    # Differentiate the tilted slice rather than inserting its Jacobian.
    r, w, b = sp.symbols("r w b", positive=True)
    q = sp.sqrt(1 - r * r)
    x = r * sp.sqrt(1 + b * b * w * w)
    f = 1 - x * x
    t = sp.atanh(b * r * w / q)
    tr, tw = sp.diff(t, r), sp.diff(t, w)
    # Divide volume and rim terms by π. W = (integral of volume) + edge.
    volume = -2 * r * r * f / q * (q * q * tr**2 + (1 - w * w) / r**2 * tw**2)
    edge = r / q * (1 - w * w) * f * tw**2
    slope = sp.factor(tr / tw)
    assert sp.factor(slope - w / (r * q * q)) == 0
    assert sp.factor(volume + sp.diff(edge, r) - sp.diff(edge * slope, w)) == 0
    assert (edge * slope).subs(w, 1) == (edge * slope).subs(w, -1) == 0
    radial = edge * (sp.diff(x, r) - slope * sp.diff(x, w))
    assert sp.factor(radial - b * b * r**4 * (1 - w * w) / (q * x)) == 0


def test_exact_unit_response_without_a_central_singularity():
    # Only integrate the two rims and the space between them. Independently
    # verify the primitive in z of the full angular density in the proof.
    r, w, B, z = sp.symbols("r w B z", positive=True)
    q = sp.sqrt(1 - r * r)
    s = sp.sqrt(1 + B * w * w)
    f = 1 - r * r * s * s
    p = -1 / (r * s * f)
    h = B**2 * w * w * (1 - w * w) / s**2
    volume = -2 * r**2 * (q**2 * s**2 + h) * p / (q * f)
    rim = r**3 * h * p / (q * f)
    lapse = B * r**3 / q * (1 - w * w) / s**2 * sp.diff(p, r)
    density = sp.factor((volume + sp.diff(rim, r) + lapse) * q**3 / r * s**3)
    density = density.subs(w, z / sp.sqrt(1 - B * z * z))
    boundary = (
        -B
        * z
        * (B * z * z + r**4 - 1)
        * ((1 + B) * z * z - 1)
        / (B * z * z + r * r - 1) ** 2
    )
    assert sp.cancel(density - 2 * (1 + B) - sp.diff(boundary, z)) == 0
    for sign in (-1, 1):
        assert boundary.subs(z, sign / sp.sqrt(1 + B)) == 0


@pytest.mark.parametrize("b", [-0.2, 0.08, 0.2])
def test_arbitrary_moving_lapse_and_spatial_geometry(b):
    # In this example a change in radial metric alone also changes the pull.
    def p(t, x):
        return np.sin(7 * t + x) + x

    def n(t, x):
        return t**3 + np.exp(x * t) + np.cos(4 * x - 3 * t)

    def released(t, x):
        gradient = t * np.exp(x * t) - 4 * np.sin(4 * x - 3 * t)
        return x * x * ((1 - x * x) * gradient - 2 * x * p(t, x))

    band = (0.205, 0.45)
    tau = -0.003
    survey = m.measured(band, b, p, n, tau)
    inferred = m.mean(band, b, survey, p, tau)
    direct = m.weighted(band, b, released, tau, 48) / m.weighted(
        band, b, lambda t, x: 1, tau, 48
    )
    assert inferred == pytest.approx(direct, abs=2e-12, rel=0)
    clock = m.measured(band, b, p, lambda t, x: n(t, x) + np.cos(3 * t), tau)
    assert clock == pytest.approx(survey, abs=2e-14)
    assert abs(m.mean(band, b, survey, lambda t, x: 0, tau) - direct) > 1


def test_matching_stationary_surveys_opposite_releases():
    d = m.report()
    saved = json.loads(m.OUT.read_bytes())
    assert saved["compact_current_sha256"] == d["compact_current_sha256"]
    for i, entry in enumerate(d["unit_amplitude_controls"]):
        assert entry["rest_difference"] == entry["rest_alternative"]
        assert entry["corrected_mean"] == pytest.approx(1, abs=2e-13, rel=0)
        assert entry["alternative_mean"] == pytest.approx(
            2 * entry["effective_radius"] ** 2 - 1
        )
        assert entry["alternative_mean"] < -0.60
        assert entry["alternative_mean"] == pytest.approx(
            saved["unit_amplitude_controls"][i]["alternative_mean"]
        )
        for pulse in entry["conditional_predictions"]:
            assert pulse["required_eta_moving_difference"] == pytest.approx(
                entry["moving_difference"] * pulse["energy"] / 4
            )
        u, v = m.BANDS[i]
        assert entry["moving_difference"] == pytest.approx(
            4 * pi * hypot(1, m.TILT) * (1 / sqrt(1 - v * v) - 1 / sqrt(1 - u * u))
        )
        with pytest.raises(ValueError):
            m.mean((u, v), 0, 0, lambda t, x: 0)
    with pytest.raises(ValueError):
        m.surfaces((0.3, 0.999), 0.2)


def test_interior_of_reference_window():
    # Rest cuts used at marks of both moving annuli are inside this rectangle.
    for r in (0.20, 0.48):
        for w in (-1, 1):
            x, t = m.points(r, w, m.TILT, 0)
            assert 0.2 < x < 0.49 and abs(t) < 0.11
    # Nested rest diamonds in the entire rectangle lie in D0 with collar.
    for r in (0.20, 0.49):
        for tau in (-0.11, 0.11):
            lower, upper = [
                0.5 * exp(tau) * sqrt((1 + s * r) / (1 - s * r)) for s in (-1, 1)
            ]
            assert 0.01 < lower < 0.5 - max(m.pulse.WIDTHS)
            assert 0.5 + max(m.pulse.WIDTHS) < upper < 0.99
