"""Independent charge-flow, local impulse and dispersion checks."""

import json
from pathlib import Path
import numpy as np
import pytest

from ...runner import check
from . import force as f

SAVED = json.loads(Path(f.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(f.read(), SAVED)


def test_signed_geometry():
    from ..joint_field import vacuum

    edges = set(vacuum.modes()[0].seams)
    edges.update({(j, i) for i, j in edges})
    links = list(f.pairwise(f.PATH))
    path = list(f.pairwise(SAVED["bypass"]))
    assert set(map(frozenset, links)).isdisjoint(map(frozenset, path))
    for u in range(-3, 4):
        for pos, site in enumerate(f.PATH):
            charges = dict.fromkeys(range(80), 0)
            charges.update(dict.fromkeys(f.PATH, 1))
            charges[site] = charges[0] = -3
            account = dict.fromkeys(range(80), 0)

            def add(i, j, val):
                assert (i, j) in edges
                account[i] += val
                account[j] -= val

            for i, j, v in SAVED["exterior"]:
                add(i, j, v)
            for k, (i, j) in enumerate(links):
                add(i, j, u + (2 if k < pos else -2))
            for i, j in path:
                add(i, j, u)
            assert account == charges


def test_finite_cone_and_impulse():
    # Direct local propagation without Sector or a detector correction.
    chart = f.wiring()
    for u in range(-3, 4):
        g = np.pi / 4
        h = u / 27
        w = np.hypot(g, h)
        a = np.cos(w) + 1j * h * np.sin(w) / w
        b = 1j * g * np.sin(w) / w
        charges = f.apparatus(chart, u)
        v = np.ones(7, complex) / np.sqrt(7)
        for layer in (0, 1):
            for j in range(layer, 6, 2):
                left, right = v[j : j + 2]
                scale = np.exp(-1j * (g + h * (2 * j - 5)))
                v[j : j + 2] = scale * np.array(
                    [a * left + b * right, b * left + a.conjugate() * right]
                )
            end = 0 if layer else 6
            v[end] *= np.exp(-2j * h * (end - 3))
        actual = charges(np.ones(7) / np.sqrt(7), 2)
        np.testing.assert_allclose(
            v, actual * np.exp(12j * (4 + u * u) / 108), atol=1e-13, rtol=0
        )
        assert abs(v[4] / v[2] - np.exp(-8j * h)) < 1e-13
        # Both readout locations must be insensitive to changing the last input.
        alt = np.ones(7) / np.sqrt(7)
        alt[-1] *= -1
        np.testing.assert_allclose(
            charges(alt, 2)[2:5], actual[2:5], atol=1e-13, rtol=0
        )


def test_kinetic_and_stationary():
    for case in [*SAVED["trials"], SAVED["control"]]:
        p = case["p"]
        m = case["inertia"]
        v = case["mode_velocity"]
        eps = 1e-5
        deriv = (f.predicted(m, p + eps) - f.predicted(m, p - eps)) / (4 * eps)
        assert abs(deriv - v) < 1e-9
        assert abs(f.predicted(m, eps) / eps**2 - 2 / m) < 1e-5
        assert abs(case["post_current"] - v) > 0.003
        # The same signs and populations can be kept, but a copy of the
        # starting charge location removes the cross term in the first shot.
        bad = [dict(x) for x in case["probes"]]
        bad[0]["right"] = [1 / 7, 1 / 7]
        with pytest.raises(ValueError):
            f.two_readings(bad, p)
    assert abs(SAVED["control"]["inertia"] - 2 * np.sqrt(3)) < 1e-12
    assert abs(SAVED["zero"]["p"]) < 1e-12
    assert 1.997 < SAVED["trials"][0]["interval_at_1e-5"][0] < 2
    assert 2 < SAVED["trials"][0]["interval_at_1e-5"][1] < 2.003
