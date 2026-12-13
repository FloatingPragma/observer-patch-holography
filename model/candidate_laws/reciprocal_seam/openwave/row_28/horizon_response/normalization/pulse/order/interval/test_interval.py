"""The receiver is checked by the sender alone. Include unresolved alternatives."""

from fractions import Fraction as Q
from itertools import product
import json
import numpy as np
import pytest

from . import read as m


def test_record():
    assert json.loads((m.HERE / "record.json").read_bytes()) == m.read()


def test_bias_and_disconnected_control():
    parts = m.apparatus()
    for t in (-123, 0, 0.0003, 11.5, 201):
        full, s = m.trial(t, *parts).T
        for gain in (-2.75, 0.005):
            np.testing.assert_allclose(m.decode(gain * full), s, atol=2e-14, rtol=0)
        # A gain only on one setting changes the result.
        assert np.max(np.abs(m.decode(full * [1, 1, 1, 0.5]) - s)) > 0.02
    with pytest.raises(ValueError):
        m.decode(np.zeros(4))


def test_contrast_against_four_settings_and_weak_drive():
    setup = m.apparatus()
    var, response = 1.25, -0.125
    blank, _ = m.contacts(var, 0, setup)
    for mu in (0, -0.5, 0.5, 3):
        live, _ = m.contacts(var, mu, setup)
        delta = -4 * response * (live - blank)
        np.testing.assert_allclose(
            m.contrast(response, var, mu), delta[:2] - delta[2:], atol=1e-14, rtol=0
        )
    # The smaller component survives even when 1 - cos(2 mu/27) rounds to zero.
    mu = 1e-9
    even, odd = m.contrast(1, 0, mu)
    assert even > 0
    np.testing.assert_allclose(
        [even, odd], [6 * (mu / 27) ** 2, 6 * mu / 27], atol=0, rtol=1e-14
    )


def test_integer_survey_independent():
    # Run the actual free recurrence through all 27 possible first ages.
    _, _, c = m.pair.ground.setup()
    f = m.catalogue(c)
    g = c.astype(object)
    for i in m.pair.ground.SOURCES:
        seen = {i}
        e = np.zeros(len(c), dtype=object)
        e[i] = 1
        b = np.zeros(c.shape[1], dtype=object)
        for n in range(1, 28):
            b = 9 * b - g.T @ e
            e = 9 * e + g @ b
            for j in np.flatnonzero(e):
                if j not in seen:
                    assert f[i, j] == (n, e[j])
                    seen.add(j)
        assert {j for k, j in f if k == i} == seen - {i}
    assert f[130, 188] == (12, 6)
    assert len(f) == 460
    assert all(Q(abs(y), 9**a) >= Q(2, 94143178827) for a, y in f.values())


def test_error_corners_and_duration_ratio():
    rows = json.loads((m.HERE / "record.json").read_bytes())["results"]
    decoded = []
    for row in rows:
        d = np.array(row["live"])
        base = m.decode(d)
        for signs in product((-1, 1), repeat=4):
            readings = d + 2 * m.EPS * np.array(signs)
            assert np.max(abs(m.decode(readings) - base)) < m.uncertainty(d)
        decoded.append(2 * base[:2] - 1)
    theta = np.linspace(0, 2 * np.pi, 10001)
    radii = (1 + np.stack(decoded) @ np.vstack([np.cos(theta), np.sin(theta)])) / 2
    ratio = np.log(radii[1]) / np.log(radii[0])
    assert 25 / 26 < ratio.min() < 1 < ratio.max() < 26 / 25
    assert ratio.max() < 6 / 4


def test_quarter_turn_at_home_does_not_fix_a_phase_origin():
    # The two vectors differ. A particular rotation of the analyser can
    # kill one projected contrast. Its orthogonal mate retains the length.
    rows = json.loads((m.HERE / "record.json").read_bytes())["results"]
    for row in rows:
        c = np.array(row["contrast"])
        d = np.array([-c[1], c[0]]) / np.linalg.norm(c)
        assert abs(c @ d) < 1e-14
        assert abs(c @ np.array([d[1], -d[0]])) > 1e-6


def test_two_copy_deterministic_selection():
    # All nonempty proper events on two independent three-outcome records.
    rows = json.loads((m.HERE / "record.json").read_bytes())["results"]
    for row in rows:
        for p in row["decoded"]:
            single = np.array([p, (1 - p) / 2, (1 - p) / 2])
            joint = np.kron(single, single)
            for bits in product((0, 1), repeat=9):
                if 0 < sum(bits) < 9:
                    assert 1 / 484**2 < joint @ bits < 1 - 1 / 484**2
    aperture = json.loads((m.HERE / "record.json").read_bytes())["aperture"]
    assert Q(aperture["two_flags_ideal"]) > Q(3, 10**100)
    assert Q(aperture["two_flags_c5"]) > Q(2, 10**14)
