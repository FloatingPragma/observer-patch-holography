"""Reverse seam pilots and forward electric transfers use different initial data."""

import json

import numpy as np

from . import rail_match as m


def test_three_writes_from_registered_faces():
    faces = json.loads(m.FACES.read_text())
    data = json.loads(m.OUT.read_text())
    assert data["denominator"] == 10**6
    assert set(data["panels"]) == {"P", "Q"}
    m.verify(faces, data)
    for name, tap, partial, pilot, held in m.forecast(faces, data):
        assert (tap, faces["areas"][tap]) == {"P": (3, 1), "Q": (6, 2)}[name]
        # Test the omission separately. In both panels every affected
        # reverse pilot loses exactly 1/81 in absolute signed response.
        error = pilot - partial
        np.testing.assert_allclose(error[0], 0, atol=1e-15)
        np.testing.assert_allclose(
            error[1], -pilot[0] * (1 if name == "P" else 2) / 9, atol=1e-15, rtol=0
        )
        assert sum(abs(error[1]) > 0.012) == (3 if name == "P" else 6)
        assert np.isclose(max(abs(error[1])), 1 / 81, atol=1e-15, rtol=0)

        # Independent integer replay, in the signed link order
        # GA AB BC CD DE EH AJ BK DL EF. Difference held readings along
        # each edge, then difference in time to recover the reverse pilot.
        second = {
            "P": [20, 21, 1, 1, -1, 0, -1, 20, 2, -1],
            "Q": [0, -10, -9, -9, -10, 0, 10, -1, 1, -10],
        }[name]
        np.testing.assert_allclose(162 * pilot[1], second, atol=1e-12, rtol=0)
        # A common gain at write two cannot repair the truncated survey.
        i, j = (7, 8) if name == "P" else (3, 8)
        a, b = partial[1, [i, j]]
        residual = abs(a * pilot[1, j] - b * pilot[1, i]) / (abs(a) + abs(b))
        assert np.isclose(residual, 1 / 972, atol=1e-14, rtol=0)
        panel = data["panels"][name]
        scaled = np.rint(1458 * np.array(panel["held"]) / 10**6).astype(int)
        np.testing.assert_allclose(1458 * held, scaled, atol=1e-12, rtol=0)
        gradient = np.array([scaled[i] - scaled[j] for i, j, *_ in data["edges"]])
        np.testing.assert_array_equal(
            gradient[:, 1] - gradient[:, 0], np.array(second) * 9
        )
        np.testing.assert_allclose(
            gradient[:, 2] - gradient[:, 1], 1458 * pilot[2], atol=1e-12, rtol=0
        )
        assert sum(abs(error[2]) > 1e-6) == (9 if name == "P" else 10)
        assert not np.any(scaled[0])


def test_wrong_clock_or_direction_fails():
    faces = json.loads(m.FACES.read_text())
    data = json.loads(m.OUT.read_text())
    for name, _, _, pilot, held in m.forecast(faces, data):
        target = np.array(data["panels"][name]["held"]) / data["denominator"]
        # Using only the second increment forgets the first held field.
        assert max(abs(held[:, 1] - held[:, 0] - target[:, 1])) > 0.27
        assert max(abs(-held[:, 0] - target[:, 0])) > 0.55
        assert max(abs(pilot[0] - pilot[1])) > 0.005


def test_hidden_neighbours_and_stopped_products():
    faces = json.loads(m.FACES.read_text())
    data = json.loads(m.OUT.read_text())
    rows = {i: row[:3] for i, *row in data["local_rows"]}
    for name, panel in data["panels"].items():
        missing = m.next_faces(rows, m.indices(faces), panel["tap"])
        assert sorted(len(d) // 6 for d, _ in missing) == (
            [3] if name == "P" else [1, 5]
        )
        # Recover both displays independently from the signed held bins.
        X, Y = np.rint(np.array(panel["held"])[:, 1:] * [162, 1458] / 1e6).astype(int).T
        dx, dy = X[:, None] - X, Y[:, None] - Y
        assert np.all(dx * dy >= 7 * dx**2)
        # Exact empirical moments, including finite shot noise in the
        # mixture of sites. Independent re-pairing has mean covariance zero.
        n, x, y, xx, xy = panel["stop4"]
        expected = {"P": 10.66890565, "Q": 9.40309273}[name]
        assert abs((n * xy - x * y) / (n * xx - x * x) - expected) < 5e-9
        assert xy - x * y / n > 7 * (xx - x * x / n) > 0
        assert (n * xy - x * y) / (n**2 * int(np.ptp(X)) * int(np.ptp(Y))) > 0.06
        assert 1 / (16 * (n - 1) * 0.06**2) < 2.6e-7
