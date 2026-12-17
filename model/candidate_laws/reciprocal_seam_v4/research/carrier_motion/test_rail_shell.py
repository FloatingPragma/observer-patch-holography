"""Independent convex hull, field pullback and signed aperture checks."""

import json
from fractions import Fraction as F

import numpy as np
import pytest
from scipy.spatial import ConvexHull

from . import rail_shell as m


def read():
    return json.loads((m.HERE / "rail_shell.json").read_text())


def test_energy_replay_and_endpoints():
    doc = read()
    assert m.make() == doc
    for row in doc["cases"]:
        assert sum(map(F, row["electric_magnetic_mixed_over_chi"])) == 4 * row["t"]
        assert F(row["work"]) == F(int(row["six_sum"]) - 11, 243)
        z = row["pilot_centers"]
        assert [F(a) - F(b) for a, b in zip(z["active"], z["parked"], strict=True)] == [
            F(4, 9),
            -F(14, 729),
            -F(4, 81),
            -F(88, 729),
        ]
        start, on, off = row["measurement"].values()
        assert start == on == off


def test_hulls_and_both_source_links():
    doc = read()
    q = 1 / np.sqrt(5)
    u = np.sqrt((1 + q) / 2)
    v = np.sqrt((1 - q) / 2)
    s = np.array([1, 2, 3, 4, 6, 1, 2, 4])
    e = s % 2
    z = np.arange(8) >= 5
    y = e + (2 * e - 1) * z * (1 + np.sqrt(5)) / 2
    for name, r in doc["charts"].items():
        X = np.column_stack(
            [s * u, y * v, v * z * (1 if name == "outward" else 2 * e - 1)]
        )
        np.testing.assert_allclose(X, r["positions"], atol=1e-11, rtol=0)
        hull = ConvexHull(X)
        assert abs(hull.area - r["area"]) < 1e-10
        assert abs(hull.volume - r["volume"]) < 1e-10
        assert abs(sum(r["faces"].values()) - r["area"]) < 1e-9
        for midpoint in [X[[1, 6]].mean(axis=0), X[[3, 7]].mean(axis=0)]:
            gap = hull.equations[:, :3] @ midpoint + hull.equations[:, 3]
            assert max(abs(i) for i in gap) > 0.1 and abs(max(gap)) < 1e-10
        tet = ConvexHull(m.markers(X))
        assert abs(tet.volume - doc["spectator"]["volume"]) < 1e-10
        assert abs(tet.area - doc["spectator"]["area"]) < 1e-10
    raw = doc["matched_trits"]
    raw["CB"][1] += 400
    with pytest.raises(ValueError, match="angular"):
        m.coords(raw)


def test_inverse_face_operator_and_signed_control():
    doc = read()
    p, _ = m.launch(0, 0)
    g = p.chart
    operators = []
    for key in m.TAPS:
        operators.extend(list(g.series(m.dart(key), 2))[1:])
    raw = [[r.get(g.face(*m.dart(d)), F()) for r in operators] for d in m.DARTS]
    info = doc["probe"]
    assert m.flatten(raw) == info["common_response"]
    nominal = doc["spectator"]
    for key, ctrl in info["aperture_controls"].items():
        expected = [list(v) for v in raw]
        expected[2] = [
            h + int(key) * (c - a) / 8 for a, c, h in zip(*raw[:3], strict=True)
        ]
        assert m.flatten(expected) == ctrl["response"]
        assert ctrl["measured"]["volume"] == nominal["volume"]
        assert int(key) * (ctrl["measured"]["area"] - nominal["area"]) > 0.2
    assert info["area_error_limit"] < 0.000437
    # Rigid translations of the detector affect no paired distance.
    X = m.array(doc["charts"]["outward"]["positions"])
    n = m.summary(m.markers(X) + np.array([2, 4, 8]), m.MARKS)
    assert abs(n["area"] - nominal["area"]) < 1e-10
