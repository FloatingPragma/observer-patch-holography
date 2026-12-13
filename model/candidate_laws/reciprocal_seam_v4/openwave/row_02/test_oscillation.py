"""Direct many-word evolution versus two independent return-clock calculations."""

import json
from math import acos, cos, hypot, pi, sin
from pathlib import Path

import numpy as np

from ...runner import check
from . import oscillation as o


def test_replay_and_held_stops():
    data = o.read()
    check(data, json.loads(Path(o.__file__).with_suffix(".json").read_bytes()))
    assert data["electron_rest_energy"] is None
    fit = data["fit"]
    low, high = fit["folded_radians_per_sweep"]
    assert data["predicted_beat"][0] < low < high < data["predicted_beat"][1]
    assert 1.98831 < low and high < 1.98832
    assert fit["charged_floor"] > 0.28893
    for series in data["settings"]:
        for row, (a, b) in zip(series[2:], fit["predicted_split"], strict=True):
            assert b-a < 0.0001
            assert a - o.ERROR < o.mean(row, (0, 1, 0)) < b + o.ERROR
    # Charge, which end held it and the phase of the preparation have
    # different effects even after a successful calibration at the first stop.
    for name in ("asymmetric", "same_sign", "copied"):
        series = data[name]
        assert abs(series[0][1] - data["settings"][0][0][1]) < 2*o.TRIALS*o.ERROR
        assert series[2][1]/o.TRIALS > 0.1
    assert data["neutral"][2][1] == 0


def test_closed_plane_through_both_contacts():
    _, links = o.wiring()
    path = o.PATH
    g, d = pi/4, 1/24
    w = hypot(g, d)
    z = cos(w)*cos(d-g) - d/w*sin(w)*sin(d-g)
    angle = acos(z)
    amplitude = (g*sin(w)/w)**2/(1-z*z)
    end = np.diag(np.exp(-1j*np.array([2*d, 2*g])))
    centre = np.exp(-1j*(g+d))*(
        cos(w)*np.eye(2) - 1j*sin(w)/w*np.array([[d, -g], [-g, -d]])
    )
    for k in range(4):
        s = o.book(links, o.PATHS[0], k)
        p, q = o.alternatives(s, 5)
        first = (p-q)/np.sqrt(2)
        second = first[s.swaps[s.edges.index((path[1], path[2]))]]
        basis = np.stack((first, second), axis=1)
        phase = np.exp(-1j*(k*k+(3-k)**2)/108)
        for t, matrix in [(1, phase*end), (2, phase**2*centre@end)]:
            direct = np.stack([s.evolve(t, v) for v in (first, second)], axis=1)
            np.testing.assert_allclose(direct, basis @ matrix, atol=1e-14, rtol=0)
        for n, row in zip(o.STOPS, o.outcomes(s), strict=True):
            assert abs(row[1] - amplitude*sin(n*angle)**2) < 1e-13
            assert abs(row[0] - row[2]) < 1e-13
