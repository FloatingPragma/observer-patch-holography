"""Check the held charge sectors and one-holder readout, including misses."""

import json
from pathlib import Path

import numpy as np

from . import nine_meter as m

D = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
U = D["unit"]


def test_guide_and_receipt():
    assert D["active"] == [[6, 2], [7, 1, 5], [4, 0], [3]] and U == 10**9
    m.verify(m.read(), D)
    g = m.guide(False)
    assert (g.data[-1][:, :-1] ** 2).sum(1).max() <= 172
    assert 4 * (np.sqrt(172) + 3) ** 2 / 108 + 8 * np.pi / 2 < 23
    assert 2 * 23 * np.sqrt(2) / 0.995 < 70
    assert 70 * 2e-7 + 1e-8 < 0.0001
    for field in (-1, 0):
        gg = m.guide(False, field)
        for i, (swap, ix) in enumerate(gg.gates):
            assert (
                np.max(abs(gg.d[:, i] - (g.data[-1][:, i] + field) ** 2 / 108)) < 1e-14
            )
            assert np.max(abs(gg.d[:, i] - gg.d[ix, i])) > 0
    b = m.determinants(g)
    assert np.linalg.norm(b[:, 0] - g.det) < 1e-12
    assert np.linalg.norm(b @ b.T - 2 * np.eye(5)) < 1e-12
    assert np.linalg.norm(3 * abs(b.T @ b) - 1 - 2 * np.eye(10)) < 1e-12


def test_placements_cost_and_controls():
    for name, target, floor, p0, release in [
        ("N", 0, 3.284, 0.01522, 0.425003936),
        ("P", 1, 3.363, 0.01056, 0.497929103),
    ]:
        a = D[name]
        f0, f1 = np.array(a["duration"]) / U
        cost = 0
        for i, z in enumerate(a["stops"]):
            cost += sum(z["square"]) / U / 108 + np.pi / 2 * sum(z["odd"]) / U
            p = np.array(z["profile"]) / U
            assert abs(sum(p[:-1]) - target) < 1e-8 and p[-1] == -target
            assert z["square"][-1] == 9 * target * U
            if not target:
                assert p[4] > 0.0085 and max(p[[2, 3, 5, 6]]) < -0.119
                assert min(p[[0, 1, 7, 8]]) > 0.074
            assert z["even"] / U - 0.00001 > 0.791
            assert z["round_robin"] / U - 0.00001 > 0.237
            assert z["split"][0] / U + 0.00002 < p0 < 1 / 9
            assert abs(sum(z["split"]) / U - 2) < 6e-9
            b = z["best_layout"] / U + 0.00001
            assert b > max(z["split"]) / U
            assert b * (f0 - 0.0001) + (1 - b) * (f1 - 0.001) > floor > f0 + 0.0001
            assert abs(z["changed_charge"] / U - (release if i == 2 else 0)) < 1e-8
            assert z["old_lines"] == a["stops"][0]["old_lines"]
        assert abs(cost - f0) < 2e-8
    n, p = D["N"], D["P"]
    assert n["stops"][0]["old_lines"][0] / U > 0.0322
    assert p["stops"][0]["old_lines"][1] / U > 0.0885
    assert (n["symmetric_duration"][0] - p["symmetric_duration"][0]) / U < -0.135
    assert (n["duration"][0] - p["duration"][0]) / U > 0.189


def contrast(panel):
    a, b, c, d = np.array(panel["terminal_L"]).T / U
    assert np.max(abs(a + b - c - d)) < 2.1e-9
    return ((a - b) + 1j * (d - c)) / 2, (a + b) / 2


def test_forecast_from_two_terminal_delays():
    t = np.array(D["sweeps"])
    assert t.tolist() == [0, 1, 8, 32, 64]
    for key, beat in [("ports", -0.012760746), ("shifted", 0.620345105)]:
        r = D[key]
        z, mean = contrast(r)
        measured = np.angle(z[1] / z[0])
        assert min(abs(z)) > 0.00729
        assert np.max(abs(mean - mean[0])) < 2e-9
        assert np.max(abs(z[0] * np.exp(1j * t * measured) - z)) < 1e-7
        assert abs(measured - beat) < 2e-7
        assert abs(measured - (r["phase"][0] - r["phase"][1]) / U) < 2e-7
        df = (r["duration"][0] - r["duration"][1]) / U
        assert df > 0.189 and df - measured > 0.202
        assert abs(z[0] * np.exp(1j * df) - z[1]) > 0.0014
    z, mean = contrast(D["switched"])
    assert abs(z[2]) - abs(z[0]) > 0.046 and mean[2] - mean[0] > 0.040
    # With absolute frequency errors 1e-6 at calibration.
    assert 2 * np.arcsin(2**0.5 * 1e-6 / 0.00729) < 0.00039
    assert -0.012761 + 1 / 3 > 0
