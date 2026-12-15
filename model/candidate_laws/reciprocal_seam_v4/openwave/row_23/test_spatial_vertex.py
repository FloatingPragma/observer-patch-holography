"""Single-transfer calibration, blind spatial inversion and counterexample."""

import json
from math import cos, sqrt

import numpy as np

from . import spatial_vertex as s

DATA = json.loads(s.OUT.read_bytes())
XYZ = np.array(DATA["xyz"])


def banks():
    return zip(
        [-1, 0, -1], DATA["arms"] + [DATA["control"]], [0, 0, 1 / 24], strict=True
    )


def test_replay_and_independent_wavenumber():
    replay = s.report()
    for key in ["arms", "control"]:
        for old, new in zip(
            np.atleast_1d(DATA[key]), np.atleast_1d(replay[key]), strict=True
        ):
            for tag in new:
                assert abs(np.array(old[tag]) - np.array(new[tag])).max() <= 1
    for key in DATA.keys() - {"arms", "control"}:
        assert replay[key] == DATA[key]
    assert s.M.j.m.PATH[5:10] == tuple(s.HOLDERS)
    e = np.diff(XYZ, axis=0)
    assert np.linalg.svd(e[:3])[1][-1] > 0.000299
    assert np.linalg.norm(e[3] @ np.linalg.inv(e[:3]), 1) < 2.37
    for _, bank, _ in banks():
        for j, cal in enumerate(bank["calibration"]):
            assert min(abs(s.harmonic(cal, 2))) > 0.24
            k, step, err, mask = s.read(cal, XYZ)
            angles = s.masks(XYZ)[j]
            expected = angles[:3][::-1] + sum(angles[3:]) - sum(angles[:3])
            np.testing.assert_allclose(mask, np.exp(1j * expected), rtol=0, atol=2e-11)
            if j == 3:
                np.testing.assert_allclose(step, np.pi / 2, rtol=0, atol=2e-11)
                assert -0.02951 < err < -0.02949
            else:
                assert abs(err) < 1e-11 and max(abs(step)) < 2.44
                np.testing.assert_allclose(
                    k,
                    [(0.5, 1.5, 1)[j] * np.pi / abs(XYZ[0, 0]), 0, 0],
                    rtol=0,
                    atol=2e-8,
                )


def test_prices_and_reserved_pulse():
    old = json.loads(s.lv.OUT.read_bytes())
    parked = json.loads(s.M.OUT.read_bytes())
    for f, bank, extra in banks():
        rho = s.M.read(next(row for row in parked["active"] if row["field"] == f))[2]
        pilot = next(r for r in old["pilot"] if r["field"] == -3 - f)
        _, v, _ = s.lv.vectors(pilot, False, 1)
        free = s.lv.actions(v)
        readings, columns, held = s.invert(bank, XYZ, rho)
        masks = [q[-1] for q in readings]
        assert np.linalg.svd([np.ones(3), *masks[:2]])[1][-1] > 0.47
        assert 0.017 < abs(s.harmonic(bank["analyser"])).min()
        assert abs(s.harmonic(bank["analyser"])).max() < 0.052
        assert abs(s.harmonic(bank["gain"])) > 0.062
        for off in (0, 1):
            assert np.linalg.svd(columns[off : off + 5 : 2])[1][-1] > 0.26
        np.testing.assert_allclose(
            np.linalg.norm(columns, axis=1), 1, rtol=0, atol=1e-10
        )
        active = s.lv.actions(columns)
        assert abs(np.linalg.eigvalsh(active)).max() < 1.8
        vertex = active - free
        assert abs(vertex - np.diag([1 / 6, extra, 0])).max() < 1e-9
        rows = np.array([s.contrast(mask) for mask in masks[:3]])
        assert np.linalg.norm(rows, ord=np.inf) < 2.72
        assert abs(np.linalg.det(rows[:2, :2])) > 1.22
        values = rows @ np.diagonal(vertex, axis1=1, axis2=2).real.T / 18
        # Infer the two independent prices without assuming location.
        inferred = np.linalg.solve(rows[:2, :2], 18 * values[:2])
        assert abs(rows[2, :2] @ inferred / 18 - values[2]).max() < 1e-12
        nominal = free - np.angle(rho) * np.diag([1, 0, 0])
        for j, mask in enumerate(masks):
            residual = abs(s.forecast(nominal, mask) - held[j])
            assert abs(s.forecast(active, mask) - held[j]) < 1e-9
            if extra:
                assert residual > 0.018
            else:
                assert residual < 1e-9
        if extra:
            np.testing.assert_allclose(
                values[:, 0], [0.01008119, 0.00725328, 0.00934508], atol=1e-8, rtol=0
            )
        else:
            assert abs(values - 1 / 108).max() < 1e-10


def test_resolution():
    e = 1e-10
    assert (sqrt(3) * 2e-9) / 0.000299 < 0.000012
    column = ((sqrt(3) * e + 1.2e-8 * 0.052) / 0.46 + e) / 0.017 + 6 * 3.4e-9
    assert column < 1.5e-7
    action = 4 * sqrt(3) * column / 0.26 / cos(1.1) ** 2
    assert action < 2e-5
    assert (2.72 * (action + 6e-6) + 1e-6) / 18 < 4.1e-6
