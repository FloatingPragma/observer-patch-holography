"""Independent tests of the meeting paths, current phases and frame bound."""

import json
from itertools import pairwise
from math import sqrt

import numpy as np
import pytest

from . import ruler_trial as rt


def test_launch_balance_and_all_neutral_inputs():
    saved = json.loads(rt.OUT.read_bytes())
    data = json.loads(rt.field.OUT.read_bytes())
    replay = json.loads(json.dumps(rt.report()))
    assert saved["priority"] == replay["priority"]
    assert saved["manifest"] == replay["manifest"] == data["manifest"]
    sheets = rt.cr.guide.registration()
    for stop, (r, p) in enumerate(
        zip(saved["panels"], replay["panels"], strict=True), 1
    ):
        for k in ("entry", "holders", "stop", "arrival", "ports", "parked_path"):
            assert r[k] == p[k]
        for k in ("meet", "joint_odd", "phase_x", "phase_y"):
            assert r[k] == pytest.approx(p[k], rel=0, abs=1e-13)
        assert r["stop"] == stop and r["arrival"] == [2, 3]
        assert r["ports"] == [[3, 0], [1, 2], [10, 8]]
        sheet = sheets[r["entry"]]
        path = r["parked_path"]
        assert [path[0], path[-1]] == [sheet[1][i, 0][0] for i in (2, 3)]
        assert set(path).isdisjoint(sheet[0]) and len(set(path)) == len(path)
        rows = {row[1]: row for row in data["rows"][r["entry"]]}
        for i, j in pairwise(path):
            for a, b in ((i, j), (j, i)):
                k = rows[a][6:9].index(rows[b][0])
                assert rows[a][12 + k] != -128
        flux = np.array([0, 1, -2] + [-1] * (len(path) - 3) + [0])
        assert list(np.diff(flux)) == [1, -3, 1] + [0] * (len(path) - 4) + [1]
        g = rt.cr.guide
        s, _, v, pos = g.open_guide(sheet, (2, 3), (1, 2), field=0)
        gates = g.gates(s)
        on = (pos[:, 1] == 1) & (pos[:, 2] == 2)
        for i in range(stop):
            assert not v[on].any()
            v = g.advance(gates[i % len(gates)], v)
        assert not v[(pos[:, 1] == 2) & (pos[:, 2] == 1)].any()
        np.testing.assert_allclose(
            g.effect(v, on), r["meet"] * np.eye(20), rtol=0, atol=1e-13
        )


def test_phase_and_odd_detector():
    rays = rt.charts.booked_generators()[:, :3, :3]
    anti = (np.eye(9) - np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)) / 2

    def read(x, y):
        return float(np.trace(anti @ np.kron(x, y)).real)

    x, y = ((3, 1, k) for k in (10, 11))
    for r in rt.report()["panels"]:
        m = r["meet"]
        assert [o / m for o in r["joint_odd"]] == pytest.approx(
            [0, 0, (7 - sqrt(5)) / 20], abs=1e-14
        )
        assert r["joint_odd"] == pytest.approx(
            [m * read(rays[i], rays[j]) for i, j in zip(x, y, strict=True)], abs=1e-14
        )
        for k, axes in (("phase_x", x), ("phase_y", y)):
            a, b, c = rays[list(axes)]
            lhs, rhs = r[k]
            assert lhs - rhs == pytest.approx(
                2 * m * np.trace(a @ b @ c).imag, abs=2e-14
            )
            assert abs(lhs - rhs) > 0.005
            for sign, p in zip((-1, 1), r[k], strict=True):
                v = np.eye(3) + (sign * 1j - 1) * b
                assert p == pytest.approx(m * read(v @ a @ v.conj().T, c), abs=2e-14)
        assert r["phase_x"][0] < r["phase_x"][1]
        assert r["phase_x"] == pytest.approx(r["phase_y"][::-1], abs=1e-14)


def test_sharp_rotation_floor_and_escape():
    p = rt.charts.booked_generators()[:, :3, :3]
    n = np.stack([2 * p[:, i, j].imag for i, j in ((1, 2), (2, 0), (0, 1))])
    x, y = n[:, [3, 1, 10]], -n[:, [0, 2, 8]]
    q = y @ np.linalg.inv(x)
    np.testing.assert_allclose(q.T @ q, np.eye(3), atol=1e-14)
    assert np.linalg.det(q) == pytest.approx(-1)
    z = x.mean(axis=1)
    opt = q @ (np.eye(3) - 2 * np.outer(z, z) / (z @ z))
    assert np.linalg.det(opt) == pytest.approx(1)
    odds = (1 - ((1 + np.sum(y * (opt @ x), axis=0)) / 2) ** 2) / 2
    floor = json.loads(rt.OUT.read_bytes())["proper_floor"]
    assert floor == pytest.approx(rt.report()["proper_floor"], abs=1e-14)
    assert floor > 0.034
    np.testing.assert_allclose(odds, floor, atol=1e-14)
    for scale in (0, 1):

        def triad(a):
            t = a + (scale - 1) * a.mean(axis=1, keepdims=True)
            return t / np.linalg.norm(t, axis=0)

        a, b = triad(x), triad(y)
        np.testing.assert_allclose(q @ a, b, atol=1e-14)
        if scale == 0:
            np.testing.assert_allclose(opt @ a, b, atol=1e-14)
            np.testing.assert_allclose(a.T @ a, (3 * np.eye(3) - 1) / 2, atol=1e-14)
