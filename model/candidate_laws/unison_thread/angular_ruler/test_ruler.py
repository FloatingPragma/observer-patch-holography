"""Cross-check the measurements, integration, invariant directions and optics."""

import json
from math import exp, sqrt, erf
import shutil

import numpy as np
from scipy.integrate import quad
from scipy.special import erfcx
import pytest

from . import blind, collect, optical, read


def saved(name):
    return json.loads((collect.HERE / name).read_bytes())


def test_products_and_records():
    original = read.report()
    assert original == saved("results.json")
    assert blind.report() == saved("blind.json")
    for key, r in original["starts"].items():
        assert r["excluded"] == [22]
        assert (r["raw"]["linear_log"] > np.log(900)) == (key != "L3-1573002")
        assert r["threshold"]["linear_log"] < np.log(900)
        assert r["threshold"]["blank_log"] > np.log(900)
        follow = saved("blind.json")["starts"][key]
        assert follow["blank_log"] > np.log(600)
        assert follow["linear_log"] < np.log(600)
        assert follow["peer"] == 3


def test_polarization():
    # Condition on T=s+N and integrate out the independent chi-square(2).
    for s in (0, 0.0002, 0.02, 0.8, 2, 4, 9):

        def f(t):
            return 0.5 * exp(-((t - s) ** 2) / 2) * t * erfcx(abs(t) / sqrt(2))

        value = quad(f, -13, s + 13, points=[0, s], epsabs=1e-13)[0]
        assert abs(float(read.polar(s)) - value) < 1e-11
    r = np.geomspace(0.00001, 100, 300)
    assert (np.diff(read.polar(r)) > 0).all()


def test_independent_signs():
    for key, x, y, offers, _, _ in blind.openings():
        r = saved("blind.json")["starts"][key]
        # Build the meridian via double cross product. Recalculate every bit
        # using the one-query reader from Y and the report pair alone.
        for i, point in enumerate(x[1:], 1):
            n = point / np.linalg.norm(point)
            v = np.cross(n, np.cross(x[0], n))
            v *= sqrt(3) / np.linalg.norm(v)
            expected = int(r["bits"][i - 1])
            value = 0
            for direction in (n, (n + v) / 2, (n - v) / 2):
                outcome = blind.answer(y[i], offers[i], direction)
                u = erf((offers[i, 0] - offers[i, 1]) / sqrt(24))
                assert outcome == np.sign(direction @ y[i] - u * np.linalg.norm(y[i]))
                value = 2 * value + (outcome > 0)
            assert value == expected


def test_rotation_and_prefix():
    rot = np.array([[0, 1, 0], [1, 0, 0], [0, 0, -1.0]])
    for _, x, y, z, _ in collect.inputs():
        g, a, b, _ = read.questions(x, y, z)
        idx = len(x) // 2
        h, c, d, _ = read.questions(x[:idx] @ rot, y[:idx] @ rot, z[:idx])
        np.testing.assert_array_equal(g[:idx], h)
        np.testing.assert_array_equal(a[: h.sum()], c)
        np.testing.assert_array_equal(b[: h.sum()], d)
        assert (abs(read.contrast(a)) == 1).all()


def test_windows_and_retiming():
    result = optical.report()
    assert result == saved("optical.json")
    for row in result["starts"].values():
        assert row["template"]["error"] > 0.08
        assert row["meter"]["error_lower"] == 0
    assert optical.sharp(np.array([1, 3, 2, 1.0]))[1] == 0
    assert optical.sharp(np.array([2, 1, 3.0]))[1] == 1 / 3
    q = np.array([1.0, 2.0, 6.0, 6.0, 4.0, 2.0, 2.0, 5.0, 4.0, 6.0, 6.0])
    w, idx, z = optical.choose(q)
    options = []
    for m in (1, 2):
        for i in range(len(q) - 3 * m + 1):
            for j in range(i + m, len(q) - 2 * m + 1):
                for k in range(j + m, len(q) - m + 1):
                    left, y, h = [q[p : p + m].mean() for p in (i, j, k)]
                    x = min(left, h)
                    se = (sqrt(6 + 4 * x) + sqrt(6 + 4 * y)) / sqrt(m)
                    options.append(((x - y) / se, -m, -i, -j, -k))
    assert max(options)[1:] == (-w, *[-i for i in idx])
    assert abs(z - max(options)[0]) < 1e-12


def test_corruption(tmp_path):
    for path, loader, ext in (
        (blind.VIEW, blind.openings, "npy"),
        (collect.VIEW, collect.inputs, "npz"),
    ):
        case = tmp_path / ext
        shutil.copytree(path, case)
        (case / ("L3-1573001." + ext)).write_bytes(b"bad")
        with pytest.raises(ValueError):
            list(loader(case))
