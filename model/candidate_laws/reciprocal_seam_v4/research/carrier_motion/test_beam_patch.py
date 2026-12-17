"""Check the proposed beam metric directly, without the reduced field equations."""

from itertools import product

import numpy as np
import sympy as s

from . import beam_patch as beam
from . import six_cuts as cuts
from .test_motion import same, saved


def test_same_guide_and_fifth_write_trigger():
    result = beam.make()
    same(result, saved("beam_patch"))
    cal = result["calibration"]
    assert cal["detector_check"] < 1e-10
    assert abs(cal["curvature"] - 1) < 0.00025
    assert max(abs(np.array(cal["predicted_pair"]) - cal["unused_pair"])) < 0.000014
    # Independent calculation from pre-trigger signals, with the endpoints
    # gated directly in the guide calculation.
    sky = cuts.sky
    taps = sky.guide.tapes(sky.guide.HORIZON)
    signals = sky.guide.ordered(taps)
    r = np.array(saved("six_cuts")["panels"]["0"]["input_words_and_calibration"])
    r[:, 8] = np.array(cal["fifth_write_hit"]) / (2 * cal["determinant_unit"])
    d = [
        1 / sky.sky_read(r[i], r[j], signals, n=cuts.N).real
        for i, j in zip(*np.triu_indices(8, 1), strict=True)
    ]
    assert np.max(abs(np.array(cal["reciprocal_pairs"]) - d)) < 1e-8


def test_full_curvature_and_image_shape():
    # Compute all connection and curvature coefficients through first
    # order, then contract with actual orthonormal-frame vectors.
    t, x, y, z, d, h = s.symbols("t x y z d h", real=True)
    coord = [t, x, y, z]
    u = t**4 / 10 - x * t**3 / 4 - h * t**3
    v = -3 * t**4 / 20 + x * t**3 / 4 + h * t**3
    a = [u, u, v, v]
    signs = [-1, 1, 1, 1]
    idx = range(4)
    g = [signs[i] * (1 + 2 * d * a[i]) / t**2 for i in idx]
    inv = [signs[i] * t**2 * (1 - 2 * d * a[i]) for i in idx]

    def linear(expr):
        return s.expand(expr).coeff(d, 0) + d * s.expand(expr).coeff(d, 1)

    def dg(i, j, k):
        return g[i].diff(coord[k]) if i == j else 0

    gamma = {
        (i, j, k): linear(inv[i] * (dg(i, k, j) + dg(i, j, k) - dg(j, k, i)) / 2)
        for i, j, k in product(idx, repeat=3)
    }
    r = {}
    for i, j, k, l in product(idx, repeat=4):
        if i == j or k == l:
            continue
        q = (
            gamma[i, l, j].diff(coord[k])
            - gamma[i, k, j].diff(coord[l])
            + sum(
                gamma[i, k, w] * gamma[w, l, j] - gamma[i, l, w] * gamma[w, k, j]
                for w in idx
            )
        )
        v0 = linear(g[i] * linear(q))
        if v0 != 0:
            r[i, j, k, l] = v0
    for j, k in product(idx, repeat=2):
        val = linear(sum(inv[i] * r.get((i, j, i, k), 0) for i in idx))
        assert (
            s.expand(
                val
                - (3 * g[j] if j == k else 0)
                - d * t**2 * [1, -1, 0, 0][j] * [1, -1, 0, 0][k]
            )
            == 0
        )

    # Include the shift in the normalized physical screen and tangent.
    def area_component(direction, e):
        projection = 0
        for (i, j, k, l), value in r.items():
            coeff = direction[i] * e[j] * direction[k] * e[l]
            if coeff != 0:
                weight = t**4 * (1 - d * (a[i] + a[j] + a[k] + a[l]))
                projection += coeff * linear(weight * value)
        assert s.simplify(projection.subs(d, 0)) == 0
        return s.expand(projection).coeff(d, 1)

    for c in (0, 1, -1, 1 / s.sqrt(5)):
        b = s.sqrt(1 - c * c)
        k = [1, c, b, 0]
        first = area_component(k, [0, -b, c, 0])
        second = area_component(k, [0, 0, 0, 1])
        assert s.simplify(first + second - t**4 * (1 - c) ** 2) == 0
        shape = s.expand((second - first) / 6)
        assert s.simplify(t * shape.diff(x) + t**4 * (1 - c * c) / 2) == 0
        if c == 0:
            assert shape.diff(h) != 0
            # An arbitrary inherited plane-symmetric vacuum tide cancels.
            assert s.simplify(shape.subs(x, x + t / 16) - shape + t**4 / 32) == 0


def test_gain_obstruction_with_a_flat_control():
    t, h, x = s.symbols("t h x", positive=True)

    # On three parallel null lines the co-directed second derivative
    # is zero. Opposite readings from such a gain must interpolate.
    def second(f):
        return s.expand(
            f.subs({t: t + h, x: x + h}, simultaneous=True)
            - 2 * f
            + f.subs({t: t - h, x: x - h}, simultaneous=True)
        )

    assert second(2 * t**3) == 12 * t * h**2

    def along(f, sign):
        return f.diff(t) + sign * f.diff(x)

    # Constant background gain: the required opposite reading is
    # constant and the obstruction disappears.
    f = (t - x) ** 2 / 4
    assert along(f, 1) == 0 and along(along(f, -1), -1) == 2
    assert second(along(along(f, -1), -1)) == 0


def test_apparent_curvature_on_unchanged_cones():
    from . import beam_control as control

    result = control.make()
    same(result, saved("beam_control"))
    data = saved("beam_control")
    calibration = control.json.loads(beam.FILES[2].read_bytes())
    gain = np.array(calibration["gain_coefficients"])
    axis = np.array(calibration["flat_frame"])[1, 1:]
    ctr = np.array(calibration["point"])
    for row in data["rows"]:
        x = ctr + row["scale"] * (cuts.settings() - ctr)
        d, dd = control.limit(x, gain, axis)

        # Independently vary the reciprocal correlation itself. Evaluate
        # the spare reading after projecting onto the six chosen rows.
        def observe(a, d=d, dd=dd):
            j = np.ix_(cuts.SIX, cuts.SIX)
            b = np.zeros_like(d)
            mask = ~np.eye(8, dtype=bool)
            b[mask] = 1 / (1 / d[mask] - a * dd[mask] / d[mask] ** 2)
            return np.array(
                [
                    cuts.curvature(b[j])[0],
                    b[5, 6] - b[5, cuts.SIX] @ np.linalg.solve(b[j], b[cuts.SIX, 6]),
                ]
            )

        ep = 1e-6
        expected = row["continuum"]
        measured = (observe(ep) - observe(-ep)) / (2 * ep)
        assert np.allclose(
            measured,
            [expected["curvature_slope"], expected["residual_slope"]],
            atol=5e-7,
            rtol=0,
        )
        assert abs(expected["blank_curvature"] - 1) < 1e-10
        assert abs(expected["spare_residual"]) < 1e-13
        assert (
            abs(row["guide"]["curvature_slope"] - expected["curvature_slope"]) < 0.001
        )
        assert -43 < row["guide"]["curvature_slope"] / row["scale"] ** 2 < -41
        # A gain variation alone has exactly zero rank residual.
        da = np.arange(8) - 4
        assert (
            abs(control.sensitivity(d, d * (da[:, None] + da))["residual_slope"])
            < 1e-12
        )
        assert row["guide"]["residual_slope"] < -3.0e-7
    assert data["rows"][-1]["guide"]["blank_curvature"] > 1.14
