import json
import numpy as np
import pytest
from . import field_shape as f


def test_directions():
    data = json.loads(f.OUT.read_bytes())
    assert data == f.forecast()
    assert len(data["access"]["incident"]) == 6
    for row in data["predictions"]:
        h = f.F(row["h"])
        c = np.array([float(f.F(y)) for y in row["same_time"]])
        d = np.array([float(f.F(y)) for y in row["squared_ranges"]])
        lag, t, axial, gap = f.infer(c)
        assert abs(gap) < 1e-13 and abs(axial * t**2 - 1) < 1e-13
        if h != 1:
            assert abs(c[0] - c[1]) > 0.0039
            assert (c[0] > c[1]) == ((h > 1) == (row["metric"] == "dual"))
        for i, (x, y, t, z, w) in enumerate(
            f.surface_probes(h, row["metric"] == "dual")
        ):
            r = x * x + y * y + (z - w) ** 2
            assert abs(r - d[i]) < 1e-13
            assert abs(f.translate(r, t) - c[i]) < 1e-12
            mirror = x * x + y * y + (z + w) ** 2
            even = (f.translate(r, t) + f.translate(mirror, t)) / 2
            if h == 1 and i == 0:
                assert abs(even - 7 / 16) < 1e-12


def test_offset_dilation_and_gain():
    w = [1.0, 1.37, 0.62]
    for h in f.LEVELS:
        for dual in [True, False]:
            out = []
            for (i, j), d in zip(
                ((0, 1), (0, 2), (1, 2)), f.ranges(h, dual), strict=True
            ):
                scale = (w[i] + w[j]) / 2
                lag = 0.13 - i * 0.05
                gain = 2.3 + i + j
                a, b = [
                    gain * f.translate(float(d) / scale**2, (lag + shift) / scale)
                    for shift in [0, w[i]]
                ]
                q, r = f.clock_pair(a, b)
                assert abs(q * w[i] ** 2 - d) < 1e-12 and abs(r - w[j] / w[i]) < 1e-12
                out.append((q, r))
            (t, k), (a, u), (b, v) = out
            assert abs(k * v - u) < 1e-12 and abs(k * k * b - t - a) < 1e-12
    with pytest.raises(ValueError):
        f.clock_pair(f.translate(1, -0.5), f.translate(1, 0.5))


def test_field_and_names():
    from . import word_ranges as r, dual_face as d

    c = r.chart()
    for j, i, k in f.access()["incident"]:
        assert {i, k} == set(c.seams[j])
        assert (
            c.sides[j][0][0] == c.sides[j][1][0]
            and c.sides[j][0][1] + c.sides[j][1][1] == 0
        )
    names = np.array(d.t.pair.WORDS)
    for h in d.HOLD:
        a, w = d.ensemble(*d.dial(h), d.FACES[0])
        rates = np.array(a, float) ** 2 @ np.array(w, float)
        for label in [1, 2, 3]:
            np.testing.assert_allclose(
                rates @ (names == label), 1 / 3, rtol=0, atol=1e-13
            )
