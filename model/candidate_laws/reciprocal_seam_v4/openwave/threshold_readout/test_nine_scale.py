"""Compare exact single-cut harmonic inversion to a separate shaped pulse."""

import json
from pathlib import Path

import numpy as np

from . import nine_scale as t

D = json.loads(Path(t.__file__).with_suffix(".json").read_bytes())


def response(name, p, k):
    a = np.array(D[name]["response"]) / D["unit"]
    cuts = np.arange(p, 8, 2)
    masks = np.array(
        [
            [
                t.clock(s + n)[:, None] - t.clock(s)[None, :]
                for n in range(1, t.STOP + 1)
            ]
            for s in range(4)
        ]
    )
    rows = np.zeros((4, 4))
    for ii, i in enumerate(cuts):
        for jj, j in enumerate(cuts):
            r = a[:, :, i, j][masks[:, :, i, j] == 2 * k]
            assert len(r) > 0 and np.ptp(r) < 2e-9
            rows[ii, jj] = r[0]
    assert np.max(abs(rows - rows.T)) < 2e-9
    return rows


def test_reader():
    t.verify(t.read(), D)
    assert 2 * abs(t.W).sum() < 18.57
    np.testing.assert_allclose(
        2 * np.sin(np.arange(1, 10)[:, None] * t.THETA) @ t.W,
        np.arange(1, 10),
        atol=1e-12,
        rtol=0,
    )
    for name in "NP":
        a = np.array(D[name]["cut0_at_three_from_1"]) / D["unit"]
        assert (
            abs((a[:9] - a[9:]) @ t.W - D[name]["response"][0][2][0][1] / D["unit"])
            < 1e-8
        )


def test_simultaneous_profiles():
    shapes = np.array([[1, 1, 1, 1], [1, -1, 1, -1], [1, 1, -1, -1]]) / 2
    for name in "NP":
        for p in (0, 1):
            for k in (1, 2, 3):
                h = response(name, p, k)
                v = h @ shapes.T
                for j, i in enumerate(range(p, 8, 2)):
                    row = next(
                        a
                        for a in D[name + "_probe"]
                        if a["cut"] == i and a["elapsed"] == 4 * k
                    )
                    y = np.array(row["reports"]) / D["probe_unit"]
                    assert max(abs(v[j] - (y[:3] - y[3:]) / 2e-5)) < 1e-7
                large, fine, other = np.diag(shapes @ v)
                if k == 1:
                    assert max(abs(large - x) for x in (fine, other)) < 2e-9
                if k == 2:
                    assert large > other > fine
                    if name == "P":
                        assert fine < -0.208 if p == 0 else fine > 0.445
                    else:
                        assert large > 3.383 and 0.147 < fine < 0.148
