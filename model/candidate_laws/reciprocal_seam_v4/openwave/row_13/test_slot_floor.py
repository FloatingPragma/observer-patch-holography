"""Fast checks of the physical projection and saved numerical certificate."""

from fractions import Fraction as F
from copy import deepcopy
import json

import numpy as np
import pytest
from scipy.sparse import eye
from scipy.sparse.linalg import norm

from . import slot_floor as m


def test_complement_and_native_closure():
    for side, dim in [("N", 6300), ("P", 8400)]:
        g, q = m.complementary(side)
        w, stride, code, fields = g.data
        assert q.shape == (12600, dim) and len(np.unique(code)) == 2520
        assert (w == 0).sum() == len(w)
        assert np.all(np.sum(w == 4, axis=1) == (1 if side == "N" else 2))
        assert norm(q.T @ q - eye(dim)) < 1e-10
        starts = 0 if side == "N" else -3
        assert np.array_equal(
            fields, np.cumsum(np.array(m.c.mobile.m.Q)[w], axis=1) + starts
        )
        # Each column vanishes on summing over the vacancy choices.
        r = w.copy()
        r[r == 0] = 4
        _, i = np.unique(r @ stride, return_inverse=True)
        idx = (i[:, None] * 5 + np.arange(5)).ravel()
        assert norm(eye(12600, format="csr")[idx].T @ q) < 1e-10
        for op in [t[0] for t in g.gates]:
            image = op @ q
            assert norm(image - q @ (q.T @ image)) < 1e-10


def test_all_prices_and_split_consequence():
    records = json.loads(m.OUT.read_bytes())
    m.verify(records)
    assert F(3395, 1000) - F(390, 1000) * F(362, 1000) > F(3253, 1000)
    for side in ("N", "P"):
        altered = deepcopy(records)
        altered[side][0]["residual_max_pico"] = 10**9
        with pytest.raises(AssertionError):
            m.verify(altered)


def test_nonselective_split_copy():
    """Both answers retained. All bounds use rational rates and exact integers."""
    a = F(333, 1000)
    assert 3005 + 390 * 2 * a * (1 - a) > 3069 + 109
    d = json.loads(m.Path(m.band.__file__).with_suffix(".json").read_bytes())
    unit = d["unit"]
    # B and I-B scaled by twice the unit. Price scaled in thousandths.
    scale = 2 * unit
    eye3 = np.eye(3, dtype=object)
    loss = np.diag(np.array([247, 166, 152], dtype=object))
    for row in d["split"]:
        r = np.diag(np.array([2 * x for x in row[:3]], dtype=object))
        j = 0 * r
        for a, b, k in [(0, 1, 3), (0, 2, 5), (1, 2, 7)]:
            t = row[a] + row[b]
            r[a, b] = r[b, a] = 2 * row[k] - t
            j[a, b] = t - 2 * row[k + 1]
            j[b, a] = -j[a, b]
        h = scale * eye3 - r
        v = r @ loss @ r + h @ loss @ h - 2 * j @ loss @ j
        w = (r - h) @ loss @ j + j @ loss @ (r - h)
        # Sylvester for 3.370 I - V - diag(old costs) - .0779 I on two lines.
        rem = [
            (3370 * scale**2 - v[k, k]) * unit
            - (1000 * d["costs"][k] + 779 * unit // 10) * scale**2
            for k in (0, 1)
        ]
        assert rem[0] > 0
        assert rem[0] * rem[1] > (v[0, 1] ** 2 + w[0, 1] ** 2) * unit**2
    e = F(2, 10000)
    assert F(779, 10000) - 2 * F(247, 1000) * e * (2 + e) - F(1, 10000) > F(77, 1000)
