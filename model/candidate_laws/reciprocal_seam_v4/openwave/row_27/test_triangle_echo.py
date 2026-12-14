"""Direct five-count field replay, including the untagged flux on each source arm."""

from fractions import Fraction as F
from itertools import product
import json
from math import asin

import numpy as np

from . import triangle_echo as e
from ..row_26 import cap_mix


def test_records_and_resolution():
    data = json.loads(e.OUT.read_bytes())
    assert data == json.loads(json.dumps(e.read()))
    b = np.array(data["incidence"])
    np.testing.assert_array_equal(b.T @ b, 3 * np.eye(3) - 1)
    anchors = np.array(
        [[F(x) for x in row] for row in data["two_count_calibration"].values()]
    )
    assert (9 * anchors).tolist() == [[0, 1, 0], [0, 1, 1]]
    gram = 81 * anchors @ b.T @ b @ anchors.T
    assert gram.tolist() == [[2, 1], [1, 2]]
    for key, arms in data["by_weight"].items():
        w = F(key)
        for name, rows in arms["echo"].items():
            result = [[F(x) for x in row] for row in rows]
            if name == "cancel" and w == 1:
                assert result == [[0] * 3, [0, F(-2, 1701), F(-1, 1701)]]
            else:
                assert result[0][1] >= F(1, 972)
        assert [F(x) for x in arms["echo"]["single"][0]] == [
            0,
            (1 + w) ** 2 / 729,
            w * (1 + w) / 729,
        ]
    err = F(4, 10**7) / F(2, 10)
    assert err < F(1, 20000) < F(1, 972) - err
    assert asin(float(3 * err * 729)) < 0.0044


def test_uninterrupted_mirror_on_each_flux_preparation():
    ref = json.loads(e.OUT.read_bytes())
    src, g, _, _, _ = cap_mix.chart_data()
    assert src == ref["source"]
    c = g["curl"]
    ids = list(e.PORTS)
    # Zero impulse, both relative signs and held half-height second pulse.
    settings = [(0, 0)] + list(product((-1, 1), (-1, 1, -0.5, 0.5)))
    inc = np.array(ref["incidence"])
    for key, anchor in ref["two_count_calibration"].items():
        q = np.zeros((len(c.T), 2))
        q[127, :] = 1
        p = np.zeros_like(q)
        for j in range(2):
            p -= c.T @ (c @ q) / 3
            q += p / (3 * g["area"][:, None])
            q[int(key), 0] += p[int(key), 0]
            want = np.zeros(3) if not j else [float(F(x)) for x in anchor]
            np.testing.assert_allclose(p[ids, 0] - p[ids, 1], want, atol=1e-14, rtol=0)
    for weight, panel in ref["by_weight"].items():
        k = np.ones(len(c))
        k[123] = float(F(weight))
        lap = c.T @ (k[:, None] * c)
        np.testing.assert_array_equal(lap[np.ix_(ids, ids)], 7 * np.eye(3) - 1)
        for name, drive in e.SENDS.items():
            expect = np.zeros((5, 3))
            expect[3:] = [[float(F(s)) for s in row] for row in panel["echo"][name]]
            for skip_two in [False, True]:
                # Each setting uses on+, on−, off+, off−. No observation before the chosen stop.
                p = np.repeat(c[[123, 171]].T @ np.array(settings).T, 4, axis=1)
                q = np.zeros_like(p)
                q[ids] = np.outer(drive, np.tile([0.1, -0.1, 0.1, -0.1], len(settings)))
                mask = np.tile([1, 1, 0, 0], len(settings))
                for j in range(5):
                    p -= lap @ q / 3
                    q += p / (3 * g["area"][:, None])
                    if j != 1 or not skip_two:
                        q[e.RELAY] += mask * p[e.RELAY]
                    signals = np.vstack([p[ids], inc @ q[ids]])
                    score = signals.reshape(6, -1, 4) @ np.array([5, -5, -5, 5])
                    target = expect[j]
                    if skip_two:
                        response = np.array(panel["legs"], dtype=object)
                        leg = np.array([[float(F(s)) for s in row] for row in response])
                        target = (
                            (drive @ leg[:, 2]) * leg[:, 1] if j == 4 else np.zeros(3)
                        )
                    assert np.max(abs(score[:3] - target[:, None])) < 1e-12
                    first = j == (
                        4 if skip_two or (name == "cancel" and weight == "1") else 3
                    )
                    if first:
                        assert (
                            np.max(abs(score[3:] - inc @ target[:, None] / 3)) < 1e-12
                        )
