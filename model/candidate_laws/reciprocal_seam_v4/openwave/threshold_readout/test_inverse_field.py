"""Exact tail certificates, a filtered null and native cancellation trials."""

import json
from pathlib import Path

import numpy as np

from . import inverse_field as m

D = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
BASE = json.loads(Path(m.source.__file__).with_suffix(".json").read_bytes())


def test_replay_and_separation():
    m.verify(m.read(), D)
    assert D["holders"][:7] == [
        1557806147,
        1557806144,
        1557804672,
        1557804864,
        1557804352,
        1557806464,
        1557806848,
    ]
    assert D["manifest"] == (
        "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
    )
    for name in "NP":
        table = D[name]
        pos = np.asarray(table["constant"]) / D["ratio_unit"]
        neg = np.asarray(table["alternating"]) / D["ratio_unit"]
        assert neg[0, 0] > 1.20 * pos[0, 1]
        assert neg[1, 1] < 1.06 * pos[1, 0]
        if name == "P":
            assert neg[1, 1] < 0.96 * pos[1, 0]
        else:
            assert neg[1, 0] > pos[1, 1]
        # Independent finite transform without row or column shifts.
        b = m.align(BASE[name]["response"])
        for z, result in ((0.2, pos), (0.2j, neg)):
            y = np.linalg.inv(sum(z**i * x for i, x in enumerate(b)) / m.UNIT)
            for shift, (low, high) in zip((0, 2), result, strict=True):
                v, w, p, q = [y[shift + i, shift + j] for i, j in m.EDGES]
                ratio = v * w / (p * q)
                assert abs(ratio.imag) < 1e-12 and low < ratio.real < high


def test_static_interactions_can_change_every_raw_reading():
    ratios = []
    signals = []
    for z in (0.2, 0.2j):
        # Unequal local memory, frequency-dependent propagation and filters.
        d = np.arange(4)
        kernel = (d[:, None] + d + 1) * z ** abs(d[:, None] - d)
        kernel += np.diag(20 + (1 + d) * z**2)
        y = (1 + d[:, None] * z**2) * np.linalg.inv(kernel) * (1 - (2 + d) * z**2)
        signals.append(abs(y))
        v = np.linalg.inv(y)
        a, b, c, e = [v[i, j] for i, j in m.EDGES]
        ratios.append(a * b / (c * e))
    assert abs(signals[1] - signals[0]).min() > 1e-8
    np.testing.assert_allclose(ratios, 15 / 16, atol=1e-11, rtol=0)


def test_predictions_on_fixed_drives():
    for name, contrast in [("N", 0.08556214), ("P", 0.13100716)]:
        panel = D[name]
        b = m.align(BASE[name]["response"])
        drive = m.train(b)
        blind = b.copy()
        blind[5:] = 0
        alt = m.train(blind)
        np.testing.assert_array_equal(alt[:, :, 0], drive[:, :, 0])
        # The response to the common first five rows is a single isolated output.
        for k in range(6):
            y = sum(b[j] / m.UNIT @ (drive[k - j] / m.UNIT) for j in range(k + 1))
            if k < 5:
                expected = np.zeros_like(y)
                if k == 0:
                    expected[3] = 1
                np.testing.assert_allclose(y, expected, atol=1e-8, rtol=0)
        assert drive[5, 0, 0] > 0 > drive[5, 0, 1]
        np.testing.assert_allclose(y[0], [contrast, 0], atol=1e-7, rtol=0)
        means = np.asarray(panel["means"]) / D["mean_unit"]
        observed = (means[:, 0] - means[:, 1]) / (2 * m.EPS)
        np.testing.assert_allclose(observed, y[0], atol=1e-7, rtol=0)
        weight = np.max(abs(drive / m.UNIT).sum((0, 1)))
        assert weight < 6.9 and 4.5 * (9 * weight) ** 3 * m.EPS**2 / 6 < 0.000019
        assert m.source.clock(11)[0] == 5 and m.source.clock(15)[0] == 7
        assert np.all(abs(np.diagonal(m.vertices(b, 2)[2], 2)) > 0.09)
