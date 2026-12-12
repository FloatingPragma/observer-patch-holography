"""Detector-side inversion and independent all-port integration."""

from fractions import Fraction as F
import json

import numpy as np
import pytest
from . import read as r


def test_replay():
    got = r.record()
    assert json.loads(json.dumps(got, default=str)) == json.loads(
        (r.HERE / "record.json").read_bytes()
    )
    assert [s["answer"]["corners"] for s in got["level2"]] == [
        [5, 6, 42, 960],
        [5, 6, 42, 951],
    ]
    assert min(got["level202"]["scores"]) > 0.37
    assert sum(map(abs, got["level202"]["coefficients"])) == 2894


def test_window():
    for n in (1, 5, 39):
        weights, err = r.taper(n)
        assert min(weights) > 0 and sum(weights) == 1

        # Direct T_m evaluation at rational x, including both edges of the band.
        def cheb(m, x):
            a, b = 1, x
            for _ in range(m):
                a, b = b, 2 * x * b - a
            return a

        for x in [F(49, 50), 0, F(7, 11), F(-49, 50)]:
            q = sum(w * cheb(2 * i + 1, x) for i, w in enumerate(weights))
            assert q == err * cheb(2 * n - 1, x * F(50, 49)) and abs(q) <= err
    assert err < F(1, 2000000)


def test_transfers():
    # Compare with forward propagation from each individual seam at once.
    loop = r.group.pulse
    c = loop.charts.sphere_chart("observer 0", "registered", *loop.charts.archive(2))
    C = np.array(
        [[face.get(e, 0) for face in c.curl] for e in range(len(c.seams))], dtype=float
    )
    D = np.eye(len(C))
    mag = np.zeros(C.T.shape)
    areas = np.asarray(c.areas, dtype=float)
    edges, stream = r.reciprocal(c.curl, c.areas, r.PROBES, r.COUNT)
    assert edges == list(np.flatnonzero(np.any(C, axis=1)))
    silent = sorted(set(range(len(C))) - set(edges))
    assert len(silent) == 26
    report = []
    for panel in stream:
        before = mag.copy()
        mag -= C.T @ D / 3
        flux = (mag + before)[:3] / 2
        np.testing.assert_allclose(
            flux[:, edges], np.array(panel, dtype=float), atol=2e-13, rtol=0
        )
        np.testing.assert_array_equal(flux[:, silent], 0)
        report.append(2 * flux @ flux.T)
        D += C @ (mag / areas[:, None]) / 3
    w, err = r.taper(r.COUNT)
    avg = sum(float(q) * m for q, m in zip(w, report, strict=True))
    a = areas[:3]
    expected = np.diag(a) - np.outer(a, a) / sum(areas)
    dist = np.linalg.eigvals(np.linalg.solve(expected, avg))
    assert max(abs(dist - 1)) < float(err)
    # A uniform window of the same length cannot claim this precision.
    assert np.max(np.abs(np.mean(report, axis=0) - expected)) > 1e-3


def test_clock_changes():
    record = json.loads((r.HERE / "record.json").read_bytes())["level202"]
    a = np.array([1.0, 1.0, 5.0, 2.0])
    raw = 2 * np.array(record["products"], dtype=float) / r.SCALE**2
    for case in record["interpolation"]:
        observed = sum(
            w * raw[i] for i, w in zip(record["ages"], case["weights"], strict=True)
        )
        target = np.diag(a) - float(F(case["inverse"])) * np.outer(a, a)
        np.testing.assert_allclose(observed[:3, :3], target[:3, :3], rtol=0, atol=1e-8)
        assert observed[3, 3] - target[3, 3] == pytest.approx(case["excess"], abs=1e-8)


def test_disk():
    from . import disk

    out = disk.record()
    assert json.loads(json.dumps(out, default=str)) == json.loads(
        (r.HERE / "disk.json").read_bytes()
    )
    assert out["sharp_error"] == F(17, 5)
    # Unknown shared gain, one flat and one curved family.
    for x, y, t in [(40, 40, 0), (39, 35, 1), (41, 45, -1)]:
        assert disk.solve(F(1), F(5), F(x), F(y)) == (40, t)
    with pytest.raises(ValueError):
        disk.solve(1, 1, 2, 3)
