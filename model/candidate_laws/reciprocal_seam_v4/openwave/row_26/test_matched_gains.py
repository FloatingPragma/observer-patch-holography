"""Check the interval inversion against complex-step derivatives and rescaling."""

import json
import numpy as np
from . import matched_gains as m
from . import source_metric as s


def test_replay():
    assert m.report() == json.loads(m.OUT.read_text())


def ratios(g, h):
    w = np.linalg.inv(np.linalg.cholesky(g))
    eigenvalues = np.linalg.eigvalsh(w @ h @ w.T)
    return sum(eigenvalues), min(np.diff(eigenvalues)) / np.ptp(eigenvalues)


def test_direct_derivative_and_gauge_control():
    data = m.source.read()
    cases = json.loads(m.OUT.read_text())["cases"]
    transform = np.array([[1, -2, 0], [0, 1, 0], [1, 0, 3]])
    step = 1e-16
    for panel in data["panels"]:
        lo, hi = s.c.read(
            np.array(data["normalizers"], float), np.array(panel["frequencies"], float)
        )
        records = s.records(
            ((lo + hi) / 2, 6 * (hi - lo)), delta=1j * step, x=np.zeros(3)
        )
        p, dp = records[:2]
        for key, y in [
            ("label", s.metric(records)),
            ("position", dp.T @ (dp / p[:, None])),
        ]:
            g, h = y.real, y.imag / step
            t, q = ratios(g, h)
            (item,) = [
                x
                for x in cases
                if x["tag"] == panel["tag"]
                and x["initial_GH"] == panel["initial_GH"]
                and x["reader"] == key
            ]
            for val, field in [(t, "trace"), (q, "gap_ratio")]:
                a, b = map(float, item[field])
                assert a < val < b
            # Reversing the dial and drifting the unit shifts the trace only.
            t2, q2 = ratios(
                transform.T @ g @ transform, transform.T @ (3 * g - 2 * h) @ transform
            )
            np.testing.assert_allclose([t2, q2], [9 - 2 * t, q], rtol=0, atol=1e-8)
