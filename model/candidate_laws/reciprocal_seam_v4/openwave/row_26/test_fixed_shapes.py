"""Independent comparison on ideal and noisy labels of either kind."""

import json

from flint import arb, ctx
import numpy as np
from scipy.linalg import eigvalsh

from . import fixed_shapes as f
from . import source_metric as m


def test_rectangles():
    assert f.report() == json.loads(f.OUT.read_text())


def direct(data, entry, b, low, high):
    """Joint and hidden position Fisher matrices with a complex-step dial."""
    lo, hi = m.c.read(
        np.array(data["normalizers"], float), np.array(entry["frequencies"], float)
    )

    def rate(forms):
        raw = m.jets(forms, np.zeros(3))
        p, dp, _ = m.ratio(raw, tuple(x.sum(axis=0, keepdims=True) for x in raw))
        return np.column_stack((p, dp))

    below = rate((3 * lo - hi) / 2)
    above = rate(hi if b == 12 else (5 * hi - 3 * lo) / 2)
    step = 1e-14
    prob = (1 / 6 + 1j * step) / (1 / 6 + 1 / b)
    plus = (1 - prob) * low * below + prob * high * above
    minus = (1 - prob) * (1 - low) * below + prob * (1 - high) * above

    def fisher(v):
        return v[:, 1:].T @ (v[:, 1:] / v[:, :1])

    return fisher(plus) + fisher(minus) - fisher(plus + minus)


def test_fixed_channels():
    with ctx.workprec(128):
        data = f.mg.source.read()
        for entry in data["panels"]:
            panel = f.measured(data, entry, "0", "0")
            for b in (3, 12):
                blind = direct(data, entry, b, 0.5, 0.5)
                assert np.max(abs(blind)) < 1e-15
                for low, high in ((0, 1), (0.25, 0.625), (0.125, 0.875)):

                    def centre(a, d):
                        return (d - a) / (6 * a + b * d)

                    x, y = centre(1 - low, 1 - high), centre(low, high)
                    g, h = f.matrices(panel, arb(x), arb(y), b)
                    raw = direct(data, entry, b, low, high)
                    expected = eigvalsh(raw.imag / 1e-14, raw.real)
                    scale = 1 + sum((1 + 6 * z) * (1 - b * z) for z in (x, y))
                    shift = 2 * (6 - b) - 6 * b * (x + y)
                    recovered = eigvalsh(
                        np.array(h.tolist(), float), np.array(g.tolist(), float)
                    )
                    np.testing.assert_allclose(
                        scale * recovered + shift, expected, rtol=0, atol=1e-8
                    )
