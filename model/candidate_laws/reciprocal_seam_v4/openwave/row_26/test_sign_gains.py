"""Cross-check the posterior calculation by subtracting the position Fisher metric."""

import json

import numpy as np

from . import sign_gains as signed
from . import source_metric as m


def test_disjoint():
    assert signed.matched.report() == json.loads(signed.matched.OUT.read_text())
    assert signed.report() == json.loads(signed.OUT.read_text())


def test_reveal_minus_hide():
    def fisher(form):
        raw = m.jets(form, np.zeros(3))
        p, dp, _ = m.ratio(raw, tuple(a.sum(axis=0, keepdims=True) for a in raw))
        return dp.T @ (dp / p[:, None])

    data = signed.matched.source.read()
    for entry in data["panels"]:
        raw = np.array(entry["frequencies"], float)
        mid, slopes = raw.mean(0), 6 * (raw[1] - raw[0])
        _, filters, _ = signed.matched.sb.filters(data, "0")
        g, h = signed.tensors(filters.astype(float), mid, slopes)
        lo, hi = m.c.read(np.array(data["normalizers"], float), raw)
        even, odd = (3 * lo - hi) / 2, (5 * hi - 3 * lo) / 2
        step = 1e-16
        p = 1 / 3 + 2j * step
        extra = (
            p * fisher(odd) + (1 - p) * fisher(even) - fisher(p * odd + (1 - p) * even)
        )
        np.testing.assert_allclose(g, extra.real, rtol=1e-10, atol=1e-15)
        np.testing.assert_allclose(h + 3 * g, extra.imag / step, rtol=1e-10, atol=1e-15)
        blind, _ = signed.tensors(filters.astype(float), mid, np.zeros_like(slopes))
        assert not blind.any()
