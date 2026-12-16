"""Replay all sources and independently check the slopes from displaced spectra."""

import json
from itertools import combinations

import numpy as np

from . import gap_current as c


def test_replay():
    receipt = json.loads(c.OUT.read_text())
    report = c.report()
    assert report["checked"] == receipt["checked"] == 108
    assert len(receipt["profiles"]) == 12
    for key, row in report["profiles"].items():
        old = receipt["profiles"][key]
        n = row["period"]
        assert (
            n
            == old["period"]
            == dict(uniform=2, balanced=4, insert=6)[key.split("_")[0]]
        )
        assert abs(row["gap"] - old["gap"]) < 1e-11
        assert row["positive_flow"]["current"] > 0.23
        for a, b in zip(row["modes"], old["modes"], strict=True):
            np.testing.assert_allclose(
                list(a.values()), list(b.values()), rtol=0, atol=1e-10
            )
            if n == 4:
                assert 0.351 < abs(a["current"]) < 0.354
            else:
                assert abs(a["current"]) < 1e-11


def test_shifted_gap():
    src = json.loads(c.g.INPUT.read_text())["sources"][0]
    for row in src["settings"]:
        s, ix = c.g.guide(src, row)
        u = c.g.step(s, ix)
        n = c.period(s, ix)

        def spectrum(k):
            r = np.vstack((np.eye(n)[-1], np.eye(n), np.eye(n)[0])).astype(complex)
            r[-1] *= (-1) ** (n // 2) * np.exp(1j * k)
            r[0] *= r[-1, 0].conjugate()
            return np.linalg.eigvals(u[1 : n + 1, : n + 2] @ r)

        start = spectrum(0)
        eps = 1e-6
        plus, minus = spectrum(eps), spectrum(-eps)
        for e in plus:
            assert min(abs(minus - e)) < 1e-11
        near = min(abs(a - b) for a, b in combinations(start, 2))
        if n == 4:
            assert near < 1e-12
            split = min(abs(a - b) for a, b in combinations(plus, 2))
            assert (
                abs(split / (2 * eps) - c.trial(u, n)["positive_flow"]["current"])
                < 1e-8
            )
        else:
            assert near > 0.016
            for e in plus:
                assert min(abs(start - e)) < 2e-11
