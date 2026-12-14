"""Use the resolved visit and the full guide independently of the local decoder."""

import json
from math import pi
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from . import fork_mixture as m
from . import fork_price as f


def test_pinned():
    data = m.read()
    assert data == json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
    raw = json.loads(m.RAW.read_bytes())
    for model in ("registered", "changed"):
        direct = raw[model]["direct"] / raw["unit"]
        mixed = data[model]["pooled"]
        assert mixed["variance"] - mixed["variance_error"] > 0.00637
        for row in [*data[model]["lines"], mixed]:
            assert abs(direct - row["crossing"]) <= row["crossing_error"] + 1e-10
            assert row["crossing_error"] < 1.7e-7 and row["variance_error"] < 3.4e-7
            if row is not mixed:
                assert abs(row["variance"]) < row["variance_error"]
                assert row["other_weight_bound"] < 0.000111
            if model == "registered":

                def law(chi):
                    g = pi / 4
                    w = np.hypot(g, 4 * chi)
                    return (g * np.sin(w) / w) ** 2

                assert law(0.009263) < row["crossing"] - 1.7e-7
                assert row["crossing"] + 1.7e-7 < law(0.009255)
    with pytest.raises(ValueError, match="equal"):
        m.local(*([1 / 7] * 4))


def test_direct_gate_and_mixed_guide():
    s = f.setup()
    leaf, hub, other = [
        next(i for i, w in enumerate(s.words) if s.owners[w.index(5)] == j)
        for j in (0, 4, 8)
    ]
    a, b, c = [expm(-1j * s._generator(layer)) for layer in s.layers]
    sweep = c @ b @ a
    lam, lines = np.linalg.eig(sweep)
    t = abs(b[leaf, hub]) ** 2
    assert min(abs(lam[:, None] - lam + np.eye(7)).ravel()) > 0.219
    probabilities = abs(lines[leaf]) ** 2
    rng = np.random.default_rng(44)

    def records(v, gate):
        p, r = abs(v[[leaf, hub]]) ** 2
        pulses = []
        for z in (-1j, 1j):
            x = v.copy()
            x[leaf] *= z
            pulses.append(abs((gate @ x)[leaf]) ** 2)
        return np.array([p, r, *pulses])

    for _ in range(10):
        x = rng.normal(size=7) + 1j * rng.normal(size=7)
        x /= np.linalg.norm(x)
        # The local calibration survives arbitrary coherences and populations.
        assert abs(m.local(*records(x, b))[0] - t) < 1e-12
        weights = rng.dirichlet(np.ones(7))
        rates = records(lines, sweep) @ weights
        r, u, v = m.local(*rates)
        assert abs(r - t) < 1e-12
        posterior = weights * probabilities / rates[0]
        # Pairwise phase dispersion in the actual seven stationary lines.
        variance = (1 - t) * (posterior @ abs(lam[:, None] - lam) ** 2 @ posterior) / 2
        assert variance > 1e-4 and abs(variance - (1 - t - u * u - v * v)) < 1e-12

    # Rephasing another leaf matches all four readings without stationarity.
    source = lines[:, np.argmax(abs(lines[other]) ** 2)]
    fake = source.copy()
    fake[other] *= -1
    np.testing.assert_allclose(records(source, sweep), records(fake, sweep), atol=1e-14)
    assert abs(np.vdot(fake, sweep @ fake)) ** 2 < 0.95
