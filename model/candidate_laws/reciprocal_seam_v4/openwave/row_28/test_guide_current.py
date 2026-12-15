"""Native sector versus local tapes, exact coefficients and contact controls."""

from fractions import Fraction
from math import comb
import json

import numpy as np
import pytest

from ...dynamics import Sector
from . import guide_current as q


def test_signs_against_full_enrolled_release():
    end = 5
    length, j = q.geometry(end)
    edges = [(i, i + 1) for p in range(2) for i in range(p, length - 1, 2)]
    sector = Sector(
        edges, {i: 1 + int(i == j) for i in range(length)}, [0] * (length - 1)
    )
    vacuum = Sector(edges, dict.fromkeys(range(length), 1), [0] * (length - 1))
    assert vacuum.evolve(2 * end)[0] == pytest.approx(1)
    slots = np.array([x.index(2) for x in sector.words])
    data = q.tapes(end)
    for order, profile in enumerate((q.E, q.D)):
        signal = np.zeros(length)
        signal[j : j + 4] = profile
        for t in range(end + 1):
            out = sector.evolve(2 * t, signal[slots])[np.argsort(slots)]
            for place, x in enumerate(out[j : j + 4]):
                # Vacuum plus one coherent mark. Trace all sites except the chosen one.
                for rotation, angle in enumerate([1, 1j]):
                    probability = (
                        abs(1 + np.conj(angle) * x) ** 2 + 1 - abs(x) ** 2
                    ) / 4
                    assert data[t, place, order, rotation] == pytest.approx(
                        probability, abs=2e-12
                    )
    assert np.allclose(q.ordered(q.tapes(end, 0)), 1)
    with pytest.raises(ValueError):
        q.tapes(0)


def test_rational_contact_and_common_probe():
    # Expand finite Fourier modes, independently of the infinite-volume formula.
    size = 129
    phase = np.exp(2j * np.pi * np.arange(size) / size)
    x = np.array([[0, 1], [1, 0]])
    u = np.eye(2) * (1 - 1j) / 2 + (1 + 1j) / 2 * x
    v = np.tile(u, (size, 1, 1))
    v[:, 1, 0] *= phase
    v[:, 0, 1] *= phase.conj()
    step = v @ u
    y = np.ones((size, 2, 1), complex) / np.sqrt(2)
    total = Fraction(1, 2)
    for t in range(65):
        local = y.sum(axis=(1, 2)) / np.sqrt(2)
        result = local.mean() * np.mean((1 - phase.real) * local)
        assert abs(result - q.theory(t)[-1]) < 1e-12
        y = step @ y

    def c(k):
        return Fraction(comb(2 * k, k), 4**k)

    for k in range(1, 200):
        a = c(k)
        total -= a * a / (2 * k - 1) + a * a / (2 * k + 2)
        assert total == a * c(k + 1)
        assert total <= Fraction(1, 2 * k + 2)


def test_replay_and_wrong_reference():
    data = json.loads(q.OUT.read_bytes())
    tape = q.tapes(data["maximum_sweeps"])
    w = q.ordered(tape)
    assert max(abs(w - q.theory(q.HORIZON))) < 1e-12
    ids = data["sampled_sweeps"]
    np.testing.assert_allclose(tape[ids], data["sign_plus_X_Y"], atol=1e-13, rtol=0)
    np.testing.assert_allclose(q.real_array(w[ids]), data["current"], atol=1e-13)
    assert abs(1 + 2 * sum(w[1:770].real) - data["contact_sum_through_769"]) < 1e-11
    assert abs(1 + 2 * q.positive_lag_moment(w)) < 1e-10
    # Symmetric lags have a spurious zeroth moment if the first positive lag is discarded.
    assert 1 + 2 * sum(w[2:770].real) > 0.5
    for row in data["relative_errors"]:
        n = np.arange(row["first_lag"], q.HORIZON)
        err = np.max(abs(1 + np.pi * n * n * q.smooth(w, n).real))
        assert abs(err - row["averaged_max"]) < 1e-9
    flipped = tape.copy()
    flipped[:, :, :, 1] = 1 - flipped[:, :, :, 1]
    np.testing.assert_allclose(q.ordered(flipped), w.conj(), atol=1e-13)
    assert q.ordered(flipped)[1].imag > 0.49


def test_single_count_needs_independent_directions():
    # The all-colour-1 reference gives independent fair X signs at one stop.
    signs = np.array(
        [[1 if (bits >> i) & 1 else -1 for i in range(4)] for bits in range(16)]
    )
    x = signs @ q.E
    y = signs @ q.D
    assert np.mean(x**4) == pytest.approx(2)
    assert np.mean(y**4) == pytest.approx(2.5)
    sample = np.outer(x, y).ravel()
    assert np.mean(sample) == pytest.approx(0)
    assert np.mean(sample**2) == pytest.approx(1)
    assert np.mean(sample**4) == pytest.approx(5)
    for w in [0.25, 0.5, 0.8]:
        pooled = np.sqrt(w) * sample[:, None] + np.sqrt(1 - w) * sample[None, :]
        assert np.mean(pooled**4) == pytest.approx(3 + 2 * (w**2 + (1 - w) ** 2))
