"""Check the exterior, both-hop phases and independent sharp readout."""

from itertools import combinations, pairwise

import numpy as np
import pytest
from scipy.linalg import expm

from ...runner import check
from . import interleaved as m

SAVED = m.saved(m)


def test_replay():
    check(m.read(), SAVED)


def test_all_mobile_fields():
    data = m.saved(m.step)
    all_sites = data["holders"]
    for count, offset in ((2, 0), (2, 17), (1, 0), (1, 2), (1, -2)):
        residual = np.zeros(5120, int)
        residual[all_sites] = -1
        for j, label in data["held"]:
            residual[j] -= {5: -3, 1: 1}[label]
        for a, b, value in data["fixed"]:
            residual[a] += value
            residual[b] -= value
        if count == 2:
            for route in SAVED["feeds"]:
                residual[route[0]] -= 1
                for a, b in pairwise(route):
                    residual[a] += 1
                    residual[b] -= 1
        for a, b in pairwise(SAVED["bypass"]):
            residual[a] += offset
            residual[b] -= offset
        assert not np.any(np.delete(residual, all_sites))
        for low in combinations(range(m.N), count):
            w = residual[all_sites]
            w[list(low)] += 4
            flux = -w.cumsum()
            assert flux[-1] == 0
            assert (flux[m.N - 1 : -1] == -2).all()
            expected = np.full(m.N - 1, offset - 2 * count)
            for j in low:
                expected[:j] += 4
            np.testing.assert_array_equal(flux[: m.N - 1], expected)


def test_individual_and_joint():
    assert abs(SAVED["independent_price"] - SAVED["chi"]) < 1e-12
    assert abs(SAVED["measured_mass"] - 2) < 1e-12
    assert 10.60 < SAVED["first_zero"] < 10.61
    for trial in SAVED["trials"]:
        observ = trial["reading"]
        v = trial["ports"]
        x, y, z = [m.fringe(v[k]) for k in ("first", "second", "joint")]
        assert abs(z - (x + y) / 2) < 1e-12
        expected = trial["length"] * 32 / 108 if trial["crossed"] else 0
        assert abs(observ["wrapped"] + 2 * np.pi * trial["turns"] - expected) < 1e-12
        assert abs(observ["visibility"] - abs(np.cos(expected / 2))) < 1e-12
        assert 0.188 < min(abs(x), abs(y)) < 0.25
    assert abs(SAVED["marked_reading"]["wrapped"] + 0.25) < 1e-12
    with pytest.raises(ValueError):
        m.infer(0, 20)


def test_nuisance_prices():
    # The trace phase of two simultaneous hops cancels arbitrary one-body
    # site terms, even though detuning changes their transfer magnitudes.
    law, pair = m.prepare(SAVED, 0)
    positions = np.array(sorted(pair, key=pair.get))
    rng = np.random.default_rng(103)
    h = law._generator(law.layers[0])
    for size in (0.0, 0.5):
        site = rng.uniform(-size, size, m.N)
        gate = expm(-1j * (h + np.diag(site[positions].sum(axis=1))))
        for b, c in combinations(m.ACTIVE[1:-1], 2):
            for crossed in (True, False):
                arms = (0, c, b, 20) if crossed else (0, b, c, 20)
                z = m.decode(m.detector(pair, gate, *arms))
                observed = m.infer(z["wrapped"], c - b)[0]
                assert abs(observed - int(crossed) / 108) < 1e-12


def test_sharp_prediction_and_precision():
    f = SAVED["flight"]
    assert f["fronts"] == [10, 14]
    assert abs(f["measured"] - f["forecast"]) < 1e-12
    assert abs(f["measured"] - f["biased"]) < 1e-12
    assert f["measured"] > 0.744 and f["balanced"] < 0.071
    epsilon = 1e-5
    phase_error = 2 * np.arcsin(2 * np.sqrt(2) * epsilon / 0.188)
    assert phase_error < 0.000301
    assert 20 * (2 * 0.0013 + 168 * phase_error / 64) < 0.068
