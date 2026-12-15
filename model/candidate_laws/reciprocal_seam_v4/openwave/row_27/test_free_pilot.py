"""No time fit. Compare the sector calculation with direct repeated half exchanges."""

import json
import numpy as np
import pytest
from . import free_pilot as f


def test_counted_flights():
    data = json.loads(f.OUT.read_bytes())
    raw = data["arms_by_case"]
    full, pure, det = f.native()
    np.testing.assert_allclose(full, np.array(raw) / data["grid"], rtol=0, atol=4e-12)
    s = f.contrast(raw)
    t = np.array(data["thresholds"])
    assert np.all((s - t[..., None]) * [-1, 1, -1, 1] > 0.03)
    assert np.all(np.min(np.asarray(raw)[..., 0], axis=(1, 2)) / f.SCALE > 1e-4)
    clean = data["simple_launch"]
    np.testing.assert_allclose(pure, clean["predicted_counts_per_trial"], atol=1e-10)
    np.testing.assert_allclose(det, clean["determinants"], atol=1e-10)
    assert np.all((f.contrast(pure) - 0.5) * [-1, 1, -1, 1] > 0.139)
    b, c = np.array(clean["synthetic_counts"]).T
    # Verify the saved synthetic sample, independent of RNG/library version.
    assert min(b) > 400000 and max(b) < clean["trials_per_stop"]
    assert np.all((b - 32 * c) * [-1, 1, -1, 1] > 0)
    assert min(abs(c / b - 1 / 32)) > 0.0085
    assert 8 * np.exp(-2 * min(b) * 0.0085**2) < clean["risk_below"]
    with pytest.raises(ValueError):
        f.contrast([[0, 0]])


def test_direct_guide():
    # Reconstruct all two-mark probabilities from a hand-ordered guide and a polarizer.
    # A,B and E,F move first. No hidden draw over which pair was used.
    a = np.zeros((7, 2), complex)
    a[4, 0] = 1j / np.sqrt(2)
    a[5] = 0.5
    layers = [[0, 4], [3, 5], [2], [1]]
    obs = json.loads(f.OUT.read_bytes())["simple_launch"]
    check = []
    for j in range(1, 24):
        for e in layers[(j - 1) % 4]:
            pair = a[e : e + 2]
            a[e : e + 2] = (pair + 1j * pair[::-1]) / (1 + 1j)
        if j in obs["writes"]:
            colours = (abs(a[[3, 5]]) ** 2).sum(axis=0) / 2
            check.append([colours.sum() / 4, colours[1] / 32])
    np.testing.assert_allclose(
        check, obs["predicted_counts_per_trial"], rtol=0, atol=1e-10
    )


def test_alternative_ages_and_controls():
    # Unequal record gaps, genuine projected geodesic and a nontrivial change of centre.
    s = np.array([-0.9, -0.4, 0.1, 1.3])
    x = 0.26 * np.cosh(s)
    z = (x - 0.6) / (1 - 0.6 * x)
    assert (z[0] > z[1] > z[2]) and z[2] < z[3]
    assert not max(z[::2]) < min(z[1::2])
    data = json.loads(f.OUT.read_bytes())
    left = data["arms"][0]
    # Without the second mark component the constant private answer has no crossings.
    branch = f.pair(left, f.RANKS[0], 4, (7, 15, 19, 23))
    k = f.tap(branch, (1, 0))
    assert min(k[:, 0, 0].real) > 0 and np.max(abs(k[:, 1])) < 1e-12
