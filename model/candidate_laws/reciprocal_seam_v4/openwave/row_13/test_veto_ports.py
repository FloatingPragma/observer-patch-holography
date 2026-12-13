"""General success channels, wrong counts, decoherence and rate tolerances."""

import numpy as np
import pytest

from . import veto_ports as v


def channel(rng, environment, size=18):
    shape = (environment, size, 6)
    a = rng.standard_normal(shape) + 1j * rng.standard_normal(shape)
    return 0.96 * a / np.linalg.norm(a.reshape(-1, 6), 2)


def bell_by_reference(a, slots):
    # Leave half of the normalized entangled pair untouched, then project.
    total = right = 0.0
    launch = np.eye(6).ravel() / np.sqrt(6)
    target = np.eye(a.shape[1])[slots].ravel() / np.sqrt(6)
    for k in a:
        out = np.kron(np.eye(6), k) @ launch
        total += np.linalg.norm(out) ** 2
        right += abs(target.conj() @ out) ** 2
    return [total, right]


def test_general_channel():
    rng = np.random.default_rng(238374)
    for n in (1, 2, 7):
        slots = rng.choice(18, 6, replace=False)
        for _ in range(5):
            a = channel(rng, n)
            rates = v.decode(*v.ports(a, slots))
            np.testing.assert_allclose(
                rates, bell_by_reference(a, slots), atol=1e-14, rtol=0
            )
    with pytest.raises(ValueError):
        v.ports(2 * a, slots)


def test_copy_a_label_and_wrong_age():
    p = 0.0006
    ideal = np.sqrt(p) * np.eye(12, 6)
    slots = np.arange(6)
    for groups, fraction in (
        ([0] * 6, 1),
        ([0, 0, 0, 1, 1, 1], 0.5),
        (list(slots), 1 / 6),
    ):
        # The environment registers the label group, which nobody reads.
        a = np.array([ideal * (np.array(groups) == k) for k in set(groups)])
        passed, matched, bank = v.ports(a, slots)
        np.testing.assert_allclose([passed, matched], p, atol=1e-15, rtol=0)
        rates = v.decode(passed, matched, bank)
        np.testing.assert_allclose(rates, [p, p * fraction], atol=1e-15, rtol=0)
        if fraction < 1:
            assert v.lower(*rates, 0, 1e-8, 1552) == 0
    wrong = v.decode(*v.ports([ideal], slots + 6))
    np.testing.assert_allclose(wrong, [p, 0], atol=1e-15, rtol=0)


def test_two_quadratures_and_errors():
    # Exchange i and j gives a spurious positive correlation in one basis.
    x = np.eye(6)[[1, 0, 2, 3, 4, 5]]
    a, b, c = v.ports([x], np.arange(6))
    np.testing.assert_allclose(c[0], [np.eye(2), np.eye(2)[::-1]], atol=1e-14, rtol=0)
    p, q = v.decode(a, b, c)
    assert abs(q - 4 / 9) < 1e-14 and p == 1
    # Worst-case signs for the Bell estimate, ignoring positivity constraints.
    eps = 1e-7
    s = np.array([1, -1])
    high, low = v.decode(a + eps, b - eps, c - eps * np.outer(s, s))
    assert abs((q - low) - 11 * eps / 6) < 1e-14
    assert abs((high - low) - (p - q) - 17 * eps / 6) < 1e-14


def test_monitored_bound():
    rng = np.random.default_rng(1378)
    # Multiple environment outcomes in a nearly ideal success operation.
    slots = np.arange(6, 12)
    aim = np.eye(18)[:, slots]
    a = 0.0001 * channel(rng, 3)
    a[0] += 0.017 * aim
    a[2] += 0.01j * aim
    p, q = v.decode(*v.ports(a, slots))
    # A first-split error map bounded by all separate split challenges.
    split = 0.001 * channel(rng, 3)
    impact = split.reshape(-1, 6)
    hit = channel(rng, 1, 6)[0]
    final = (a.reshape(-1, 6) - impact @ hit).reshape(a.shape)
    correct = final[:, slots, :].reshape(-1, 6)
    h = np.linalg.norm(impact) ** 2 / 6
    bound = v.lower(p, q, h, 1e-8, 6)
    assert 0 < bound < np.linalg.svd(correct, compute_uv=False)[-1] ** 2
    for rate, eps, n, minimum in (
        (0.0006, 1e-8, 1552, 0.000405),
        (1e-6, 1e-10, 2220, 2.37e-7),
    ):
        assert v.lower(rate, rate, 0, eps, n) > minimum
