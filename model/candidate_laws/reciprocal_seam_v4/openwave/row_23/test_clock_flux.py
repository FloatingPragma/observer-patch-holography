"""Independent raw terminal comparisons and sharp localization controls."""

import json

import numpy as np

from . import clock_flux as f


def test_transport_and_every_face():
    n = f.w.step.N
    d, _, x = f.clocks()
    assert x[-1] == 497.5 and np.min(np.diff(x)) > 0
    np.testing.assert_array_equal(np.diff(x + (d - 2.5) / 2), 2.5)
    for k in range(2):
        for j in range(1 - k, n - 1, 2):
            v = np.zeros((n, 1), complex)
            v[j - 1 if j else 2] = 1
            z, q, _, current = f.layer(v, k)
            _, after, _, _ = f.layer(z, 1 - k)
            assert abs(current[j] - (0.5 if j else -0.5)) < 1e-14
            np.testing.assert_allclose(
                after - q, -np.diff(np.r_[0, current, 0]), rtol=0, atol=1e-14
            )
            assert np.all(q >= 0)


def raw_cut(t):
    """Replay the original interleaving until each endpoint's own appointment."""
    layers, _ = f.w.calendar()
    pair = f.w.aligned(f.w.prepare(22, 1), back=True)
    counts = (31 + 5 * t - f.clocks()[1]) // 2
    for now in range(1, counts.max() + 1):
        bonds = layers[(now - 1) % 5]
        assert all((counts[i] >= now) == (counts[i + 1] >= now) for i in bonds)
        group = tuple(i for i in bonds if counts[i] >= now)
        pair = f.w.apply(pair, group)
    v, y = pair
    n = len(v)
    joint = y.reshape(n, n, -1)
    assert np.linalg.norm(joint[:62]) < 1e-13 and np.linalg.norm(v[:62]) < 1e-13
    return np.column_stack(
        (joint.swapaxes(0, 1).reshape(n, -1) / np.sqrt(1 + np.linalg.norm(y) ** 2), v)
    )


def odd(v, edge, turned=None):
    if turned is not None:
        # Only the two rows of the analyser can change.
        sl = slice(turned, turned + 2)
        row = v[sl]
        v = v[edge : edge + 2].copy()
        v[int(edge < turned)] = ((row + 1j * row[::-1]) / (1 + 1j))[int(turned < edge)]
        edge = 0
    # On two consecutive colours the odd probability is read by the
    # antisymmetric projection. Outside these slots the sign is even.
    return float(np.linalg.norm(v[edge] - v[edge + 1]) ** 2 / 2)


def prefix_score(v, end):
    total = 2 * odd(v, 0)
    for i in range(1, end + 1):
        a = i - i % 2
        total += odd(v, a) + 2 * odd(v, 2 * i - 1 - a, a)
    return total


def test_untouched_terminal_and_blank():
    saved = json.loads(f.OUT.read_text())
    for name, value in f.report().items():
        if isinstance(value, str):
            assert value == saved[name]
        else:
            np.testing.assert_allclose(value, saved[name], rtol=0, atol=1e-13)
    x = raw_cut(4)
    z = raw_cut(6)
    a = prefix_score(x, 59)
    b = prefix_score(z, 58)
    assert prefix_score(x[:, -1:], 59) == prefix_score(z[:, -1:], 58) == 0
    np.testing.assert_allclose(
        [a, b], [saved["first_through_59"], saved["forecast"]], rtol=0, atol=1e-13
    )
    assert b - a > 1.33e-5
    assert saved["length"] > 5.5
    j, k = saved["held_currents_65_79"]
    assert k > 1.22e-4 and abs(j + k) < 1e-13
