"""Independent charged-contact formula, leaked-input control and held comparisons."""

import json

import numpy as np

from . import blind_lines as b


def analytic(g, v, q):
    # Projecting only the local charge removes interference between reverse orders.
    x = g.layer(b.LAYERS[0]) @ v
    left = q[:, :5].sum(1)
    d = ((left + q[:, 5]) ** 2 - (left + q[:, 6]) ** 2) / 216
    w = np.hypot(np.pi / 4, d)
    hop = (np.pi / 4 * np.sin(w) / w) ** 2
    return np.array(
        [
            b.row(
                x,
                (
                    x.T
                    * (
                        (q[:, 5] == a)
                        * ((1 - hop) * (q[:, 5] == y) + hop * (q[:, 6] == y))
                    )
                ).T,
            )
            for a in b.ORDER
            for y in b.ORDER
        ]
    )


def check_coherent(g, q, frame, v, target):
    # Direct hold, unlabeled input with both imaginary quadratures active.
    z = np.column_stack([v[:, 0] - 1j * v[:, 1], v[:, 2] + 1j * v[:, 3]]) / 2
    gates = [g.layer(layer) for layer in b.LAYERS]
    for _ in range(5):
        for gate in gates:
            z = gate @ z
    mass = (abs(z) ** 2).sum(1)
    y = [mass @ (q[:, 9] == -3)]
    all_words = z.reshape(-1, 5, 2)
    allowed = ((g.data[0][:, :9] == 1).reshape(-1, 3, 3).sum(2) == 2).all(1)
    pairs = (b.WORDS[:, ::2] == b.WORDS[:, 1::2]).all(1)
    y.append(sum(np.linalg.norm(frame[pairs] @ a) ** 2 for a in all_words[allowed]))
    y.extend([mass @ q[:, 4] / 3, mass @ (q[:, 0] + q[:, 8]) / 3])
    cost = 0.0
    for layer, gate in zip(b.LAYERS, gates, strict=True):
        cost += np.sum(g.y[:, None] * abs(z) ** 2)
        for j in layer:
            cost += np.pi / 8 * np.linalg.norm(z - g.gates[j][0] @ z) ** 2
        z = gate @ z
    y.append(cost)
    np.testing.assert_allclose(y, target, rtol=0, atol=1e-10)


def test_world_and_aliases():
    data = json.loads(b.OUT.read_bytes())
    reg, g, v, frame, q = b.apparatus()
    assert reg["manifest"] == data["manifest"] and reg["holders"] == data["holders"]
    assert data["detector"] == reg["holders"][5] == 1557806464
    assert b.ORDER == tuple(data["charge_order"]) and b.HELD == tuple(data["held"])
    assert data["unit"] == b.u.UNIT
    x = b.records(g, v, q)
    y = b.held(g, v, frame, q)
    w = y @ np.linalg.pinv(x)
    np.testing.assert_allclose(x, analytic(g, v, q), atol=1e-12, rtol=0)
    assert np.linalg.svd(x, compute_uv=False)[-1] > 0.0186
    np.testing.assert_allclose(np.linalg.pinv(x) @ x, np.eye(8), atol=1e-12, rtol=0)
    np.testing.assert_allclose(w @ x, y, atol=1e-12, rtol=0)
    assert np.ptp(w, axis=1).max() < 12.85
    ui = b.controls(x)
    assert np.allclose(ui[:, :4].sum(1), 1.0)
    lo, hi = b.BOUNDS.T
    assert np.max(abs(ui @ x.T - np.array(data["training_counts"]) / b.N)) < 0.0006
    assert (
        np.max(abs((ui @ y.T - lo) / (hi - lo) - np.array(data["held_counts"]) / b.N))
        < 0.0006
    )
    for key, expected in (("weights", w), ("matrix", x), ("unmasked_inputs", ui)):
        np.testing.assert_allclose(data[key], b.u.record(expected), atol=2, rtol=0)
    # Both are positive mixtures with identical passive marginals at all four offsets.
    delta = ui[0] - ui[1]
    a = v
    for layer in b.LAYERS:
        for tag in b.ORDER:
            assert abs(b.row(a[q[:, 5] == tag]) @ delta) < 1e-12
        a = g.layer(layer) @ a
    assert abs(x @ delta).max() > 0.047 and abs(y[-1] @ delta) > 0.438
    assert abs(y[3] @ delta) > 0.091
    check_coherent(g, q, frame, v, y @ ui[2])
    # An earlier unreported charge reading is invisible to this instrument, even
    # though it moves weight outside the allowed span.
    pinned = [v * (q[:, 5] == tag)[:, None] for tag in b.ORDER]
    np.testing.assert_allclose(
        sum(b.records(g, a, q) for a in pinned), x, atol=1e-12, rtol=0
    )
    assert (1 - sum((abs(v.conj().T @ a) ** 2).sum(0) for a in pinned)).min() > 0.25
    diff = sum(b.held(g, a, frame, q) for a in pinned) - y
    assert diff[-1, :4].min() > 0.56 and abs(diff[3, 0]) > 0.083
    np.testing.assert_allclose(
        data["pinched_minus_free"], b.u.record(diff[:, :4].T), atol=2, rtol=0
    )


def test_held_counts_and_calibration():
    data = json.loads(b.OUT.read_bytes())
    assert data["seed"] == b.SEED and data["attempts"] == b.N
    w = np.array(data["weights"]) / data["unit"]
    counts = np.array(data["training_counts"])
    assert np.all(counts.sum(1) == b.N)
    p = counts @ w.T / b.N
    lo, hi = b.BOUNDS.T
    y = lo + np.array(data["held_counts"]) / b.N * (hi - lo)
    np.testing.assert_allclose(
        p, np.array(data["forecast"]) / data["unit"], atol=2e-8, rtol=0
    )
    np.testing.assert_allclose(
        y, np.array(data["observed"]) / data["unit"], atol=1e-8, rtol=0
    )
    assert np.all(abs(p - y) < b.allowance(w, 0))
    err = b.allowance(w, 0.001)
    np.testing.assert_allclose(
        err,
        np.array(data["allowance_at_distance_0.001"]) / data["unit"],
        atol=1e-8,
        rtol=0,
    )
    assert np.all(err < np.array([0.011, 0.005, 0.005, 0.013, 0.058]))
    # The printed score ranges still separate the two stationary controls.
    assert p[0, 4] - p[1, 4] - 2 * err[-1] > 0.32
    assert p[1, 3] - p[0, 3] - 2 * err[3] > 0.066
