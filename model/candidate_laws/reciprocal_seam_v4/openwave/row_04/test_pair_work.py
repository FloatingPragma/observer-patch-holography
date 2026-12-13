"""Check the price windows, two-port calibration and timing identity."""

import json
from pathlib import Path

import numpy as np

from ...runner import check
from . import pair_work as p

w = p.w


def test_replay_and_windows():
    data = json.loads(Path(p.__file__).with_suffix(".json").read_bytes())
    check(p.read(), data)
    assert min(data["compact"]["floor"]) > 2.393
    assert max(data["compact"]["ceiling"]) < 2.628
    assert data["split"]["high_floor"] > 4.932
    assert data["split"]["changed_ceiling"] < 0.088
    window = 11 * np.pi / p.SWEEPS
    assert 2.393 - 0.088 - 2 * window > 0.14
    assert 4.932 - 2.628 - 2 * window > 0.14
    current = np.array(data["raw"]["average"])
    assert max(abs(current[:3] - 2.51)) < 0.005
    assert min(current[3:6]) > 6.25 and max(current[6:]) < 0.044
    assert max(data["raw"]["close"][3:]) < 0.015
    v = p.inputs()
    np.testing.assert_array_equal(abs(v[:, 3:6]), abs(v[:, 6:]))
    for i in range(3):
        np.testing.assert_allclose(
            w.kick.translate(v[:, 3 + i])[0],
            w.kick.translate(v[:, 6 + i])[0],
            atol=1e-13,
        )


def test_rate_robustness():
    data = json.loads(Path(p.__file__).with_suffix(".json").read_bytes())["split"]
    a, b = p.WEIGHT, p.WEIGHT - 8
    eps = 1e-8
    for j in range(3):
        x, y = data["one_plus"][j], data["two_plus"][j]
        eta2 = b**2 - 2 * a * b * (2 * x - 1) + a**2 * (2 * y - 1)
        assert abs(eta2 - data["distance_from_eight"][j] ** 2) < 1e-8
        assert eta2 + (4 * a * b + 2 * a**2) * eps < p.ETA**2
        assert 4 * (data["return_minus"][j] + eps) < p.EPS**2
        assert 2 * a * (1 - data["one_plus"][j + 3] + eps) < p.LOW
    # The launch tolerance by itself also fits within the same ceilings.
    size = w.PREPARATION
    assert max(data["distance_from_eight"][:3]) + 20 * size < p.ETA
    assert 2 * np.sqrt(max(data["return_minus"][:3])) + 2 * size < p.EPS
    assert max(data["q"][3:]) + 56 * size < p.LOW


def test_sign_operator_and_invariance():
    n = 8
    h, q = (m.toarray() for m in p.operators(n))
    a, b = [w.kick.layer(n, j).toarray() for j in (0, 1)]
    assert np.linalg.norm(q @ a @ b - a @ b @ q) < 1e-12
    for sign in (-1, 1):
        assert np.linalg.eigvalsh(sign * (q - 2 * h) + np.sqrt(2) * h).min() > -1e-12
    # At the midpoint, both odd layers can be read before or after their turn.
    eye = np.eye(len(h))
    for turn in (a, b):
        assert np.linalg.norm((turn - eye) @ (turn + eye) @ (turn + 1j * eye)) < 1e-12


def test_prefix_derivative():
    chart = w.path.step.wire()
    prefix = w.prefix(chart["priorities"])
    assert len(prefix) == 11
    layers = chart["layers"]
    x = p.inputs()
    for layer in reversed(prefix):
        w.turns(x, layer, inverse=True)
    pairs = list(p.bonds(w.N))

    def run(steps):
        y = x.copy()
        price = np.zeros(y.shape[1])
        for layer in steps:
            for j in layer:
                a, b = pairs[j]
                price += p.G * np.sum(abs(y[a] - y[b]) ** 2, axis=0)
            w.turns(y, layer)
        return price

    even_odd = [range(i, w.N - 1, 2) for i in (0, 1)]
    np.testing.assert_allclose(
        run(layers + prefix), run(prefix + even_odd), rtol=0, atol=1e-11
    )
