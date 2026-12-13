"""All signed lines, all determinant inputs, and a shortest finite duration meter."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np

from . import steady_floor as f

BANK = json.loads(Path(f.__file__).with_suffix(".json").read_bytes())


def test_same_meter():
    f.verify(f.read(), BANK)
    bridge = json.loads(Path(f.__file__).with_name("steady_bridge.json").read_bytes())
    independent = (
        np.array([row["minima"] for row in bridge["divisions"]]).sum(1) / bridge["unit"]
    )
    error = 0.0001
    p = np.array(BANK["duration"]) / BANK["unit"]
    assert BANK["lines"][:4] == [[0, 916], [1, 1179], [1, 245], [1, 41]]
    assert np.all(np.diff(p) > 2 * error)
    assert p[0] - error > 3.005
    assert p[3] + error < min(independent) - 0.2 - 2e-6
    assert p[4] - error > min(independent) + 0.010 + 2e-6
    assert 4 * 172 / 108 + 9 * np.pi / 2 < 21
    assert 2 * np.sqrt(2) * 21 / 0.995 < 64
    assert np.sqrt(2) * 1.2e-10 / (0.995 * 9e-5) < 2e-6
    for row in BANK["determinant"]:
        d = np.array(row) / BANK["unit"] + 5e-6
        assert d[:4].sum() < 0.084
        assert 4.55 - (d @ (4.55 - p + error)) > 4.42 > max(independent) + 2e-6


def test_delay():
    z = np.exp(-1j * np.array(BANK["phases"]) / BANK["unit"])
    weights = f.delays(z)
    assert np.max(abs(weights - np.array(BANK["weights"]) / BANK["unit"])) < 1e-6
    delays = np.array(BANK["paired_delays"])
    assert np.array_equal(delays, f.DELAY)
    n = np.r_[delays, 29 - delays]
    rows = z[:, None] ** n
    np.testing.assert_allclose(
        (rows * np.tile(weights / 2, 2)) @ rows.conj().T, np.eye(4), rtol=0, atol=1e-11
    )
    # The printed integer weights (normalized) still remove the interference.
    w = np.array(BANK["weights"]) / sum(BANK["weights"])
    assert np.max(abs((rows * np.tile(w / 2, 2)) @ rows.conj().T - np.eye(4))) < 1e-7
    # A shift by 14 makes any support in 0..28 lie in -14..14.
    pairs = list(combinations(range(4), 2))
    dual = [9871, 114, 3975, -2787, -938, -10000]
    for t in range(-14, 15):
        assert (
            sum(
                k * (z[i] / z[j]) ** t for k, (i, j) in zip(dual, pairs, strict=True)
            ).real
            > 234
        )
    assert 7 * 15 * 4e-9 < 5e-7


def test_first_two_and_native_four():
    data, v = f.s.source()
    frames = f.four()
    assert np.linalg.norm(v - frames[0, :, :2]) < 1e-8
    x = frames[0].copy().reshape(-1, 5, 4)
    turns = [
        (np.eye(5) + a - 1j * (np.eye(5) - a)) / 2 for a in f.s.p.e.projection()[0]
    ]
    drift = np.exp(-1j * (data[3] ** 2).sum(1) / 108)
    price = 0
    g = f.s.Guide()
    for j, links in enumerate(f.s.LAYERS):
        y = x.reshape(-1, 4)
        assert np.linalg.norm(y - frames[j]) < 1e-10
        price = price + y.conj().T @ (g.generator(links) @ y)
        x *= drift[:, None, None]
        for k in links:
            f.s.p.e.m.gate(k, data, turns)(x)
    z = np.diag(frames[0].conj().T @ x.reshape(-1, 4))
    assert np.linalg.norm(x.reshape(-1, 4) - frames[0] * z) < 1e-10
    assert (
        np.max(abs(np.diag(price) - np.array(BANK["duration"][:4]) / BANK["unit"]))
        < 1e-9
    )
    assert min(abs(price[i, j]) for i, j in combinations(range(4), 2)) > 0.0206
    # Read the average of the entire price on a coherent signed test input.
    c = np.array([1, 1j, 1, -1]) / 2
    w = np.array(BANK["weights"]) / sum(BANK["weights"])
    scores = []
    for n in range(30):
        y = c * z**n
        scores.append(np.vdot(y, price @ y).real)
    picked = np.array(scores)[f.DELAY] + np.array(scores)[29 - f.DELAY]
    assert abs(w @ picked / 2 - np.trace(price).real / 4) < 1e-8
