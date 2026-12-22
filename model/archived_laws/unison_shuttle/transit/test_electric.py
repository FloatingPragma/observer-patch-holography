"""Instrument controls for the randomized edge tests. No extra settlement data."""

from hashlib import sha256
from itertools import product
import json

import numpy as np
from scipy.sparse import csr_matrix

from ...chime import memory, sphere
from . import electric


def test_pins_and_comparisons():
    result = json.loads((electric.HERE / "electric.json").read_bytes())
    assert result["plan"] == electric.plan()
    assert result["threshold"] == 24 / 0.01
    expected = (14662, 3234, 7199, 12270)
    for key, n, (_, pin) in zip(
        electric.NAMES, expected, electric.surveys.ARCHIVES, strict=True
    ):
        row = result[key]
        raw = (pin / "manifest.json").read_bytes()
        assert row["manifest"] == sha256(raw).hexdigest()
        values = row["tests"]
        assert set(values) == {"direct", "same", "next", "four", "eight", "remote"}
        for name, v in values.items():
            assert v["eligible"] == n
            assert 0 < v["tested"] <= v["complete"] <= n
            assert (v["log_e"] > np.log(result["threshold"])) == (name == "direct")
        assert values["direct"]["complete"] == n
        assert values["direct"]["signed_sum"] > 0


def test_remote_and_orientation():
    # Use the declared icosahedron, no detector or simulation input.
    faces = sphere.sphere(1)
    ends, _, slots, _ = memory.chart(dict(faces=faces))
    pair = np.argsort(slots.ravel(), kind="stable").reshape(-1, 2) // 3
    m = np.bincount(ends.ravel())
    signs = np.tile([1, -1], len(pair)) * np.where(ends.ravel() % 2, 1, -1)
    kick = csr_matrix(
        (2 * signs / m[ends.ravel()], ends.ravel(), 2 * np.arange(len(pair) + 1))
    )
    t = np.array([1, 1, 2])
    e = np.array([0, 71, 5])
    x, w = electric.targets(pair, kick, t, e, False)
    y, v = electric.targets(pair, kick, t, e, True)
    for i, edge in enumerate(e):
        mask = t == t[i]
        blocked = pair[e[mask]].ravel()
        selected = x[i, w[i] != 0]
        assert not np.isin(pair[selected], blocked).any()
        shifted = y[i, v[i] != 0]
        assert not np.isin(pair[shifted], blocked).any()
        assert not np.isin(ends[shifted], ends[e[mask]]).any()
        assert np.isin((shifted - len(pair) // 2) % len(pair), selected).all()
        if i == 2:
            assert len(selected) == m[ends[edge]].sum() - 6
        for target, a in zip(selected, w[i, w[i] != 0], strict=True):
            (corner,) = np.intersect1d(ends[edge], ends[target])
            sense = (
                1 if (ends[edge, 0] == corner) == (ends[target, 0] == corner) else -1
            )
            np.testing.assert_allclose(a, -sense * 6 / m[corner])


def test_directional_sensitivity_and_early_stopping():
    # Known artificial values test the reader's power and missing-window rule.
    n = 6000
    t = np.arange(1, n + 1)
    s = np.where(t % 2, 1, -1)
    for h in (0, 1, 4, 8):
        for orientation in (-1, 1):
            out = electric.assess(t, s, orientation * s, n + 10, h, np.ones(n))
            assert out["log_e"] > np.log(2400)
            assert np.sign(out["signed_sum"]) == orientation
        flat = electric.assess(t, s, np.ones(n), n + 10, h, np.ones(n))
        assert flat["log_e"] <= 0
    # Censor exactly when both fair signs would be unfavourable. The
    # reader must retain the downside on incomplete alternatives.
    coins = np.array(list(product((-1, 1), repeat=2)))
    samples = []
    for pair in coins:
        length = 3 if pair.sum() == -2 else 4
        v = electric.assess(
            np.array([1, 1]), pair, np.array([0.8, 1.1]), length, 1, np.ones(2)
        )
        samples.append(np.exp(v["log_e"]))
    np.testing.assert_allclose(samples[0], 1 / 16)
    assert np.mean(samples) <= 1
