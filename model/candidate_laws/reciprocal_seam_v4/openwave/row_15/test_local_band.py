"""Test a local four-line reconstruction, both alternatives and a held response."""

import json
from pathlib import Path

import numpy as np

from . import local_band as b

d = json.loads(Path(b.__file__).with_suffix(".json").read_bytes())
f = json.loads(Path(b.f.__file__).with_suffix(".json").read_bytes())


def coordinates(h):
    return np.r_[
        h.diagonal().real[:3] - h[3, 3].real, 2 * h[b.IJ].real, 2 * h[b.IJ].imag
    ]


def test_free_motion():
    b.verify(b.read(), d)
    h = b.effect(d["upper"][0])
    phases = np.array(f["phases"]) / d["unit"]
    for t, r in zip(d["counts"], d["upper"], strict=True):
        z = np.exp(-1j * phases * (t // 4))
        assert np.linalg.norm(h * z.conj()[:, None] * z[None, :] - b.effect(r)) < 1e-8
    # Predict the later lower rate from the four-line action, including the
    # three visits before count 251. Do not calibrate this port at count 251.
    n, offset = divmod(d["final"], 4)
    assert (n, offset) == (62, 3)
    label = np.repeat(b.s.Guide().data[0][:, 9] == 5, 5)
    x = b.f.four()[offset, label] * np.exp(-1j * phases * n)
    h = x.conj().T @ x
    assert np.linalg.norm(b.effect(d["last_lower"]) - h) < 2e-8
    rho, _ = b.recover(d)
    assert abs(np.trace(h @ rho) - d["last_lower"][-1] / d["unit"]) < 1e-8


def test_passive_twins():
    # The one undetermined diagonal direction yields two disjoint mixtures.
    panel = np.array([row[:4] for row in [d["upper"][0], d["lower"]]]) / b.s.UNIT
    m = np.vstack([panel, np.ones(4)])
    diff = np.linalg.svd(m)[2][-1]
    diff /= diff[1]
    p, q = [np.maximum(0, r) for r in (diff, -diff)]
    p /= p.sum()
    q /= q.sum()
    assert np.max(abs(m @ (p - q))) < 1e-12
    np.testing.assert_allclose(p, [0, 0.46030933, 0, 0.53969067], atol=2e-8)
    np.testing.assert_allclose(q, [0.35468955, 0, 0.64531045, 0], atol=2e-8)
    for row in d["upper"]:
        assert abs((p - q) @ row[:4] / d["unit"]) < 1e-8
    for row, contrast in zip(
        [*d["pulses"], d["last_lower"], f["duration"]],
        [-0.0236136, -0.0001948, 0.0300506, -0.0326279],
        strict=True,
    ):
        assert abs((p - q) @ row[:4] / d["unit"] - contrast) < 1e-7


def test_two_routes():
    seed = b.probes()[:, -1]
    for pulse, held, margin in [
        (d["pulses"][0], d["last_lower"], 0.00812),
        (d["last_lower"], d["pulses"][0], 0.00525),
    ]:
        rho, a = b.recover(dict(d, pulses=[pulse]))
        assert np.linalg.norm(rho - np.outer(seed, seed.conj())) < 2e-7
        assert np.linalg.svd(a, compute_uv=False)[-1] > margin
        assert np.linalg.svd(a[:-1], compute_uv=False)[-1] > 0.00842
        for row in [held, d["pulses"][1]]:
            assert abs(np.trace(b.effect(row) @ rho) - row[-1] / b.s.UNIT) < 2e-8
        active = pulse is d["pulses"][0]
        limits = [24.64, 15.75] if active else [19.15, 15.84]
        for row, limit in zip([held, d["pulses"][1]], limits, strict=True):
            weights = np.linalg.solve(a.T, coordinates(b.effect(row)))
            assert np.linalg.norm(weights, 1) < limit
        prices = np.array(f["duration"][:4]) / d["unit"]
        assert abs(prices @ rho.diagonal() - 3.55201545) < 1e-7
        coeff = np.linalg.solve(a.T, coordinates(np.diag(prices)))
        assert np.linalg.norm(coeff, 1) < (39.05 if active else 58.43)


def test_every_single_holder():
    prices = np.array(f["duration"][:4]) / d["unit"]
    w = np.repeat(b.s.Guide().data[0], 5, axis=0)
    x = b.f.four()[0]
    assert np.linalg.norm(prices - prices.mean()) < 0.844
    for labels in w.T:
        panel = np.array([(abs(x[labels == k]) ** 2).sum(0) for k in (4, 5)])
        _, sv, v = np.linalg.svd(np.vstack([np.ones(4), panel]))
        assert sv[-1] > 0.0162
        assert abs(prices @ v[-1]) > 0.0319
        # Unit null directions differ by at most sqrt(2) times their sine.
        assert 0.0319 - 0.844 * 4e-5 / 0.0162 - 0.0002 > 0.029
