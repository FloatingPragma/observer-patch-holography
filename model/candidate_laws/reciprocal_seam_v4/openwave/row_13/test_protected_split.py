"""Independent checks on the neutral lift, physical duration and detector bounds."""

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from ...runner import check
from . import fragment_meter as f
from . import protected_split as p


def test_release_and_controls():
    raw = json.loads(Path(p.__file__).with_suffix(".json").read_bytes())
    check(p.read(), raw)
    assert raw["controls"]["unsmoothed_max_at_two"] > 3.48
    assert raw["controls"]["projected_overlap"] < 6e-11
    assert raw["controls"]["original_into_frame"] < 9e-10
    assert raw["controls"]["launch_minimum_uniform"] > 13
    assert raw["filter_minimum"] > 0.688
    assert raw["worst"]["return_after_even"]["count"] > 64
    assert raw["worst"]["nine_seats_even"]["rate"] < 0.007
    for name, item in raw["worst"].items():
        upper, bound = p.LIMITS[name]
        p.verify(np.array(item["probes"]), upper, bound)
        # A certificate of the reverse direction at the same threshold must fail.
        with pytest.raises(AssertionError):
            p.verify(np.array(item["probes"]), not upper, bound)


def test_neutral_lift_and_sign_cost():
    """Check a dense coherent input against the full guide including neutral order."""
    data, launch = p.layout()
    full, spaces, ids = p.e.m.sector(12)
    initial, q, *_ = p.e.setup(full, spaces, ids)
    w, stride, *_ = full
    lift = data[2].searchsorted(np.where(w == 4, 0, w) @ stride)
    lifted = launch.reshape(-1, 5, 6)[lift] / np.sqrt(6)
    np.testing.assert_allclose(
        lifted.reshape(-1, 6).T @ initial.reshape(-1, 6),
        np.eye(6) / np.sqrt(6),
        atol=1e-14,
        rtol=0,
    )
    rng = np.random.default_rng(42)
    v = rng.normal(size=(len(launch), 1)) + 1j * rng.normal(size=(len(launch), 1))
    v /= np.linalg.norm(v)
    y = v.reshape(-1, 5, 1)[lift] / np.sqrt(6)
    swaps, d = p.e.projection()
    for i, s in enumerate(swaps):
        assert abs(d @ s @ d - (1 / 3 if i == 2 else -1)) < 1e-14
    gates = [
        p.e.m.gate(k, full, [expm(-1j * p.G * (np.eye(5) - s)) for s in swaps])
        for k in range(11)
    ]
    step = p.advance(data)
    for n, (h, layer) in enumerate(zip(p.costs(data), p.LAYERS, strict=True)):
        rate = float(np.sum(q * np.sum(abs(y) ** 2, axis=(1, 2)))) / 108
        for k in layer:
            whole = p.e.m.gate(k, full, swaps)
            other = y.copy()
            # A full swap of unlike stocks is a permutation, including its writes.
            j = full[2].searchsorted(
                full[2] + (w[:, k + 1] - w[:, k]) * (stride[k] - stride[k + 1])
            )
            whole(other)
            different = w[:, k] != w[:, k + 1]
            other[different] = y[j[different]]
            rate += p.G * np.sum(abs(y - other) ** 2) / 2
        assert abs(rate - np.vdot(v, h @ v)) < 2e-13
        y *= np.exp(-1j * q / 108)[:, None, None]
        for k in layer:
            gates[k](y)
        step(v, n)
        assert np.linalg.norm(y - v.reshape(-1, 5, 1)[lift] / np.sqrt(6)) < 1e-13


def test_independent_halves():
    # Direct dense exponentials of each generator including all idle visits.
    w = f.WORDS
    eye = np.eye(len(w))
    ids = {tuple(row): i for i, row in enumerate(w)}
    for start in (0, 6):
        h, d = p.half(6, start)
        u = eye
        a = b = 0
        for layer in p.LAYERS:
            cost = np.diag(f.SQUARES / 108)
            for link in layer:
                k = link - start
                if not 0 <= k < 5:
                    continue
                order = np.arange(6)
                order[k : k + 2] = order[k : k + 2][::-1]
                S = eye[[ids[tuple(row)] for row in w[:, order]]]
                S[(w[:, k] == 1) & (w[:, k + 1] == 1)] *= -1
                cost += p.G * (eye - S)
            a = a + cost
            b = b + u.conj().T @ cost @ u
            u = expm(-1j * cost) @ u
        np.testing.assert_allclose(a, h.toarray(), rtol=0, atol=2e-14)
        np.testing.assert_allclose(b, d.toarray(), rtol=0, atol=2e-14)
        assert np.linalg.norm(d @ u - u @ d) > 0.1
        assert np.linalg.norm(h @ u - u @ h) > 0.1
