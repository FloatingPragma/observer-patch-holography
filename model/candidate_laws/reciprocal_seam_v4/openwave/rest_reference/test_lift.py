"""Recover the centered clock comparison from the four probability tables."""

import json
from pathlib import Path
import numpy as np
from scipy.linalg import polar
import pytest

from . import cycle as c


def lifts(probabilities):
    # Invert the input and output frames and reshape as a Choi matrix.
    p = c.frame()
    projectors = np.einsum("ai,aj->aij", p, p.conj())
    dual = np.linalg.solve(c.zero(), projectors.reshape(49, 49)).reshape(49, 7, 7)
    choi = np.einsum(
        "bji,ab,akl->ikjl", dual, probabilities, dual, optimize=True
    ).reshape(49, 49)
    lam, v = np.linalg.eigh(choi)
    if abs(lam[-1] - 7) > 0.0001 or np.max(abs(lam[:-1])) > 0.0001:
        raise ValueError("Single coherent sweep required")
    step = polar(np.sqrt(7) * v[:, -1].reshape(7, 7).T)[0]
    # det = -1 from six active two-site contacts, after centering.
    angles = (np.angle(-1 / np.linalg.det(step)) + 2 * np.pi * np.arange(7)) / 7
    return np.exp(1j * angles[:, None, None]) * step


def unique(options, distances):
    passed = options[distances < np.pi / 7]
    if len(passed) != 1:
        raise ValueError("No unique continuation")
    return passed[0]


def infer(tables):
    opts = {u: lifts(raw) for u, raw in tables.items()}
    # The balanced uniform launch is stationary with multiplier one.
    balanced = np.ones(7) / np.sqrt(7)
    v = opts[0]
    match = {0: unique(v, abs(np.angle(balanced @ v @ balanced)))}
    for u in (-1, 1, 2):
        v = opts[u]
        relative = match[u - np.sign(u)].conj().T @ v
        match[u] = unique(v, np.max(abs(np.angle(np.linalg.eigvals(relative))), axis=1))
    return match


def tables():
    raw = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())
    return dict(zip(c.OFFSETS, np.array(raw["banks"]) / c.PREC, strict=True))


def test_lift():
    # Inputs are real probabilities only. Compare with the registered source
    # *after* selecting branch and recovering the four matrices.
    reconstructed = infer(tables())
    chart = c.f.wiring()
    for u, step in reconstructed.items():
        truth = c.sweep(chart, u)
        np.testing.assert_allclose(step, truth, atol=2e-9, rtol=0)
        np.testing.assert_allclose(
            c.generator(step), c.generator(truth), atol=2e-9, rtol=0
        )
        np.testing.assert_allclose(np.linalg.det(step), -1, atol=1e-13, rtol=0)


def test_controls():
    data = tables()
    data[1] = c.zero()
    with pytest.raises(ValueError, match="continuation"):
        infer(data)
    data[1] = np.full((49, 49), 1 / 7)
    with pytest.raises(ValueError, match="coherent"):
        infer(data)


def test_noise():
    rng = np.random.default_rng(3824)
    data = tables()
    for u, p in data.items():
        data[u] = np.clip(p + rng.uniform(-9.9e-9, 9.9e-9, p.shape), 0, 1)
    for u, step in infer(data).items():
        assert np.linalg.norm(step - c.sweep(c.f.wiring(), u), 2) < 3e-5
