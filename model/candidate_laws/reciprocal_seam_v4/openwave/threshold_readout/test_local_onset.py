"""Check the response independently using exchange rotations and local charges."""

from pathlib import Path
import json

import numpy as np
import pytest

from ...runner import check
from . import local_onset as l

DATA = json.loads(Path(l.__file__).with_suffix(".json").read_bytes())


def test_receipt():
    check(l.read(), DATA)


def free(n, order):
    out = np.eye(n, dtype=complex)
    for j in order:
        a, b = out[j].copy(), out[j + 1].copy()
        out[j] = ((a + b) - 1j * (a - b)) / 2
        out[j + 1] = ((a + b) + 1j * (a - b)) / 2
    return out


def analytic(n):
    k = np.pi * np.arange(1, n) / n
    c = np.cos(k)
    energies = np.r_[0, np.pi / 2 - 2 * np.arcsin(c / np.sqrt(2))]
    weights = np.r_[1, 1 + c / np.sqrt(2 - c * c)] / n
    return energies, weights


@pytest.mark.parametrize("n", [6, 8, 10, 12, 14])
def test_endpoint_and_trace(n):
    rng = np.random.default_rng(n)
    e, p = analytic(n)
    for _ in range(4):
        f = free(n, rng.permutation(n - 1))
        roots, vectors = np.linalg.eig(f)
        order = np.argsort(-np.angle(roots))
        np.testing.assert_allclose(-np.angle(roots[order]), e, atol=2e-13, rtol=0)
        np.testing.assert_allclose(abs(vectors[0, order]) ** 2, p, atol=2e-13, rtol=0)
        for t in range(1, 12):
            signal = np.trace(np.linalg.matrix_power(1j * f, t)).imag
            assert abs(signal - np.sin(np.pi * t / 2)) < 1e-12


@pytest.mark.parametrize("n", [6, 12])
@pytest.mark.parametrize("mode", ["uniform", "matched"])
def test_direct_prediction_and_response(n, mode):
    record = DATA["guides"][str(n)]
    f = free(n, np.argsort(DATA["chart"]["priorities"][: n - 1]))
    e, p = analytic(n)
    offset = 0 if mode == "uniform" else np.pi / 2
    raw = record[mode]
    z = l.decode(record["sharp"], raw["one_sweep"])
    np.testing.assert_allclose(abs(z) ** 2, abs(f) ** 2, atol=1e-13, rtol=0)
    for row in raw["lines"]:
        freq = row["frequency"]
        s = (abs(e - offset - freq) < 1e-10).astype(int)
        s -= (abs(e - offset + freq) < 1e-10).astype(int)
        assert abs(p @ s - row["endpoint"]) < 1e-12
        assert abs(s.sum() - row["signed_trace"]) < 1e-12
    for t in (1, 2, 3, l.HOLD):
        wt = np.linalg.matrix_power(z, t)
        predicted = -p @ np.sin(t * (e - offset))
        assert abs(wt[0, 0].imag - predicted) < 1e-12
        if mode == "matched":
            assert abs(np.trace(wt).imag - np.sin(t * offset)) < 1e-12
    a, b = np.array(raw["held_endpoint_inputs"])
    assert abs(a[0] - b[0] - 4 * predicted / n) < 1e-12


def test_loss_of_coherence():
    n = 12
    record = DATA["guides"][str(n)]
    with pytest.raises(ValueError, match="Inconsistent"):
        l.decode(record["sharp"], np.full((2, n, n), 1 / n))


def test_noise_on_probabilities():
    rng = np.random.default_rng(23)
    for n in (6, 12):
        for mode in ("uniform", "matched"):
            panel = DATA["guides"][str(n)]
            raw = np.array(panel[mode]["one_sweep"])
            cal = np.array(panel["sharp"])
            z = l.decode(cal, raw)
            roots, basis = np.linalg.eig(z)
            # Test uncorrelated entry errors. Normalization is unnecessary for the bound.
            for _ in range(8):
                minus, plus = raw + l.ERROR * rng.choice([-1, 1], raw.shape)
                sharp = cal + l.ERROR * rng.choice([-1, 1], cal.shape)
                measured = (
                    0.5 + sharp - n / 4 * (minus + plus) + 1j * n / 4 * (minus - plus)
                )
                a, v = np.linalg.eig(measured)
                inverse = np.linalg.inv(v)
                for k, r in enumerate(roots):
                    j = np.argmin(abs(a - r))
                    assert abs(np.angle(a[j] / r)) < DATA["angle_error"]
                    recovered = np.outer(v[:, j], inverse[j])
                    target = np.outer(basis[:, k], basis[:, k].conj())
                    assert (
                        np.linalg.norm(recovered - target, 2)
                        < DATA["paired_residue_error"] / 2
                    )
