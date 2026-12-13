"""Independent dense generators, a guarded input and failing controls."""

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from ...runner import check
from . import clean as c


def test_replay():
    saved = json.loads(Path(c.__file__).with_suffix(".json").read_text())
    check(c.read(), saved)
    proof = saved["proof"]
    assert proof["columns"] > len(saved["guard_holders"])
    assert proof["work_per_sweep_lower"] - 2 * np.pi > 2.796


def direct():
    # Build from the cut square and each signed adjacent difference.
    wire = c.step.wire()
    layers = wire["layers"]
    assert len(wire["holders"]) == 200 and wire["cut"] == 99
    field = np.where(np.arange(200) > 99, 36, 32)
    price = (field**2 - 32**2) / 108
    basis = np.eye(200)
    sweep = basis
    for layer in layers:
        diff = basis[layer] - basis[np.array(layer) + 1]
        gate = expm(-1j * (np.diag(price) + (np.pi / 4) * diff.T @ diff))
        sweep = gate @ sweep
        mate, a, b, d, e = c.layer_coefficients(layer)
        integer_gate = ((a + 1j * b) * basis + (d + 1j * e) * basis[mate]) / c.GATE
        assert np.linalg.norm(gate - integer_gate, 2) < 2**-27
    return np.linalg.matrix_power(sweep, 80)


def test_independent_guard_and_transfer():
    flight = direct()
    bank, _, launch = c.suggest(flight)
    columns = (bank[0] + 1j * bank[1]) / c.AMPLITUDE
    final = flight @ columns
    matrix = final[-88:].conj().T @ final[-88:] - 0.721 * columns.conj().T @ columns
    assert np.linalg.eigvalsh(matrix)[0] > 0.001
    saved = json.loads(Path(c.__file__).with_suffix(".json").read_text())
    rates = np.array(saved["receiver"]["rates"])
    gram = columns.conj().T @ columns
    exact = final[-88:].conj().T @ final[-88:]
    np.testing.assert_allclose(c.recover(rates, gram), exact, rtol=0, atol=1e-11)
    # Adverse errors on diagonals and both quadratures.
    noisy = rates + 0.001 * (2 * np.eye(25) - 1)
    measured = c.recover(noisy, gram)
    assert np.linalg.norm(measured - exact, 2) < 0.098
    assert np.linalg.eigvalsh(measured - 0.525 * gram)[0] > 0.098
    # An illustrative numerical null, independent of the exact dimension proof.
    _, _, vh = np.linalg.svd(final[88:112], full_matrices=True)
    x = columns @ vh[-1].conj()
    x /= np.linalg.norm(x)
    assert np.linalg.norm(x[88:]) == 0
    y = flight @ x
    assert np.linalg.norm(y[88:112]) < 1e-13
    assert np.linalg.norm(y[-88:]) ** 2 > 0.721
    moved, marked = c.trial(flight, launch)
    assert moved[2] > 0.814 and moved[1] < 3e-7
    assert marked[2] < 0.38


def test_failing_certificate_controls():
    layers = c.step.wire()["layers"]
    # Duplicate columns fail the input lower bound. Orthogonal but poorly
    # chosen directions pass it and fail the output lower bound.
    columns = np.zeros((2, 200, 25), dtype=np.int64)
    columns[0, 0, :] = c.AMPLITUDE
    with pytest.raises(AssertionError):
        c.certify(columns, layers)
    columns[0] = np.eye(200, 25, dtype=np.int64) * c.AMPLITUDE
    assert c.gram_bounds(columns[:, :88]) == (1, 1)
    with pytest.raises(AssertionError):
        c.certify(columns, layers)
