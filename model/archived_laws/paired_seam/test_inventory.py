"""Compare every occupation transition on a closed contact with Gauss imposed."""

import numpy as np
import pytest

from .conversion import empty_reading
from .inventory import compare
from .test_fermions import two_sites


@pytest.mark.parametrize("conversion", [0.0, 1.0])
def test_uniform_gauss_reference_and_all_initial_occupations(conversion):
    h, creates, _ = two_sites()
    eta = sum(sum(home) for home in creates)
    h += conversion * (eta + eta.T)
    bits = np.indices((2,) * 12, dtype=int).reshape(2, 3, 2, -1)
    signed = (bits[:, :, 0] - bits[:, :, 1]).sum(axis=0)
    allowed = (np.array([2, -3, -3]) @ signed) % 13 == 0
    sector = h[allowed][:, allowed].toarray()
    assert h[allowed][:, ~allowed].nnz == 0
    energies, vectors = np.linalg.eigh(sector)
    occupied = bits.sum(axis=2)[:, :, allowed]
    for s in (0.20, 0.40):
        propagator = (vectors * np.exp(-1j * s * energies)) @ vectors.conj().T
        transition = abs(propagator) ** 2
        for name, block in (("colour", occupied[:, :1]), ("weak", occupied[:, 1:])):
            modes = 4 * block.shape[1]
            totals = block.sum(axis=(0, 1))
            bins = np.eye(modes + 1)[totals]
            joint = bins.T @ transition.T @ bins / len(energies)
            # Marginals are stationary. Only their correlation supplies the hand.
            assert np.max(abs(joint.sum(axis=0) - joint.sum(axis=1))) < 1e-12
            records = {(i, j): joint[i, j] for i, j in np.ndindex(joint.shape)}
            reference = empty_reading(name, s, conversion=conversion)
            assert abs(compare(records, modes).low - reference) < 1e-12
            # This stronger check includes each individual initial occupation word.
            z = totals - modes / 2
            assert np.max(abs(z @ transition - (1 - 2 * reference) * z)) < 1e-11


def test_retain_neutral_tags_and_require_contrast():
    with pytest.raises(ValueError, match="contrast"):
        compare({(2, 2): 1.0}, 4)
    with pytest.raises(ValueError, match="Incomplete"):
        compare({(0, 0): 900}, 4, shots=1000)
    with pytest.raises(ValueError, match="contrast"):
        compare({(0, 0): 1, (2, 2): 999}, 4, shots=1000)
    result = compare({(4, 4): 8000, (4, 0): 1000, (2, 2): 1000}, 4, shots=10000)
    assert 0 < result.low < 1 / 9 < result.high < 0.2
