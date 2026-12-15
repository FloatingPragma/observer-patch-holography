"""Check the finite timing law, signed inversion and preset tilt comparisons."""

import numpy as np
import pytest
from scipy.special import entr

from . import aged_signs as a
from . import member_regions as r


@pytest.fixture(scope="module", params=(0, -1))
def panel(request):
    key, _ = r.v.find(r.md.GROUP)
    f = request.param
    _, s, (first, second), _, x = r.md.second.apparatus(key, f)
    _, prices, banks, _ = r.projection(key, f)
    return f, s, second @ first, x[:, 1:], prices, banks


def test_finite_ages(panel):
    _, _, u, launch, _, banks = panel
    phase, w = np.linalg.eig(u)
    assert len(phase) == 60
    n, p = a.filter_steps(phase)
    # Direct characteristic functions on all 1770 relative sweep phases.
    i, j = np.triu_indices(len(w), 1)
    unit = phase / abs(phase)
    y = (unit[i] / unit[j]) ** n
    assert len(n) == 1770
    assert abs(p / 2 + (1 - p) * y + p * y**2 / 2).max() < 1e-11
    assert np.max(abs(w.conj().T @ w - np.eye(60))) < 1e-10
    # Held coherent pilot. At sharp age two the matched arm changes.
    x = launch @ r.PROBES[1]
    z = launch[:, 1]
    aged = abs(w) ** 2 @ (abs(w.conj().T @ x) ** 2 - abs(w.conj().T @ z) ** 2)
    early = abs(u @ u @ x) ** 2 - abs(u @ u @ z) ** 2
    assert np.linalg.norm(aged, 1) < 1e-10
    assert np.linalg.norm(early, 1) > 0.05
    assert np.max(abs(r.theta(banks["averaged"]))) < 1e-10


def test_signed_histograms(panel):
    _, _, _, _, prices, banks = panel
    basis = prices[a.CONTACTS]
    words = banks["averaged"]
    offset, weights = a.calibration(words, basis)
    assert np.linalg.matrix_rank(weights, tol=1e-9) == 3
    assert np.linalg.matrix_rank(r.centred(words).reshape(60, 9), tol=1e-9) == 3
    pilots = np.array([[1, 1j, -2], [1j, -1, 2j], [0, 1, 1j]])
    for x in pilots / np.linalg.norm(pilots, axis=1)[:, None]:
        measured = np.einsum("i,kij,j->k", x.conj(), basis, x).real
        expected = offset + weights @ measured
        assert abs(expected.sum() - 1) < 1e-10
        assert abs(expected - x.conj() @ words @ x).max() < 1e-10


def test_five_preset_tilts(panel):
    f, s, _, _, prices, banks = panel
    ds = np.array([a.direction(d) for d in a.TILTS[f]])
    assert np.max(abs(ds.trace(axis1=1, axis2=2))) < 1e-12
    assert np.max(abs(np.linalg.eigvalsh(ds))) < 40
    assert np.einsum("tij,eji->te", ds, prices).real.min() > 0.003

    def entropy(labels, t):
        rho = np.eye(3) / 3 + t * ds
        weights = np.einsum("tij,yji->ty", rho, banks["averaged"]).real
        return np.array(
            [
                [entr(np.bincount(labels[:, c] @ [1, 6, 36], w)).sum() for c in r.CUTS]
                for w in weights
            ]
        )

    words = np.asarray(s.words)
    h = 1.0e-6
    for labels in (words, (words == 5).astype(int)):
        slopes = (entropy(labels, h) - entropy(labels, -h)) / (2 * h)
        assert slopes.min(axis=0).max() < -0.004
