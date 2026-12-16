"""Cross-check the spectral floor against independent real-space matrices."""

import numpy as np
import pytest

from .... import survey
from ....bulk import repeat
from ... import transport
from ..frames import routing
from . import finite, sites, threshold


@pytest.fixture(scope="module")
def pattern():
    return repeat.recover(survey.recover(), True)[0]


def test_cosine_sum_against_real_space(pattern):
    rates = threshold.rates(pattern)
    for L in range(2, 6):
        x = sites.digits(L)
        n = len(x)
        delta = x[None, :, :]-x[:, None, :]
        edges = np.zeros((n, n))
        for d, w in zip(threshold.DIGIT, rates, strict=True):
            edges[np.all(delta == d, axis=2)] = w
        edges += edges.T.copy()
        lap = np.diag(edges.sum(axis=1))-edges
        values, vecs = np.linalg.eigh(lap)
        resistance = np.sum(vecs[0, 1:]**2/values[1:])
        np.testing.assert_allclose(threshold.constants(L, rates),
                                   [resistance, 1/(n*values[1])], rtol=2e-13)
        assert np.count_nonzero(edges) == 6*(L-1)*L**2
    with pytest.raises(ValueError):
        threshold.floor(0., 0., 0.)


def isolated(pattern, L):
    """Seal every exit from just one digit box, retaining all eight frames."""
    x = sites.digits(L)
    index = {tuple(p): j for j, p in enumerate(x)}
    targets = [[index.get(tuple(p+d), len(x)+j) for d in pattern.directions]
               for j, p in enumerate(x)]
    ports = transport.Ports(np.arange(len(x)), x @ repeat.BASIS, pattern.steps,
                            pattern.rate, np.array(targets))
    return routing.build(ports)


def test_all_modes_and_missing_contact(pattern):
    weight = threshold.rates(pattern)
    for L in (1, 2, 3):
        n = L**3
        bank = isolated(pattern, L)
        gen = n*finite.generator(bank, np.arange(n), False).toarray()
        eig = np.linalg.eigvalsh(gen)
        assert len(eig) == 32*n
        np.testing.assert_allclose(eig, -eig[::-1], atol=2e-12)
        floor = threshold.floor(1/36, *threshold.constants(L, weight))
        assert np.min(abs(eig)) >= floor-2e-12
        if L == 1:
            assert abs(np.min(abs(eig))-1/36) < 1e-12
        unpaid = finite.generator(bank, np.ones(n), False)
        for rail in range(2):
            constant = np.zeros(32*n)
            constant[16*n*rail:16*n*rail+8*n] = 1.
            assert np.linalg.norm(unpaid @ constant) < 1e-12


def test_every_box_has_its_interior(pattern):
    rates = threshold.rates(pattern)
    assert min(rates) > .0245
    for L in (2, 3, 5, 6, 9, 17, 33, 49):
        green, spread = threshold.constants(L, rates)
        assert threshold.floor(1/36, green, spread) > .015
        assert green < 14/min(rates)
        assert spread <= 1/(4*L*min(rates))
        x = sites.digits(L)
        for d in threshold.DIGIT:
            _, jump = sites.moves(L, d, x)
            assert np.count_nonzero(~jump.any(axis=1)) == L*L*(L-1)
