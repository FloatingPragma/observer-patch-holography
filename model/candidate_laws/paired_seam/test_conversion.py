"""Check the occupation-only comparison without the phase detector."""

from math import hypot

import numpy as np
import pytest
from scipy.sparse.linalg import expm_multiply

from .conversion import instrument, predict, read, trial
from .reader import radius
from .sector import Law
from .test_fermions import lower, two_sites


def records(law, **kw):
    return {r: trial(law, r, 0.20, **kw) for r in ("colour", "weak")}


@pytest.mark.parametrize("offset,conversion", [(0, 1), (0.5, 1), (-0.3, 0.71)])
def test_conversion_directly_in_occupation_basis(offset, conversion):
    h, creates, balance = two_sites(offset=offset)
    eta = sum(sum(home) for home in creates)
    h += conversion * (eta + eta.T)
    vacuum = np.zeros(h.shape[0])
    vacuum[0] = 1
    # A single local weak pair. Count the colour occupation at the other end.
    initial = creates[0][1] @ vacuum
    for s in (0.20, 0.40, 0.67):
        final = expm_multiply(-1j * s * h, initial)
        measured = np.linalg.norm(creates[1][0].T @ final) ** 2
        apart = np.linalg.norm(balance[1] @ final) ** 2
        p, outcomes = instrument(Law(), "weak", 2, s, offset=offset, conversion=conversion)
        assert abs(measured - p) < 1e-12
        assert abs(apart - sum(outcomes[1:])) < 1e-12


def test_trapped_separated_cost_from_independent_spectra():
    # Project onto the local signed inventories at both ends of a closed contact.
    # Check the ground energy in each sector including the required electric field.
    h, creates, _ = two_sites(hop=0)
    eta = sum(sum(home) for home in creates)
    h += eta + eta.T
    occupation = []
    for i in range(12):
        c = lower(i, 12)
        occupation.append((c.T @ c).diagonal())
    n = np.asarray(occupation).reshape(2, 3, 2, -1)
    signs = n[:, :, 0] - n[:, :, 1]

    def bottom(which):
        mask = np.all(signs == which[:, :, None], axis=(0, 1))
        return np.linalg.eigvalsh(h[mask][:, mask].toarray())[0]

    empty = bottom(np.zeros((2, 3)))
    estimate = read(records(Law()))
    for index, value, charge in [(0, estimate.held_colour, 2), (1, estimate.held_weak, -3)]:
        sector = np.zeros((2, 3))
        sector[:, index] = (1, -1)
        assert abs(bottom(sector) - empty - 2 * value.low - charge**2 / 2) < 1e-11


def test_only_conversion_detects_common_offset():
    first = records(Law())
    shifted = records(Law(), offset=0.5)
    assert first["weak"].first.apart == shifted["weak"].first.apart
    assert first["weak"].first.occupied != shifted["weak"].first.occupied
    blank = records(Law(), conversion=0)
    assert blank == records(Law(), conversion=0, offset=0.5)
    with pytest.raises(ValueError):
        read(blank)


@pytest.mark.parametrize("offset,conversion", [(0, 1), (0.5, 1), (-0.3, 0.71)])
def test_spectator_clock_transfers_to_closed_faces(offset, conversion):
    law = Law(hop=0.89, loop=0.89, imbalance=1.1, electric=0.94)
    settings = dict(offset=offset, conversion=conversion)
    rates = read(records(law, **settings))
    assert abs(rates.imbalance.low * conversion - law.imbalance) < 1e-11
    assert abs(rates.electric.low * conversion - law.electric) < 1e-11
    for held, cost in [(rates.held_colour, 4), (rates.held_weak, 6)]:
        assert abs(held.low * conversion - hypot(cost + offset, conversion) - 0.55) < 1e-11
    for block in ("colour", "weak"):
        for n in (5, 6):
            occupied, target = instrument(law, block, n, 0.22, closed=True, **settings)
            expected = predict(rates, block, n, occupied)
            assert np.linalg.norm(np.subtract(target, expected), 1) < 1e-11


def test_finite_resolution_does_not_authorize_point_estimates():
    data = records(Law())
    with pytest.raises(ValueError, match="centre costs"):
        read(data, radius(10**6, 8))
    resolved = read(data, radius(10**7, 8))
    assert resolved.held_colour.low < hypot(4, 1) + 0.5 < resolved.held_colour.high
    assert resolved.held_weak.low < hypot(6, 1) + 0.5 < resolved.held_weak.high
    assert resolved.held_colour.high < resolved.held_weak.low
    with pytest.raises(ValueError, match="ideal"):
        predict(resolved, "weak", 5, 0.01)
