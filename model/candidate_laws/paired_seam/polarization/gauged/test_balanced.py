"""Neutral sector controls and simultaneous releases in a second Gauss basis."""

from math import sqrt

import numpy as np
import pytest

from ....reciprocal_seam_v6.dynamics import H7_MASKS, exterior_charge_thirds
from ....reciprocal_seam_v6.geometry import load_sphere
from ..law import hopping
from .balanced import BALANCED, V6_ORDER, charge_word, release
from .contact import panel
from .law import ORDER, Gauge, charges, prices


def test_v6_signs_and_permutation_for_every_word():
    vector = charges("electric")
    for mask in range(32):
        holes = sum(-vector[j] for j, slot in enumerate(V6_ORDER) if mask & (1 << slot))
        assert holes == exterior_charge_thirds(mask)
    assert charge_word() == 23
    assert charge_word() not in H7_MASKS
    with pytest.raises(ValueError):
        release(load_sphere(1), Gauge("centre"))


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_release_without_reference(level):
    g = load_sphere(level)
    result = release(g)
    one = int(g["nb"][0, 0])
    two = int(g["nb"][one, (g["back"][0, 0]+1) % 3])
    assert result["four"].separation > .59
    assert result["success"] == 1/16
    assert result["missed_band_after_success"] < .00177
    assert result["four"].rank == (2*g["n"])**4
    weak = result["four_minus_three_half_pairs"]
    assert 11.999 < weak.low < 12 < weak.high < 12.006
    assert max(map(abs, result["minus_same_price_anchored_threshold"])) < .000014
    a = result["receivers"][one]
    b = result["receivers"][two]
    contrast = a["colour_minus_weak"]
    assert contrast.high < -.015 or contrast.low > .015
    assert b["weak"]["initial"].high < b["weak"]["later"].low
    second = b["colour_minus_weak"]
    assert bool(second.low <= 0 <= second.high) == (level == 4)


def test_power_filter_is_a_variational_bound():
    t = hopping(load_sphere(1))
    found = release(load_sphere(1))["kinetic_square_upper"]
    assert np.min(np.linalg.eigvalsh(t.toarray())**2) <= found < .123


def test_neutral_occupation_experiment_on_a_cut_contact():
    # Keep one spin of each of the four components and remove one
    # fermion of each at home 0 in the atomic preparation. One particle
    # per component remains at 16. The four-component word is neutral.
    t = panel(hopping(load_sphere(1)), [0, 16], 1)
    generator = np.zeros((256, 256), complex)
    flux = np.zeros(256, int)
    receiver = []
    start = np.ones(1)
    for j, (m, p) in enumerate(zip((8, 8, 8, 12), charges("electric")[:4], strict=True)):
        block = np.block([[t, m*np.eye(2)], [m*np.eye(2), -t]])
        generator += np.kron(np.kron(np.eye(4**j), block), np.eye(4**(3-j)))
        receiver.append((np.arange(256)//4**(3-j)) % 2)
        flux += p*(receiver[-1]-1)
        start = np.kron(start, np.array([0, 1, 0, -1])/sqrt(2))
    assert np.linalg.norm(start[flux != 0]) == 0

    def readings(price):
        energy, modes = np.linalg.eigh(generator + np.diag(price*prices()[flux % ORDER]))
        weights = abs(modes @ (np.exp(-1j*8*energy)*(modes.conj().T @ start)))**2
        return weights @ receiver[0], weights @ receiver[3], weights[flux != 0].sum()

    c, w, split = readings(BALANCED.kappa)
    assert .171 < c < .172 and .506 < w < .507 and split > .71
    assert 1e-8 < abs(c-readings(0)[0]) < 1e-5
    assert readings(1)[2] < .16
    assert readings(2000)[2] < .000003
