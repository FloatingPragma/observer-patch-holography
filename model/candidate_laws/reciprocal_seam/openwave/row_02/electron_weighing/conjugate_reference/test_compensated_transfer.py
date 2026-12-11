import itertools

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_02.electron_weighing.conjugate_reference import measure


def test_independent_energy_meter_and_centre_transfer():
    # Build odd-outcome projectors from pairs of sharp occupations. In
    # particular there is no odd projector on an equal-stock input.
    by_weight = {}
    for n in (3, 4, 5):
        placements = list(itertools.combinations(range(8), n))
        words = [sum(1 << i for i in sites) for sites in placements]
        lookup = {word: i for i, word in enumerate(words)}
        meter = np.zeros((len(words), len(words)))
        for i, (word, sites) in enumerate(zip(words, placements)):
            for cut in range(1, 8):
                field = 1.5 * cut - 3 * sum(site < cut for site in sites)
                meter[i, i] += field**2 / 36
            for site in sites:
                if site == 7 or site+1 in sites:
                    continue
                other = lookup[word - (1 << site) + (1 << (site+1))]
                odd = np.zeros(len(words))
                odd[i], odd[other] = .5**.5, -(.5**.5)
                meter += np.outer(odd, odd)
        energy, modes = np.linalg.eigh(meter)
        by_weight[n] = (energy[0], dict(zip(words, abs(modes[:, 0]))))

    # Sum every sharp bridge action in both chambers jointly, letting the
    # terminal occupations select the transfer direction on the same input.
    e_ref, ref = by_weight[4]
    e_add, add = by_weight[5]
    e_hole, hole = by_weight[3]
    amplitudes = [0., 0.]
    for x, y in itertools.product(ref, repeat=2):
        crossed = (x ^ y) & 128
        if not crossed:
            continue
        tx, ty = x ^ crossed, y ^ crossed
        if tx in hole:
            amplitudes[0] += ref[x]*ref[y]*hole[tx]*add[ty]
        else:
            amplitudes[1] += ref[x]*ref[y]*add[tx]*hole[ty]
    result = measure.measure()
    np.testing.assert_allclose(np.square(amplitudes),
                               result["ground_line_weight_per_transfer_direction"], atol=1e-10)
    assert abs(e_add+e_hole-2*e_ref+.25-result["whole_pair_line"]) < 1e-10
    for lam in (-1.25, 0, 3.125):
        price_add = (e_add+5*lam) - (e_ref+4*lam)
        price_hole = (e_hole+3*lam) - (e_ref+4*lam)
        assert abs(price_add+price_hole-(e_add+e_hole-2*e_ref)) < 1e-12
        assert abs(price_add-price_hole-2*lam) < 1e-12


def test_two_owner_reference_has_no_internal_gap():
    # The sole seam is always at +3/2 or -3/2 thirds. Its energy is 1/16.
    for n in (0, 1, 2):
        _, _, counted = measure.chamber(2, n)
        np.testing.assert_array_equal(counted.sum(axis=1), 1)
        np.testing.assert_array_equal(np.linalg.eigvalsh(counted).round(12)[0], 1)
    assert measure.measure()["pair_after_subtraction_by_shorter_active_length"]["2"] == 0
