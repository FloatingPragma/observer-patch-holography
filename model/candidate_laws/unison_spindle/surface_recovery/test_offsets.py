"""Test matching without addresses, including deliberately ambiguous readings."""

from itertools import permutations, product

import numpy as np
import pytest

from model.candidate_laws.unison_dwell.read import receive
from model.candidate_laws.unison_spindle import clock
from model.candidate_laws.unison_spindle.surface_recovery import offsets, openings


def test_overlapping_words_and_short_histories():
    data = np.array([[1, 2, 1, 2], [1, 2, 4, 5]])
    np.testing.assert_array_equal(openings.words(data, 2, 2), [10, 17, 10, 20])
    result = openings.count([data, data[:, :1]], 2, 3)
    assert result['pairs'] == 3 and result['unique'] == 3
    assert result['short_starts'] == 1
    assert openings.words(data, 5, 512).size == 0
    with pytest.raises(ValueError):
        openings.words(data, 22, 1)


def test_adjacent_homes():
    # Two local triples share one comparison with opposite signs.
    for i, j in product(range(3), repeat=2):
        matches = 0
        for bits in product((False, True), repeat=5):
            first, second = list(bits[:3]), list(bits[3:])
            second.insert(j, not first[i])
            matches += first == second
        assert matches == (0 if i == j else 4)


@pytest.mark.parametrize('signed', (True, False))
def test_offsets_exhaustively(signed):
    # Compare every returned option against direct pairwise ordinal comparisons.
    rng = np.random.default_rng(411)
    data = rng.normal(size=(24, 10))
    data[8, :8] = -data[2, 2:]**3
    data[12, 4:] = -data[3, :6]*2
    data[21] = data[0]*2
    observed = (data > 0, np.argsort(np.argsort(abs(data))))
    active = offsets.candidates(observed, signed)
    expected = []
    for i, j in permutations(range(len(data)), 2):
        if i//3 >= j//3:
            continue
        for delay in range(-4, 5):
            k = np.arange(10)
            other = k-delay
            use = (other >= 0) & (other < 10)
            a, b = data[i, k[use]], data[j, other[use]]
            if signed and np.any(a*b >= 0):
                continue
            if np.array_equal(np.sign(np.subtract.outer(abs(a), abs(a))),
                              np.sign(np.subtract.outer(abs(b), abs(b)))):
                expected.append((i, j, delay))
    assert sorted(map(tuple, active)) == sorted(expected)
    assert (2, 8, 2) in expected and (3, 12, -4) in expected


def test_overdetermined_clocks_and_cycle_failure():
    chain = [(0, 3, 1), (4, 6, 2)]
    group, lo, hi = offsets.integrate(4, chain, 3)
    np.testing.assert_array_equal(group, [0, 0, 0, 3])
    np.testing.assert_array_equal(lo, [0, 1, 3, 0])
    np.testing.assert_array_equal(hi, [0, 1, 3, 3])
    with pytest.raises(ValueError, match='cycle'):
        offsets.integrate(3, chain+[(2, 8, -3)], 3)
    with pytest.raises(ValueError, match='range'):
        offsets.integrate(3, chain, 2)
    assert offsets.completions(np.array([[0, 3, 1], [6, 9, 0], [0, 6, 0], [3, 9, -1]])) == 2


def test_recover_archive_without_appointment_labels():
    from model.candidate_laws.unison_weave.continuity import endpoints
    from model.candidate_laws.chime.sphere import _codes

    info, tape, _, _ = receive(clock.HERE/'records/L2-7093')
    k, side = endpoints(info)
    raw = ((tape['lo']-tape['hi'])[:14, k]*side).transpose(1, 2, 0)
    words = _codes(info).astype(int).reshape(320, -1, 3)[:, :14]
    changes = (words//3 % 3-words//27).transpose(0, 2, 1)
    observed, sealed = offsets.hide((raw, changes, k), 11)
    pairs, result = offsets.recover(observed, True)
    assert result['component_sizes'] == {320: 1}
    assert result['offsets_fixed_by_window'] == 320
    receipt = offsets.unblind(pairs, sealed)
    assert receipt['correct_pairs_and_offsets'] == 480
    assert receipt['shifted_mismatches'] > 0
    packed = openings.local(info, tape)
    np.testing.assert_array_equal(packed[:, :14], np.einsum('ijk,j->ik', raw > 0, [4, 2, 1]))
