from math import comb

import numpy as np
import pytest

from . import flux_closure as closure
from . import law


def _completions(fixed, value):
    """Count legal extensions by numbers of twos and ones on the unfixed ports."""
    free = law.PORTS - fixed
    return sum(comb(free, twos) * comb(free - twos, ones)
               for twos in range(free + 1) for ones in range(free - twos + 1)
               if (fixed * value + 2 * twos + ones) % law.PORTS == 0)


def test_closed_support_from_independent_cell_ball_counts():
    result = closure.run()
    assert result['universally_safe_registered_span_dimension_by_federation'] == {'20': 3, '80': 3, '320': 3}
    # A radius-0/1/2/3 ball of the icosahedron has 1/6/11/12 ports.
    # Both backgrounds have the same value throughout both balls if and
    # only if the closest differing site lies outside that radius.
    nested = [sum(_completions(size, v) ** 2 for v in range(3)) for size in (1, 6, 11, 12)]
    pairs = _completions(0, 0) ** 2
    assert result['two_cell_registered_placements'] == pairs == 5_445_111_681
    assert nested[-2:] == [3, 3]
    assert result['placements_by_witness_writes_zero_if_safe'] == {
        '0': 3, '1': pairs - nested[0], '2': nested[0] - nested[1], '3': nested[1] - nested[2]}
    counts = [_completions(1, v) for v in range(3)]
    assert result['placements_by_number_of_escaping_coins'] == {
        '0': sum(n*n for n in counts),
        '1': 2 * (counts[0] + counts[2]) * counts[1],
        '2': 2 * counts[0] * counts[2]}


def test_trusted_records_and_single_species_domains():
    result = closure.run()
    assert result['allowed_totals_by_charge'] == {'a': list(range(0, 25, 6)), 'b': list(range(0, 25, 4))}
    assert result['allowed_common_totals'] == [0, 12, 24]
    assert result['crossing'] == {
        'ports': [1, 82], 'signed_contrast': 2, 'coins': [0, 1],
        'registered_continuation_outputs_by_coin': [[0, 1], [1, 0]],
        'registered_totals_after_write': [11, 13],
        'whole_cell_residues_in_twelfths': {'a': [10, 2], 'b': [3, 9]},
        'registered_totals_after_isolated_swap': [10, 14]}
    (a, b), _ = closure.crossing_fixture()
    table = closure._registered_branches(a, b)
    for x, y, coin in np.ndindex(3, 3, 2):
        # A labelled write has a unique predecessor. Reversing a retained
        # history recursively separates initially different sharp placements.
        total = sum(table[x, y, coin])
        contrast = x - y
        assert ((total + contrast) // 2, (total - contrast) // 2) == (x, y)


def test_swapped_coin_record_fails_even_with_normalized_echo(monkeypatch):
    (a, b), _ = closure.crossing_fixture()
    seam = law.seam(law.REGISTERED, a, b)
    n = len(seam.loads)
    forged = seam.U.copy()
    forged[n:] = np.roll(forged[n:], 5 * n, axis=0)
    monkeypatch.setattr(seam, 'U', forged)
    with pytest.raises(ArithmeticError, match='labelled native balance'):
        closure._registered_branches(a, b)


def test_three_native_writes_with_every_history_retained():
    (a, b), _ = closure.crossing_fixture()
    p = a % law.PORTS
    neighbours = closure.carrier.cell().neighbours
    radius_two = {s for hop in neighbours[p] for s in neighbours[hop]} - {p} - set(neighbours[p])
    high, low = sorted(radius_two)[:2]
    via = min(set(neighbours[high]) & set(neighbours[p]))
    left = a - p
    right = b - b % law.PORTS
    initial = {offset + i: 1 for offset in (left, right) for i in range(law.PORTS)}
    initial[left + high], initial[left + low] = 2, 0
    histories = [(initial, (), 1.0)]
    for endpoints in ((left + high, left + via), (left + via, a), (a, b)):
        u, v = sorted(endpoints)
        seam = law.seam(law.REGISTERED, u, v)
        n = len(seam.loads)
        next_histories = []
        for state, history, weight in histories:
            old = state[u], state[v]
            column = (seam.U @ seam.J)[:, seam.loads.index(old)]
            for row in np.flatnonzero(abs(column) > 1e-12):
                assert row >= n
                label, out = divmod(row - n, n)
                coin, contrast = seam.labels[label]
                assert contrast == old[0] - old[1]
                after = state.copy()
                after[u], after[v] = seam.loads[out]
                next_histories.append((after, history + (coin,), weight * abs(column[row]) ** 2))
        histories = next_histories
    assert {bits for _, bits, _ in histories} == set(np.ndindex(2, 2, 2))
    assert all(weight == pytest.approx(1/8) for _, _, weight in histories)
    totals = [sum(state[left + i] for i in range(law.PORTS)) for state, _, _ in histories]
    assert sorted(totals) == [11] + [12] * 7
