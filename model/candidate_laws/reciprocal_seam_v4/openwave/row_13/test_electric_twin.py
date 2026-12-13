"""Check the neutral relabelling on every word and contact of the signed ten."""

from collections import Counter
from dataclasses import replace
from itertools import product

import numpy as np
import pytest

from ...dynamics import swap_term
from . import floor_space as f

T = (4, 1, 2, 3, 0, 5)


@pytest.fixture(scope="module")
def path():
    data, spaces, ids = f.e.m.sector(12)
    w, stride, codes, cuts = data
    assert w.shape == (83160, 12)
    t = codes.searchsorted(np.asarray(T)[w] @ stride)
    np.testing.assert_array_equal(w[t], np.asarray(T)[w])
    np.testing.assert_array_equal(t[t], np.arange(len(w)))
    np.testing.assert_array_equal(cuts[t], cuts)
    return data, spaces, ids, t


def test_all_contacts(path):
    data, _, _, t = path
    w, _, _, cuts = data
    assert (cuts.min(), cuts.max()) == (-6, 6)
    # Native write with individual colour names, including both orientations.
    for a, b, flux in product(range(6), range(6), range(-6, 7)):
        term = swap_term(a, b, flux)
        assert swap_term(T[a], T[b], flux) == replace(
            term, left=T[term.left], right=T[term.right]
        )
    contacts = sum(f.e.m.route(12, False)["layers"], [])
    assert sorted(contacts) == list(range(11))
    for k in contacts:
        stay, move, swap = f.e.m.release.block(k, f.e.m.RATE, *data)
        np.testing.assert_array_equal(t[swap], swap[t])
        np.testing.assert_array_equal(stay[t], stay)
        np.testing.assert_array_equal(move[t], move)
        # On CC, the rank selects the same transposition of ordinary names.
        cc = (w[:, k] == 1) & (w[:, k + 1] == 1)
        rank = np.where(cc, (w[:, :k] == 1).sum(axis=1), -1)
        np.testing.assert_array_equal(rank[t], rank)


def test_gap_union(path):
    (w, _, _, cuts), _, _, t = path
    one, both = [set(f.orbits(w, f.split_rows(w, cuts, n))) for n in (1, 2)]
    initial = one | both
    twin = {tuple(sorted(int(t[i]) for i in group)) for group in initial}
    assert (len(one), len(both), len(initial), len(initial & twin)) == (24, 36, 60, 56)
    missing = twin - initial
    assert len(missing) == 4 and all(len(g) == 1 for g in missing)
    assert {f.spelling(w[i]) for (i,) in missing} == {
        f"_{left}UU{right}_" for left, right in product(("CLCC", "CCLC"), repeat=2)
    }
    for (i,) in missing:
        assert (t[i],) in both
        assert tuple(w[t[i], 5:7]) == (0, 0)
        assert tuple(w[i, 5:7]) == (4, 4)
    # Independent gap predicate using only charged addresses, forgetting stock.
    charged = np.nonzero((w == 1) | (w == 5))[1].reshape(-1, 8)
    m = charged[:, 4] - charged[:, 3] - 1
    rows = np.flatnonzero((np.sum(cuts**2, axis=1) == 12) & (m > 0))
    full = set(f.orbits(w, rows))
    assert full == initial | twin
    assert Counter(m[g[0]] for g in full) == {2: 16, 3: 32, 4: 16}
    for group in full:
        # The vacancy bit does not distinguish members of an admitted orbit.
        assert all(tuple(w[i, 5:7]) in set(product((0, 4), repeat=2)) for i in group)
        for i in group:
            interior = w[i, charged[i, 3] + 1 : charged[i, 4]]
            assert (0 in interior) == (group in initial)


def test_veto_address_selection_breaks_symmetry(path):
    (w, *_), spaces, ids, t = path
    accepted = np.zeros(len(w), dtype=bool)
    accepted[ids[spaces[:, 8] - spaces[:, 0] <= 9]] = True
    assert accepted.sum() == 4860
    assert (accepted & accepted[t]).sum() == 1090
    i = np.flatnonzero(accepted & ~accepted[t])[0]
    assert f.spelling(w[i]) == "__CCUCCUCCLL"
    assert f.spelling(w[t[i]]) == "UUCC_CC_CCLL"
