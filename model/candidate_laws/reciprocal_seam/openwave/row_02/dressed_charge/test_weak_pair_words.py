"""Check the filled chambers on all physical words of each occupied sector."""

from itertools import combinations

import numpy as np

from model.candidate_laws.reciprocal_seam import electric
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    gateway_pair, weak_orbital as w, weak_pair,
)
from model.executable_model.carrier import CELL_SEAMS


V, U, L, D = 0, 4, 5, 6
X = np.array([D, -1, -1, -1, L, U, V], dtype=np.int8)
FLIP = np.array([V, -1, -1, -1, L, U, D], dtype=np.int8)
KEY = 7**np.arange(12, dtype=np.int64)


def full_words(slots):
    """Put five D among the remaining sites for every assignment of the singles."""
    m = 12-len(slots[0])
    subsets = np.array(list(combinations(range(m), 5)))
    fillings = np.zeros((len(subsets), m), dtype=np.int8)
    fillings[np.arange(len(subsets))[:, None], subsets] = D
    words = np.empty((len(slots), len(subsets), 12), dtype=np.int8)
    for block, sites in zip(words, slots, strict=True):
        block[:, sites] = [U]+[L]*(11-m)
        block[:, np.setdiff1d(np.arange(12), sites)] = fillings
    return words.reshape(-1, 12)


def lookup(words):
    keys = words@KEY
    order = keys.argsort()
    ordered = keys[order]
    assert np.all(np.diff(ordered) > 0)

    def find(target):
        rows = order[np.searchsorted(ordered, target)]
        np.testing.assert_array_equal(keys[rows], target)
        return rows
    return find


def check_dwell(words, columns, prices):
    """Exchange all stocks, including spectator pairs, on each actual edge."""
    find = lookup(words)
    keys = words@KEY
    out = np.zeros_like(columns)
    for i, j in CELL_SEAMS:
        target = keys+(words[:, j]-words[:, i])*(KEY[i]-KEY[j])
        out += (columns-columns[find(target)])/2
    np.testing.assert_allclose(out, columns*prices, atol=1e-14, rtol=0)


def check_lowering(words, columns):
    # Distinct fillings remain orthogonal. Group only by the exact lowered word.
    _, groups = np.unique(np.where(words == U, L, words)@KEY, return_inverse=True)
    sums = np.zeros((groups.max()+1, columns.shape[1]))
    np.add.at(sums, groups, columns)
    np.testing.assert_allclose(sums, 0, atol=1e-14)


def inputs(x):
    adj = np.zeros((12, 12))
    for i, j in CELL_SEAMS:
        adj[i, j] = adj[j, i] = 1
    _, basis = np.linalg.eigh(5*np.eye(12)-adj)
    slow = basis[:, 1:4]@basis[:, 1:4].T
    near = np.flatnonzero(adj[x])
    v = slow[:, near[0]]-slow[:, near[1]]
    v /= np.linalg.norm(v)
    # Keep the near pentagon and extend it evenly instead of oddly.
    opposite = (np.eye(12)+adj+adj@adj).argmin(axis=1)
    even = v.copy()
    even[opposite[near]] = v[near]
    return np.column_stack((v, even))


def test_filled_singlet_and_both_strict_outputs():
    _, a, h, i, j = next(g for g in gateway_pair.GATES if g[0] == 79044661257994)
    mouths = (a[i], h[j])
    assert mouths == weak_pair.MOUTHS == (0, 3)
    ref, charged = full_words(w.ob.WORDS), full_words(w.WORDS)
    assert ref.shape == (33264, 12) and charged.shape == (83160, 12)
    q = np.array(electric.CHARGE_THIRDS)
    for sector, loads, thirds in [(ref, 12, -18), (charged, 13, -21), (X[charged], 11, -15)]:
        assert np.all((sector == D).sum(axis=1)+(sector != V).sum(axis=1) == loads)
        assert np.all(q[sector].sum(axis=1) == thirds)

    # Columns in mouth order, each with a slow reference and an even control.
    u = np.column_stack([inputs(x) for x in mouths])
    np.testing.assert_allclose(np.sum(u**2, axis=0), 1, atol=1e-14)
    for k, x in enumerate(mouths):
        np.testing.assert_allclose(u[x, 2*k:2*k+2], 0, atol=1e-14)
    i, j = (ref == U).argmax(axis=1), (ref == L).argmax(axis=1)
    r = (u[j]-u[i])/np.sqrt(24*252)
    np.testing.assert_allclose((r*r).sum(axis=0), 1, rtol=1e-12)
    np.testing.assert_allclose(r[lookup(ref)(X[ref]@KEY)], -r, atol=1e-15)
    check_lowering(ref, r)
    blank_prices = np.tile([(5-np.sqrt(5))/2, 3], 2)
    check_dwell(ref, r, blank_prices)

    raw = np.zeros((len(charged), 4))
    factors = {}
    # The strict outputs are products for fixed collar and weak ordering.
    # Compute each local factor by actually replacing its incident stock.
    for before, after, sector, sign in [
        (V, L, charged, 1), (D, U, X[charged], -1),
        (V, U, FLIP[charged], -1), (D, L, FLIP[X[charged]], 1),
    ]:
        find = lookup(sector)
        actual = np.zeros_like(raw)
        for k, x in enumerate(mouths):
            mask = ref[:, x] == before
            moved = ref[mask].copy()
            moved[:, x] = after
            cols = slice(2*k, 2*k+2)
            actual[find(moved@KEY), cols] = r[mask, cols]
        if before == V and after == L:
            raw[:] = actual
        np.testing.assert_allclose(actual, sign*raw, atol=1e-15)
        # Retain the signed overlap with the normalized factor for each output.
        factors[before, after] = (actual*raw).sum(axis=0)/np.sqrt(11/24)
    np.testing.assert_allclose((raw*raw).sum(axis=0), 11/24, rtol=1e-12)
    check_lowering(charged, raw)

    # Project the full outputs onto the normalized uniform spectator sums.
    small = raw.reshape(660, 126, 4).sum(axis=1)/np.sqrt(126)
    np.testing.assert_allclose(np.repeat(small, 126, axis=0)/np.sqrt(126), raw, atol=1e-15)
    lines = []
    for s, line in zip((-1, 1), w.select(small)[2], strict=True):
        col = np.repeat(w.chamber()[2]@line, 126, axis=0)/np.sqrt(66*126)
        rates = (col*col).sum(axis=0)
        contrast = np.tile([7*np.sqrt(2)/10, 1/np.sqrt(2)], 2)
        np.testing.assert_allclose(rates, (11/384)*(1-s*contrast), rtol=1e-11)
        np.testing.assert_allclose((raw*col).sum(axis=0), rates, rtol=1e-11)
        lines.append(col)
    projected = np.column_stack(lines)
    check_lowering(charged, projected)
    prices = np.repeat(5+np.array([-1, 1])*np.sqrt(10)/2, 4)
    # A different doublet is present at the reference price, outside type four.
    i, j, k = np.array(w.WORDS).T
    same = np.repeat(2*u[i]-u[j]-u[k], 126, axis=0)/np.sqrt(360*126)
    check_lowering(charged, same)
    np.testing.assert_allclose((same*same).sum(axis=0), 1, rtol=1e-11)
    np.testing.assert_allclose((raw*same).sum(axis=0), -33/np.sqrt(48*360), rtol=1e-11)
    np.testing.assert_allclose(same.T@projected, 0, atol=1e-14)
    check_dwell(charged, np.column_stack([projected, same]), np.r_[prices, blank_prices])
    check_dwell(X[charged], -projected, prices)
    check_joint_outputs(factors, (projected*projected).sum(axis=0).reshape(2, 2, 2))


def check_joint_outputs(factors, rates):
    """Contract both ends with the signed write, keeping coins and currents separate."""
    for before, direction in [((D, V), 1), ((V, D), -1)]:
        terms = electric.repair_terms(*before, flux=0)
        assert len(terms) == 4
        assert {(t.collar, t.left, t.right, t.flux, float(t.amplitude)) for t in terms} == {
            ((coin, 2*direction), l, r, f, amp)
            for coin in (0, 1) for l, r, f, amp in (
                (U, L, 3 if direction == 1 else 0, .5),
                (L, U, 0 if direction == 1 else -3, -.5),
            )
        }
        for current in (0, 3*direction):
            selected = [t for t in terms if t.flux == current]
            weight = 0.
            for t in selected:
                # Normalize by the incident D,V or V,D probability amplitude.
                a = factors[before[0], t.left][:2]
                h = factors[before[1], t.right][2:]
                coeff = float(t.amplitude)*a*h/(11/24)
                np.testing.assert_allclose(coeff, -.5 if t.left == U else .5, rtol=1e-12)
                weight += coeff**2
            np.testing.assert_allclose(weight, .5, rtol=1e-12)
            for i, j in np.ndindex(2, 2):
                for excited in (False, True):
                    k = int(excited)
                    joint = weight[k]*rates[i, 0, k]*rates[j, 1, k]
                    expected, _ = weak_pair.fringe(0, (1, 1), current, excited, (i, j))
                    np.testing.assert_allclose(joint, expected, rtol=1e-11, atol=0)
