"""Audit the entire antisymmetric block and the separately sampled charge records."""
from itertools import combinations

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import charge_spectrum as s


def embedding(words):
    """Integer columns. Each squared norm is two."""
    pairs = list(combinations(range(4), 2))
    t = np.zeros((12, 6), int)
    for k, w in enumerate(words):
        i, j = w.index(5), w.index(6)
        t[k, pairs.index(tuple(sorted((i, j))))] = 1 if i < j else -1
    return pairs, t


@pytest.mark.parametrize("gain", [1., .5])
def test_exact_intertwining_and_contact_control(gain):
    # Units of 1/12 remove every denominator at both gains. Reverse word
    # order on the single to use A,B,C,D.
    h = s.compile_bank((5,), gain)[-1][::-1, ::-1]
    np.testing.assert_array_equal(h, s.compile_bank((6,), gain)[-1][::-1, ::-1])
    words, _, _, _, joint = s.compile_bank((5, 6), gain)
    pairs, t = embedding(words)
    for x in h, joint:
        np.testing.assert_allclose(12*x, np.rint(12*x), atol=1e-14, rtol=0)
    a = np.rint(12*h).astype(int)
    # Represent a wedge by a 4 by 4 skew matrix. Act on each index.
    out = []
    for i, j in pairs:
        m = np.zeros((4, 4), int)
        m[i, j], m[j, i] = 1, -1
        b = a@m+m@a.T-3*m
        out.append([b[k, l] for k, l in pairs])
    np.testing.assert_array_equal(np.rint(12*joint).astype(int)@t, t@np.array(out).T)
    # Only the exchange of two occupied ends changes. No single can see it.
    other = s.compile_bank((5, 6), gain, contact=gain/2)[-1]
    np.testing.assert_array_equal(h, s.compile_bank((5,), gain, contact=gain/2)[-1][::-1, ::-1])
    shift = t.T@(other-joint)@t/2
    np.testing.assert_allclose(shift, np.diag([-gain/2 if 1 in p else 0 for p in pairs]),
                               atol=1e-14)


@pytest.mark.parametrize("time", [1/3, 1., 4.])
def test_all_pair_flights_from_single_transfers(time):
    h = s.compile_bank((5,), 1.)[-1][::-1, ::-1]
    words, _, _, _, joint = s.compile_bank((5, 6), 1.)
    pairs, t = embedding(words)
    u = expm(-1j*time*h)
    predicted = np.array([[np.linalg.det(u[np.ix_(p, q)]) for q in pairs] for p in pairs])
    np.testing.assert_allclose(expm(-1j*time*joint)@t, np.exp(1j*time/4)*t@predicted,
                               atol=1e-13, rtol=0)


def test_all_lines_from_binary_readings():
    for gain, bank in s.run().items():
        predictions = s.forecast(bank["lower"], bank["double"], gain)
        err = s.ERR+1e-9
        assert [(i, j) for _, _, i, j in predictions] == [(0, 1), (0, 2), (1, 2),
                                                          (0, 3), (1, 3), (2, 3)]
        assert min(np.diff([p[0] for p in predictions])) > 4*(3*gain+1)*err
        for rows in bank.values():
            for r in rows:
                assert abs(r["slope"]-r["current"]) < 6*gain*err
        for r, (price, slope, _, _) in zip(bank["joint"], predictions, strict=True):
            assert abs(price-r["energy"]) < 3*(3*gain+1)*err
            assert abs(slope-r["current"]) < 9*gain*err
            assert abs(r["odd_ab"][0]/s.N-1) < err
            assert abs(r["odd_ab"][1]/s.N-.5) < err
            assert r["missed_ab"] > 0 and r["rejected"] > 0


def test_charged_stocks_require_a_load_guard():
    assert s.route.guarded(5) == 3 and s.route.guarded(6) is None
    strict = s.route.repair_terms(6, 0)
    assert all(t.collar is not None and {t.left, t.right} == {4, 5} for t in strict)
    with pytest.raises(ValueError):
        s.decode([0]*5, 1.)
