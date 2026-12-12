"""Direct integer and word-level controls for preparation on the three openings."""

from itertools import combinations
from math import sqrt

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_zero as z

w = z.w


def test_three_enrolments_and_all_coins():
    assert z.field() == 1.25
    assert z.CONTACTS == ((2, 1553752996, 1), (8, 1553752667, 10), (0, 1553752688, 3))
    for k in (2, 3):
        histories = z.services(k)
        assert len(histories) == 5**k
        assert abs(sum(v for _, _, v in histories)-1) < 1e-14
        kept = [(f, prob) for row, f, prob in histories if row == z.KEPT[:k]]
        assert len(kept) == 2**k
        assert all(f == (-6, -6, -9)[:k] for f, _ in kept)
        assert abs(sum(v for _, v in kept)-(3/44 if k == 2 else 3/176)) < 1e-15


def test_blank_and_charge_control():
    words = np.zeros((924, 12), dtype=int)
    for row, sites in zip(words, combinations(range(12), 6), strict=True):
        row[list(sites)] = 6
    key = 7**np.arange(12, dtype=np.int64)
    labels = np.sort(words@key)
    for i, j in z.p.gp.CELL_SEAMS:
        p = np.arange(12)
        p[i], p[j] = j, i
        np.testing.assert_array_equal(np.sort(words[:, p]@key), labels)
    assert np.count_nonzero(np.all(words[:, [2, 8, 0]] == [6, 0, 0], axis=1)) == 126
    assert np.count_nonzero(words[:, 0] == 0) == 462
    # A single replacement with fully symmetric spectators is a port word.
    eye = np.eye(12, dtype=int)
    character = sum(w.ob.character(p)*eye[p] for p in w.ob.marker.geometry()[1][::2])
    assert not character.any()


def test_reference_and_actual_charged_column_recovered():
    r, prob = z.intermediate()
    assert abs(prob-(1+1/sqrt(5))/48) < 1e-14
    low = z.slow_projector()
    np.testing.assert_allclose(low@low, low, atol=1e-14)
    np.testing.assert_allclose(w.ob.chamber()[0]@low, (5-sqrt(5))*low, atol=1e-14)
    assert abs(np.trace(low)-3) < 1e-14
    # Permute the actual three stocks, not just the spatial reference.
    g = np.array([0, 11, 8, 3, 6, 10, 9, 5, 4, 2, 1, 7])
    assert any(np.array_equal(g, t) for t in w.ob.marker.geometry()[1][::2])
    standard = z.p.lines(0)
    np.testing.assert_allclose(abs(r@standard[0][w.ob.lift(g)]), 1., atol=1e-14)
    bare = z.launch("prepared")[1]
    direct = z.launch("direct")[1]
    v = w.chamber()[2]@bare
    b = w.chamber()[2]@standard[1][0]
    perm = [w.WORDS.index((g[i], *sorted((g[j], g[k])))) for i, j, k in w.WORDS]
    np.testing.assert_allclose(v/np.linalg.norm(v), b[perm]/np.linalg.norm(b), atol=1e-13)
    # The unfiltered order selects a different vector at the same price.
    assert abs(np.vdot(bare, direct))**2 < .1*np.linalg.norm(bare)**2*np.linalg.norm(direct)**2


def test_all_direct_orders_and_price():
    ports = (2, 8, 0)
    idx = [w.WORDS.index((x, *sorted(set(ports)-{x}))) for x in ports]
    h, c, transform = w.chamber()
    m = transform[idx]
    gram = 9*(3*np.eye(3, dtype=int)-1)
    np.testing.assert_array_equal(m@c@m.T, gram)
    np.testing.assert_array_equal(m@(h-10*np.eye(66, dtype=int))@c@m.T, 3*gram)
    result = z.run()
    k = 5-sqrt(10)/2
    r = (5-sqrt(5))/2
    for name, truth in dict(prepared=k, direct=k, last=k-r, one=0., half=k/2).items():
        lo, hi = result["corrected"][name]
        assert lo < truth < hi and hi-lo < .0025
    assert result["reference"][0] < r < result["reference"][1]
    success = result["data"]
    assert abs(success["direct"]["success"]-3/176*(1-3/sqrt(10))/220) < 1e-14
    assert abs(success["one"]["success"]-1/48) < 1e-14
    assert success["prepared"]["success"] > 14*success["direct"]["success"]
    assert all(0 < finished < blank < z.p.TRIALS
               for blank, finished in result["from_sharp"].values())
