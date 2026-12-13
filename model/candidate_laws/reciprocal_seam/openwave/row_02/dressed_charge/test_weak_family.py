"""Independent algebra, whole-word and dynamical checks of the neutral receiver."""

from math import factorial, sqrt

import numpy as np
from scipy.sparse.linalg import expm_multiply
from sympy import Matrix

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_family as f


def test_four_price_lines_and_both_contact_factors():
    h, odd, z = (m.astype(np.int64) for m in f.w.chamber())
    c = f.central().astype(np.int64)
    d = h-10*np.eye(66, dtype=np.int64)
    incidence = np.array([[int(a in pair) for pair in f.w.PAIRS] for a in range(12)])
    assert not (incidence@c).any()
    assert not (odd@(2*c-odd)).any()
    sectors = (odd, 2*c-odd)
    for sector, square in zip(sectors, (10, 2), strict=True):
        assert np.trace(sector) == 240 and np.trace(d@sector) == 0
        np.testing.assert_array_equal(sector@sector, 30*sector)
        np.testing.assert_array_equal(d@d@sector, square*sector)
    np.testing.assert_array_equal((c@z.T)@(z@c), 66*c@c)
    u, l, r = np.array(f.w.WORDS).T
    for pole in f.POLES:
        for stock, scalar, coeff in ((u == pole, 4, 9), ((l == pole) | (r == pole), 2, 54)):
            direct = (c@z.T)@(stock[:, None]*(z@c))
            np.testing.assert_array_equal(direct, c@((scalar+coeff*incidence[pole])[:, None]*c))

    assert 162**2 % 1009 == 10 and 439**2 % 1009 == 2 and 439*244 % 1009 == 162
    lines = [(d@p+s*p) % 1009 for s, p in
             zip((-162, -439, 439, 162), sectors+sectors[::-1], strict=True)]
    minor = [6, 12, 34, 43]
    for pole in f.POLES:
        determinants = []
        for i, j, _ in f.matched():
            m = lines[j]@(incidence[pole, :, None]*lines[i]) % 1009
            determinants.append(int(Matrix(m[minor][:, minor]).det()) % 1009)
        assert determinants == [420, 222, 721, 1001, 649]
    assert min(pair[0] for pair in f.exchange_means().values()) > .0004


def test_each_side_can_reverse_its_bin_without_changing_the_other():
    # The all-pair sector, inventory and bridge are preserved by both reflections.
    for pole in f.POLES:
        turn = f.turn(pole)
        reflection = next(r[f.w.ob.chamber()[2]] for r in f.w.ob.marker.geometry()[1][::2]
                          if r[pole] == f.w.ob.chamber()[2][pole] and
                          np.array_equal(r[r], np.arange(12)))
        np.testing.assert_array_equal(reflection[turn[reflection]], np.argsort(turn))
        for k in (1, 2):
            a = f.modes(pole, k)
            np.testing.assert_allclose(a[f.lift(turn)], f.ROOTS[k]*a, atol=1e-14)
            np.testing.assert_allclose(abs(a.T@a[f.lift(reflection)]), np.eye(4), atol=1e-14)


def test_one_complete_word_row_per_orbit_with_the_electric_price():
    words, lookup = f.words()
    reps, ids, (s, t) = f.reduce_words(words, lookup)
    assert (len(words), len(reps)) == (425040, 15400)
    assert np.all(np.bincount(ids[ids >= 0]) == 25)
    k, l = 2, 1
    book = f.model()
    x = book[0]
    np.testing.assert_array_equal(words[reps], x)
    valid, end = f.endpoints(x, k, l)
    np.testing.assert_allclose(end.conj().T@end, np.eye(16), atol=1e-13)
    # Independent endpoint amplitudes on all placements without reducing rotations.
    left = f.w.chamber()[2]@f.modes(8, k)[:, 1]/sqrt(66)
    right = f.modes(10, l)[:, 2]
    all_rows = np.zeros(len(words), complex)
    for triple, value in zip(f.w.WORDS, left, strict=True):
        u, i, j = triple
        v, w = np.array(f.w.PAIRS).T+12
        all_rows[lookup[i, j, u, v, w]] = value*right
    vec = np.zeros(len(x), complex)
    vec[valid] = end[:, 6]
    expanded = vec[ids]*f.ROOTS[(k*s+l*t) % 5]/5
    expanded[ids < 0] = 0
    np.testing.assert_allclose(all_rows, expanded, atol=1e-14)

    from model.candidate_laws.reciprocal_seam.electric import swap_term
    field = 3*(words[:, :2] >= 12).sum(axis=1)
    direct = field[reps]**2/36*all_rows[reps]
    for i, j in (*f.EDGES, *((i+12, j+12) for i, j in f.EDGES), (8, 22)):
        swapped = np.where(x == i, j, np.where(x == j, i, x))
        swapped[:, :2].sort(axis=1)
        swapped[:, 2:].sort(axis=1)
        dest = lookup[tuple(swapped.T)]
        rate = 1. if j < 12 else .5 if i >= 12 else f.GAIN
        direct += rate/2*(all_rows[reps]-all_rows[dest])
        if i == 8 and j == 22:
            a = (x[:, :2] == i).any(axis=1)
            b = (x[:, :2] == j).any(axis=1)
            delta = swap_term(5, 0).flux*(a.astype(int)-b.astype(int))
            np.testing.assert_array_equal(field[dest]-field[reps], delta)
    np.testing.assert_allclose(f.generator(book, k, l, .5)@vec, 5*direct, atol=1e-13)


def test_alternate_exponential_and_first_order_transfer():
    assert 2*54**201*202/(factorial(201)*(202-54)) < 3e-29
    book = f.model()
    h = f.generator(book, 1, 2, 1.)
    assert np.max(abs(h-h.getH())) < 1e-14
    valid, end = f.endpoints(book[0], 1, 2)
    src = np.zeros((len(valid), 4), complex)
    src[valid] = end[:, ::4]
    state = expm_multiply(-.25j*h, src)
    target = end.conj().T@state[valid]
    check = f.transfer(book, 1, 2, 1., time=.25).reshape(16, 4)
    np.testing.assert_allclose(target, np.exp(-.25j*13.5)*check, atol=1e-13)
    base = f.generator(book, 1, 2, 1., gain=0)
    np.testing.assert_allclose(base@src, (f.ENERGIES+f.ENERGIES[0])*src, atol=1e-13)
    weak = f.transfer(book, 1, 2, 1., gain=1e-5)
    order = end.conj().T@((h-base)@src)[valid]/f.GAIN
    for i, j, m in f.matched():
        assert abs(f.ENERGIES[j]+f.ENERGIES[m]-f.ENERGIES[i]-f.ENERGIES[0]) < 1e-14
        assert abs(abs(weak[j, m, i])-f.TIME*1e-5*abs(order[4*j+m, i])) < 2e-9


def test_two_releases_with_the_same_charged_daughter():
    result = f.run()
    for key in ("common", "detuned"):
        data = result[key]
        first = data["first"]
        assert sum(r["trials"] for r in first)+data["misses"] == f.TRIALS
        for row in first+data["second"]:
            assert np.sum(row["prices"])+row["other"] == row["trials"]
        for j, second in enumerate(data["second"], 1):
            assert second["trials"]+second["reset_misses"] == first[3]["prices"][j][3-j]
            assert second["prices"][0][j] > 0
    for kind in ("signal", "joint"):
        for ordinary, control in zip(result["common"][kind], result["detuned"][kind], strict=True):
            assert control[1] < ordinary[0]
    assert result["common"]["joint"][1][0] > 1e-11
    for actual, fresh in zip(result["common"]["joint"], result["common"]["fresh"], strict=True):
        assert actual[1] < fresh[0]
