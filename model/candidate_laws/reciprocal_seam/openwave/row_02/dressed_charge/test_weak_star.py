"""Independent chamber arithmetic for the order and angular comparisons."""

from itertools import permutations, product
from math import comb, gcd, sqrt

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import repair_terms, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_star as t

w = t.w
SWAP = np.eye(16).reshape(4, 4, 4, 4).transpose(1, 0, 2, 3).reshape(16, 16)


def test_current_and_prepared_arms():
    assert t.opening() == dict(initial=[9, 12, 3], armed=[6, 9, 3], final=[9, 12, 0])
    for old in (9, 12):
        terms = repair_terms(0, 6, old)
        assert {a.flux for a in terms if a.left == 5} == {old-3}
    for l, r in product(set(permutations((4, 5, 5))), set(permutations((6, 0, 0)))):
        value = 0
        for a, b in zip(l, r, strict=True):
            step = swap_term(a, b, value)
            assert (step.left, step.right, step.amplitude) == (b, a, 1)
            value = step.flux
        assert value == 3
    rate, v, u = t.source()
    assert abs(rate-3/11/8*(1+1/sqrt(5))/48*11/384*(1+7*sqrt(2)/10)) < 1e-14
    np.testing.assert_allclose(np.array([v, u])@np.array([v, u]).T, np.eye(2), atol=1e-14)


def test_orders_by_intersection():
    # Project the two permitted gateway triples independently of spectator enumeration.
    a = t.basis()
    effect = np.zeros((220, 4, 4))
    for word, v in zip(w.WORDS, a, strict=True):
        effect[t.TRIPLES.index(tuple(sorted(word)))] += np.outer(v, v)
    np.testing.assert_allclose(effect.sum(axis=0), np.eye(4), atol=1e-14)
    numbers = [r*comb(6+r, 5)+(3-r)**2*comb(6+r, 4) for r in range(4)]
    assert numbers == [135, 161, 182, 378]
    weight = np.array([[numbers[len(set(i)&set(j))] for j in t.TRIPLES] for i in t.TRIPLES])
    left, right = t.orders()
    reduced = np.einsum("tij,tu,ukl->ikjl", effect, weight, effect, optimize=True)
    np.testing.assert_allclose(left, (9/22/924)*reduced.reshape(16, 16), atol=1e-14)
    np.testing.assert_allclose(right, left@SWAP, atol=1e-14)
    assert np.min(np.linalg.eigvalsh(left)) > 9/22*min(numbers)/924


def integer_characters():
    """Twice each character in columns 1 and sqrt(5)."""
    adj = w.ob.marker.geometry()[0].astype(int)
    inverse = np.eye(12, dtype=int)[w.ob.chamber()[2]]
    odd = np.eye(12, dtype=int)-inverse
    even = np.eye(12, dtype=int)+inverse
    terms = []
    for p in t.weak_turn.group()[0]:
        n, m = np.trace(odd[p]), np.trace((adj@odd)[p])
        assert n % 2 == m % 10 == 0
        terms.append([(2, 0), (n//2, m//10), (n//2, -m//10),
                      (2*w.ob.character(p), 0), (np.trace(even[p])-2, 0)])
    return np.array(terms, dtype=np.int64).transpose(2, 1, 0)


def integer_meter(ports):
    """Trace each chart with one matched swap, counting spectator fillings exactly."""
    h, c, z = (m.astype(np.int64) for m in w.chamber())
    projector = (10*c, 10*c-h@c)  # 600 times the projector, in 1 and sqrt(10).
    idx = {pair: j for j, pair in enumerate(w.PAIRS)}

    def route(p):
        return [idx[tuple(sorted((p[i], p[j])))] for i, j in w.PAIRS]

    charts = [route(p) for p in t.weak_turn.group()[0]]
    turn = np.array([a[charts] for a in projector])
    tau = np.arange(12)
    tau[list(ports)] = ports[::-1]
    # The unexchanged labels fix the multiset of the exchanged ones.
    weights = {}
    for j, (u, a, b) in enumerate(w.WORDS):
        single = {u: "U", a: "L", b: "L"}
        free = [x for x in ports if x not in single]
        for local in product("DV", repeat=len(free)):
            labels = single | dict(zip(free, local, strict=True))
            word = tuple(labels[x] for x in ports)
            weights.setdefault(word, np.zeros(660, dtype=int))[j] = comb(
                9-len(free), 5-local.count("D"))
    vals = np.zeros((2, 60), dtype=object)
    for word, counts in weights.items():
        b = z.T@(counts[:, None]*z)
        matrices = [b] if word == word[::-1] else [b, b[:, route(tau)]]
        for m in matrices:
            x = np.einsum("pgij,ji->pg", turn, m).astype(object)
            y = np.einsum("pgij,ij->pg", turn, m).astype(object)
            vals[0] += x[0]*y[0]+10*x[1]*y[1]
            vals[1] += x[0]*y[1]+x[1]*y[0]
    a, b = integer_characters()
    coeffs = np.stack((a@vals[0], 5*(b@vals[1]), b@vals[0], a@vals[1]), axis=1)
    den = 120*(600*66*126)**2
    exact = []
    for row in coeffs:
        d = gcd(*row, den)
        exact.append((*map(int, row//d), den//d))
    return exact


def test_independent_spectral_selector():
    a = (904846861, 0, 2945124, 6845352, 6351048000)
    b = (904846861, 0, -2945124, 6845352, 6351048000)
    adjacent = integer_meter((0, 1))
    assert adjacent == [(1091588081, 0, 0, 148240, 6351048000), a, b,
                        (2778330389, 0, 0, 30169260, 19053144000),
                        (15479402623, 0, 0, 79993584, 95265720000)]
    single = integer_meter((0,))
    assert single[1:4] == [(203719, 0, 0, 0, 653400)]*3
    slow, fast = t.singlet((1, 3)), t.singlet((1, 2))
    eig, v = np.linalg.eigh(t.meter((0, 1)))
    gains = [np.dot(r[:4], np.sqrt([1, 2, 5, 10]))/r[4] for r in adjacent]
    np.testing.assert_allclose(eig, np.repeat(np.array(gains)[[2, 1, 3, 4, 0]], [3, 3, 4, 5, 1]))
    np.testing.assert_allclose(v.T@SWAP@v, np.diag([-1]*6+[1]*10), atol=1e-12)
    for effect, keep in ((slow, [0, 1, 2, 15]), (fast, [3, 4, 5, 15])):
        np.testing.assert_allclose(v.T@effect@v, np.diag(np.isin(np.arange(16), keep)), atol=1e-12)
    _, x, y = t.source()
    mass = (v.T@np.kron(x, y))**2
    np.testing.assert_allclose([a.sum() for a in np.split(mass, [3, 6, 10, 15])],
                               [.25, .25, 1/3, 1/6, 0], atol=1e-13)


def test_finite_filters_and_failures():
    result = t.run()
    start, b, h, a = result["source"]
    assert start > b > h > a > 0
    data = result["rows"]
    for row in data.values():
        assert 0 < row["passed"] < row["retained"] <= t.SHOTS
        assert abs(row["dark"]/row["passed"]-row["dark_probability"]) < row["radius"]
        assert row["radius"] < .003
    for name, mode in (("low", 0), ("middle", 1)):
        assert data[name]["dark_probability"] > .999
        assert .12 < data[name]["keep"] < .13
        retained, yes = data[name]["singlets"][mode]
        assert yes/retained > .999
    assert data["high"]["dark_probability"] < .0001
    assert data["same"]["dark"] == 0
    assert data["recorded"]["complete"] == data["middle"]["complete"]
    assert abs(data["recorded"]["dark_probability"]-.5) < 1e-14
