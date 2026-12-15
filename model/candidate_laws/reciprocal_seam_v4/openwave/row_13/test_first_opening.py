"""Direct signed propagation and independent bounds for the first opening."""

from collections import defaultdict
from functools import lru_cache
from itertools import permutations, product
import json
from math import pi, sqrt
import numpy as np
from scipy.linalg import expm

from . import first_opening as f

LABEL = {".": 0, "C": 1, "U": 4, "L": 5}
Q = np.array([0, 1, 1, 1, 0, -3])


def determinant():
    basis = sorted(set(permutations([1, 1, 2, 2, 3, 3])))
    v = np.zeros(len(basis))
    for a, b in product(permutations((1, 2, 3)), repeat=2):
        order = sum(x > y for t in (a, b) for i, x in enumerate(t) for y in t[i + 1 :])
        v[basis.index(a + b)] = (-1) ** order / 6
    swaps = []
    for j in range(5):
        swaps.append(
            [basis.index((*w[:j], w[j + 1], w[j], *w[j + 2 :])) for w in basis]
        )
    return v, swaps


TAG, SWAP = determinant()


@lru_cache(maxsize=None)
def orbit(delta):
    h = np.diag([0, delta / 108]) + pi / 4 * np.array([[1, -1], [-1, 1]])
    return expm(-1j * h)[:, 0]


def cut(w, side):
    return np.cumsum(Q[list(w)]) - 3 * (side == "P")


def visit(data, side, links, hold=()):
    # Resolve all 90 colour assignments. Factor the unchanged electric phase.
    price = 0
    evolved = {}
    for w, x in data.items():
        energy = sum(cut(w, side) ** 2) / 108
        price += energy * np.vdot(x, x).real
        evolved[w] = x * np.exp(-1j * energy)
    for j in links:
        if j in hold or all(w[j] == w[j + 1] != 1 for w in evolved):
            continue
        out = defaultdict(lambda: np.zeros(len(TAG), complex))
        for w, x in evolved.items():
            a, b = w[j : j + 2]
            if a == b:
                if a == 1:
                    y = x[SWAP[w[:j].count(1)]]
                    price += pi / 4 * np.vdot(x, x - y).real
                    out[w] += (x + 1j * y) / (1 + 1j)
                else:
                    out[w] += x
                continue
            u = (*w[:j], b, a, *w[j + 2 :])
            # Earlier disjoint turns have not changed this price. Undo just
            # the incident electric phase for the coherence between w and u.
            r = sum(Q[list(w[:j])]) - 3 * (side == "P")
            delta = (r + Q[b]) ** 2 - (r + Q[a]) ** 2
            y = evolved.get(u, np.zeros_like(x)) * np.exp(1j * delta / 108)
            price += pi / 4 * np.vdot(x, x - y).real
            stay, move = orbit(delta)
            out[w] += stay * x
            out[u] += move * x
        evolved = dict(out)
    assert abs(sum(np.vdot(x, x) for x in evolved.values()) - 1) < 2e-12
    return price, evolved


def observe(data, side):
    hit = double = both = 0
    for w, x in data.items():
        q = Q[list(w)]
        assert q[0] == q[-1] == 0
        charged = np.flatnonzero(q)
        j = 4 if side == "N" else 3
        gap = charged[j] - charged[j - 1] - 1
        assert cut(w, side)[charged[j - 1]] == 0
        tags = abs(np.vdot(TAG, x)) ** 2
        both += tags
        if gap > 0:
            assert sum(w[charged[j - 1] + 1 : charged[j]]) == 0
            hit += tags
            if gap > 1:
                double += tags
    return np.array([hit, double, both])


def initial(side, k, exposed):
    variants = list(f.words(side, exposed, k))
    return {tuple(LABEL[a] for a in w): TAG / sqrt(len(variants)) for w in variants}


def test_full_dynamics():
    _, slots = f.n.chart()
    a, b = [np.flatnonzero(slots == t) for t in (1, 2)]
    saved = json.loads(f.OUT.read_bytes())
    assert saved == f.report()
    for side in "NP":
        for index in range(2):
            mixture = {}
            for count, pair in enumerate(f.MOUTHS):
                if count < 2 and side == "P":
                    continue
                k = pair[index]
                data = initial(side, k, count)
                np.testing.assert_allclose(observe(data, side), [0, 0, 1], atol=1e-12)
                pa, x = visit(data, side, a)
                pb, y = visit(x, side, b)
                _, held = visit(data, side, a, hold=(k - 1, k + 1))
                _, free_tag = visit(x, side, b, hold=(k,))
                np.testing.assert_allclose(observe(held, side), [0, 0, 1], atol=1e-12)
                assert observe(free_tag, side)[2] > 1 - 1e-12
                ha, double, tags = observe(x, side)
                hb, _, tb = observe(y, side)
                row = f.arm(side, count, k, slots)
                np.testing.assert_allclose(
                    [pa, ha, double, pb, tb, hb, tags],
                    [*row.values(), 1],
                    atol=1e-11,
                    rtol=0,
                )
                if side == "N" and count == 2:
                    continue
                weight = 1 if side == "P" else [1 / 16, 15 / 16][count]
                assert mixture.keys().isdisjoint(data)
                mixture.update({w: sqrt(weight) * x for w, x in data.items()})
            pa, x = visit(mixture, side, a)
            pb, y = visit(x, side, b)
            ha, double, tags = observe(x, side)
            hb, _, tb = observe(y, side)
            row = saved["readings"][side][index]
            np.testing.assert_allclose(
                [pa, ha, double, pb, tb, hb, tags],
                [*(v / f.UNIT for v in row.values()), 1],
                atol=6e-11,
                rtol=0,
            )


def test_flank_bound_and_supplier():
    # Screened layouts without endpoint guards. Stretching the inner
    # spacings increases electric price by the corresponding squared cut.
    for side in "NP":
        left = (1, 1, 1, -3) if side == "N" else (1, 1, 1)
        right = (1, 1, 1, -3)
        for a, b in product(set(permutations(left)), set(permutations(right))):
            cuts = np.cumsum(a + b) - 3 * (side == "P")
            assert sum(cuts**2) >= (12 if side == "N" else 11)
            assert cuts[len(a) - 1] == 0
            assert min(cuts[len(a) - 2] ** 2, cuts[len(a)] ** 2) >= 1
        assert min(f.U[side]) > 220
    for q in (1, -3):
        assert abs(abs(orbit(-(q**2))[1]) ** 2 - f.transfer(q)) < 2e-15
    p = f.transfer(1)
    assert f.transfer(3) < p < 0.5
    assert p * 15 / 16 > 0.468746
    assert 1 - (1 - p) ** 2 > 0.749996
    readings = json.loads(f.OUT.read_bytes())["readings"]
    for t in readings["N"]:
        assert t["price_A"] / f.UNIT + 0.006 + 0.01 < 0.873
        assert t["price_B"] / f.UNIT - 0.006 - 0.928 > 2.32
    for t in readings["P"]:
        assert max(t["price_A"], t["price_B"]) / f.UNIT + 6.3 + 0.006 < 446 * 9 / 108


def test_measured_fifty_one_percent_and_incoming_banks():
    p = f.transfer(1)
    assert 12 / 108 + (f.G + 1 / 108) * (1 + (0.51 - p) / (p * (1 - p))) > 0.93756
    # Bound the lost norm of the square root of the price on the failure arm.
    err = 0.000060
    required = 1 + (0.51 - err - p) / (p * (1 - p))
    floor = 12 / 108 + (f.G + 1 / 108) * required
    root = sqrt((1 - err**2) * floor) - sqrt(167) * err
    assert root > 0 and root**2 > 0.93587 > 0.928 + 0.006
    src = json.loads(f.n.OUT.read_bytes())
    row = src["N"]["free"][0]
    probes = (
        np.array(row["electric"]) + pi / 2 * sum(map(np.array, row["odd"].values()))
    ) / src["unit"]
    h = probes[:2].mean()
    r = np.linalg.norm(probes[[0, 2, 3]] - h) + 4 * 0.00012
    assert 0.873 < h - r < h + r < 0.928
