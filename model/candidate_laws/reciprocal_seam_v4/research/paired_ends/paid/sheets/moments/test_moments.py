"""Check the real-space instrument against independent spectral and contact calculations."""

from copy import deepcopy
from dataclasses import replace
from fractions import Fraction
from itertools import product

import numpy as np
import pytest

from ......dynamics import Sector
from ... import spatial
from ...read import Unresolved, intersects
from .. import T
from . import SEED, SPAN, TRIALS, compare, reader as r, source as s
from .__main__ import run


@pytest.fixture(scope="module")
def result():
    return run(raw=True)


def test_every_release_and_reserved_check(result):
    checks = result["checks"]
    assert all(checks["overlap"].values())
    for name, law in s.cases().items():
        assert checks["exchange"][name]["common"] == (name in ("ordinary", "flip"))
        for entry in result["panels"][name].values():
            report = entry["report"]
            assert all(report["held"])
            for key, actual in (("near", law.near), ("far", law.far), ("even", law.even),
                                ("speed", (*law.speed[:2], abs(law.speed[2])))):
                for (a, b), x in zip(report[key], actual, strict=True):
                    assert a <= x <= b
            assert report["fee"][0] <= T*law.fee <= report["fee"][1]
            link = np.diag(law.near)-np.diag(law.far, -1)
            for key, matrix in (("rest", link),
                                ("threshold", link+2*min(0, law.even[2])*np.eye(8))):
                price = T*np.linalg.svd(matrix, compute_uv=False)[-1]
                low, high = report[key]
                assert low <= price <= high
                assert high-low < (.0016 if key == "rest" and name == "minus" else .00013)
            assert (report["corner"] == "pi") == (name == "minus")
            for key, totals in entry["data"].items():
                assert len(entry["costs"][key]) == len(totals)
                for missed, neg, pos in totals:
                    assert missed+neg+pos == TRIALS and min(missed, neg, pos) > 0
    for entry in result["panels"]["ordinary"].values():
        assert entry["report"]["hidden_share"] > .995
        assert entry["matching"]["excludes_two_prices"]
        assert entry["matching"]["excludes_multiple_swaps"]
        a, b = entry["matching"]["ratio"]
        assert 1.6113 < a <= b < 1.6114


def test_spectral_oracle():
    # Degree at most ten in each harmonic. Eleven points per direction
    # reproduce each local moment exactly in real arithmetic.
    law = s.cases()["ordinary"]
    grid = np.array(list(product(np.arange(11)*2*np.pi/11, repeat=3)))
    h = np.array([spatial.spatial(8, k, spatial.SLOPE) for k in grid])
    eigen, axes = np.linalg.eigh(h+law.fee*np.eye(32))
    blocks = s.moments(law)
    for rows in s.settings(8).values():
        for setting in rows:
            i, j, delta, power, axis = setting
            spin = np.array([1., 0.]) if axis is None else np.array([1., 1j**axis])/np.sqrt(2)
            a = spin.conj() @ axes[:, 2*i:2*i+2]
            b = spin.conj() @ axes[:, 2*j:2*j+2]
            arms = [1] if i == j and delta == s.ZERO else [1, -1]
            value = debit = refusal = 0.
            for arm in arms:
                amp = a
                if len(arms) == 2:
                    phase = 1 if axis is None else -1j
                    amp = (a+arm*phase*np.exp(1j*(grid @ delta))[:, None]*b)/np.sqrt(2)
                weight = abs(amp)**2/len(grid)
                assert abs(weight.sum()-1) < 1e-13
                value += arm*np.sum(weight*eigen**power)/len(arms)
                x = (weight*np.maximum(0, eigen)).sum()
                y = (weight*np.maximum(0, -eigen)).sum()
                debit += (x+y)/(2*len(arms))
                refusal += (x*weight[eigen < 0].sum()+y*weight[eigen > 0].sum())/len(arms)
            assert abs(value-s.expected(blocks, setting)) < 2e-13
            assert abs(value-s.meter(blocks, setting)) < SPAN**power*1e-11
            cost = s.cost(blocks, setting)
            for key, w in (("transfer", debit), ("refusal", refusal)):
                assert cost[key][0] <= w <= cost[key][1]


def normal_matrices(law, x, y):
    p = (np.arange(124)*2*np.pi+51*x-34*y)/124
    result = np.zeros((5, 32, 32), complex)
    for z in p:
        k = np.array([x, y, z])
        u = np.dot(law.even, (1-np.cos(k))**2)/2
        link = np.diag(law.near+u)-np.diag(law.far, -1)
        w = np.sin(k)*law.speed
        spin = np.array([[w[2], w[0]-1j*w[1]], [w[0]+1j*w[1], -w[2]]])
        a = np.kron(np.eye(8), spin)
        b = np.kron(link, np.eye(2))
        h = np.block([[a, b], [b.T, -a]])+law.fee*np.eye(32)
        power = np.eye(32)
        for out in result:
            power = power @ h
            out += power/len(p)
    return result


def test_sign_ambiguity_is_a_matrix_identity(result):
    laws = s.cases()
    for x, y in ((0, 0), (.17, -.22), (2.1, 1.)):
        diff = normal_matrices(laws["plus"], x, y)-normal_matrices(laws["minus"], x, y)
        assert np.max(abs(diff[:4])) < 2e-14
        law = laws["plus"]
        assert abs(diff[4, 0, 20]-3/8*law.even[2]**3*law.far[0]*law.far[1]) < 1e-14
        other = normal_matrices(laws["ordinary"], x, y)-normal_matrices(laws["flip"], x, y)
        assert np.max(abs(other)) < 2e-14
    panels = result["panels"]
    for bank in ("L", "R"):
        plus, minus = [panels[name][bank] for name in ("plus", "minus")]
        assert plus["report"]["threshold"][0] > 204*minus["report"]["threshold"][1]
        assert minus["report"]["rest"][0] > 39
        assert not intersects(*(r.bounds(r.tap(e["data"]["taps"][-1], 5)) for e in (plus, minus)))


def test_exact_normal_averages():
    f = {-2: Fraction(1, 8), -1: Fraction(-1, 2), 1: Fraction(-1, 2), 2: Fraction(1, 8)}
    sin2 = {-2: Fraction(-1, 4), 0: Fraction(1, 2), 2: Fraction(-1, 4)}

    def mean(*terms):
        return sum(np.prod([term[i] for i, term in zip(p, terms, strict=True)])
                   for p in product(*terms) if sum(p) == 0)

    assert mean(f) == 0 and mean(f, f) == Fraction(17, 32)
    assert mean(f, f, f) == Fraction(3, 16)
    assert mean(f, f, f)+3*mean(f, sin2) == 0


def test_unseen_components():
    for a, b in ((1, 1), (2, 1), (7, -3), (0, 2), (-1, 1)):
        lower = r.hidden_share(r.iv.mpf(a*a+b*b), r.iv.mpf(a**3+b**3))
        exact = max(a*a, b*b)/(a*a+b*b)
        assert lower <= exact
        if a*b >= 0:
            assert lower > exact-1e-9
    with pytest.raises(Unresolved):
        r.hidden_share(r.iv.mpf(1), r.iv.mpf(2))


def test_native_words_and_disjoint_swaps(result):
    for entries in result["checks"]["native"].values():
        for e in entries:
            assert e["contacts"] == [1] and e["max_error"] < 1e-12
    # Three active swaps on one tree, separated by two frozen contacts.
    sector = Sector([(0, 1), (2, 3), (4, 5), (1, 2), (3, 4)],
                    dict(enumerate((0, 1, 5, 2, 5, 0))), [2, -3, 0, -1, 1])
    assert sector.layers[0] == (0, 1, 2)
    h = sector._generator(sector.layers[0])
    rows = list(compare.sharp(.307*h+2.55*np.eye(len(h))))
    assert {n for n, _, _ in rows} == {1, 2, 3}
    for n, ratio, kurtosis in rows:
        assert abs(n-ratio) < 1e-11
        assert kurtosis >= 3-2/n-1e-10


def test_fresh_links_and_held_tamper():
    law = s.cases()["ordinary"]
    fresh = replace(law, near=tuple(np.linspace(.19, .21, 8)),
                    far=tuple(np.linspace(.36, .4, 7)), even=(.18, .19, .21),
                    speed=(.38, .32, -.3), fee=-.1/T)
    data = s.release(fresh, np.random.default_rng(SEED+1))
    fit = r.recover(data)
    assert all(r.report(fit, data["held"])["held"])
    held = deepcopy(data["held"])
    held[1][1], held[1][2] = held[1][2], held[1][1]
    assert r.report(fit, held)["held"] == [True, False, True]
    with pytest.raises(Unresolved):
        r.tap([TRIALS, 0, 0], 1)
    with pytest.raises(ValueError):
        r.tap([1, 0, 1], 2)
    with pytest.raises(ValueError):
        s.hops(replace(law, fee=1.))
    with pytest.raises(Unresolved):
        r.least([.2, -.1], [.2])
    with pytest.raises(Unresolved):
        r.recover({**data, "taps": data["taps"][:-1]+[[TRIALS//2, 0, TRIALS//2]]})
