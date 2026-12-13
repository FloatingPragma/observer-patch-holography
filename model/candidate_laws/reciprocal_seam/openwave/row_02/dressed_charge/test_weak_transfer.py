"""Audit charge, angular recovery and spectral weights by resolving individual swaps."""

from collections import defaultdict
from itertools import product
from math import exp, pi, sqrt

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_transfer as p
from model.candidate_laws.reciprocal_seam import electric


def test_reciprocal_routes():
    # A full endpoint transposition is the forward path followed by
    # every edge but the last in reverse. No assumption of empty relays.
    for a, b in product((0, 4, 5, 6), repeat=2):
        for middle in product((0, 1, 4, 5, 6), repeat=3):
            word = [a, *middle, b]
            field = [0]*4
            for i in [0, 1, 2, 3, 2, 1, 0]:
                r = electric.swap_term(word[i], word[i+1], field[i])
                field[i] = r.flux
                word[i:i+2] = [r.left, r.right]
            assert word == [b, *middle, a]
            assert field == [electric.CHARGE_THIRDS[b]-electric.CHARGE_THIRDS[a]]*4
    _, _, _, c, _ = p.g.graph()
    values, vec = np.linalg.eigh(np.array(c.T*c, float))
    for path in p.PATHS:
        kick = np.array(c.T*p.g.write(path), float).ravel()
        energy = (vec.T@kick)**2/(36*values)
        omega = np.sqrt(values*(1-values/36))
        assert abs(energy.sum()-.5) < 1e-14
        assert abs(p.route(path)["overlap"]-exp(-.5*sum(energy/omega))) < 1e-14
    assert abs(p.route(p.PATHS[0])["overlap"]-p.route(p.PATHS[1])["overlap"]) > .01


def expand(angular, angle):
    # Enumerate both complete entrance columns. Every nontrivial slot
    # has a 2 by 2 rotation. The target and blank are checked separately.
    u = np.exp(-.5j*angle)*np.cos(angle/2)
    v = 1j*np.exp(-.5j*angle)*np.sin(angle/2)
    if angular:
        basis = p.t.delivery.f.star.basis()
        first = basis[p.t.m.w.WORDS.index(p.g.TRIPLE)]
        column = basis@(first/np.linalg.norm(first))
        terms = [(tuple(zip(row, (4, 5, 5))), a) for row, a in
                 zip(p.t.m.w.WORDS, column, strict=True)]
    else:
        terms = [(((i, 5), (j, 6)), 1/sqrt(132)) for i, j in p.t.m.w.ob.WORDS]
    out = defaultdict(complex)
    target = {}
    for (word, amp), j in product(terms, range(12)):
        src = dict(word)
        target[((j, 6),), tuple(sorted(word))] = amp/sqrt(12)
        slots = sorted(src.keys() | {j})
        entries = [(src.get(i, 0), 6 if i == j else 0) for i in slots]
        # Include the coherent identity for D facing D.
        for bits in product((0, 1), repeat=len(slots)):
            ends = [[], []]
            s = amp/sqrt(12)
            for i, labels, bit in zip(slots, entries, bits, strict=True):
                s *= (u, v)[bit]
                for side in range(2):
                    x = labels[side ^ bit]
                    if x:
                        ends[side].append((i, x))
            out[tuple(ends[0]), tuple(ends[1])] += s
    counts = np.zeros(4)
    for (_, right), x in out.items():
        counts[sum(label != 4 for _, label in right)] += abs(x)**2
    return counts, sum(a*out[k] for k, a in target.items())


def test_complete_columns_and_charge():
    for angular in (False, True):
        for angle in (.47, pi/2, pi):
            dist, overlap = expand(angular, angle)
            assert abs(sum(dist)-1) < 1e-12
            np.testing.assert_allclose(dist, p.local_outputs(angular, angle), atol=1e-12, rtol=0)
            assert abs(dist@np.arange(-1, 3)-np.sin(angle/2)**2) < 1e-12
            w = np.array(p.lines(angular), float)
            assert abs(overlap-w@(-np.exp(-1j*angle))**np.arange(len(w))) < 1e-12


def test_angular_multiplicity_and_moments():
    # A sharp ULL arrangement sees three unlike pairs if D overlaps one of
    # its three slots, four otherwise. Every unlike pair resolves both signs.
    prob = [sp.Rational(0)]*5
    for j in range(12):
        n = 3+int(j not in p.g.TRIPLE)
        for bits in product((0, 1), repeat=n):
            prob[sum(bits)] += sp.Rational(1, 12*2**n)
    assert tuple(prob) == p.lines(True)
    for angular, first in [(True, [0, 0, 0, -sp.Rational(3, 16)]),
                           (False, [0, -sp.Rational(11, 24)])]:
        for power, goal in enumerate(first):
            moment = sum(x*(-1)**n*n**power for n, x in enumerate(p.lines(angular)))
            assert moment == goal


def test_forecast_does_not_use_the_arrival_bank():
    for result in p.run()["routes"]:
        eta = result["field"]["overlap"]
        for key in ("angular", "loaded"):
            angular = key == "angular"
            row = result[key]
            total = p.STARTS*p.source(angular)[1]
            w = np.array(p.lines(angular), float)
            n = np.arange(len(w))
            for bank, b in zip(row["odd"], (1, -1, 0), strict=True):
                counts = np.array(bank["counts"])
                assert bank["failure"]+sum(bank["counts"]) == total
                test = w*(1+b*eta*(-1)**n)
                assert len(counts) == 13 and not counts[len(w):].any()
                assert np.max(abs(counts[:len(w)]/sum(counts)-test)) < bank["radius"]
            for power, (a, b) in enumerate(row["difference"], 1):
                assert a <= w@((-1)**n*n**power)*eta <= b
            if angular:
                first, second, third = row["difference"]
                assert first[1]*1e6 < 100 and second[0]*1e6 > -1200
                assert third[1]*1e6 < -150000
            for k, entry in enumerate(row["samples"]):
                for side in ("charge", "recovery"):
                    bank = entry[side]
                    assert bank["failure"]+sum(bank["counts"]) == total
                assert entry["excess"][0] < (.25, .5, 1.)[k] < entry["excess"][1]
                target = ((19/4096, 17/256, 1.) if angular else (13/256, 5/576, 1.))[k]
                for field in ("tag", "predicted"):
                    assert entry[field][0] <= target <= entry[field][1]
                rec = entry["recovery"]
                freq = rec["counts"][2]/sum(rec["counts"])
                assert abs(freq-eta**2*target) < rec["radius"]
