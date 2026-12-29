"""Cross-check the pair law, the entropy comparison and the whole signal kernel."""

from itertools import product
import json
from math import cos, fsum, isclose, log, pi, sqrt

import numpy as np

from . import law, mixture, reader, trial
from .mixture import BETA, C, GAMMA, SIGNS
from .reader import dot, ETA

PORTS = law.network.ports
RHO = (2+sqrt(5))/36
PHI = (1+sqrt(5))/2


def g(p, a, b, hand):
    x, y, z = dot(p, a), dot(a, b), dot(p, b)
    det = max(0, 1 + 2*x*y*z - x*x - y*y - z*z)
    signed = law.orientation(b, a, p)*sqrt(det)
    return (1+x)*(1+y) + BETA*(z-x*y) + hand*GAMMA*signed


def from_coins(p, a, b, hand):
    # Condition on requests a,b and on both verdicts positive. The
    # probability of a set flag AND a positive first verdict is c/2.
    x, y = dot(p, a), dot(a, b)
    value = (1+x)*(1+y)/4
    if abs(x) != 1 and abs(y) != 1:
        angle = law.phase(a, b) - law.phase(a, p) + 2*hand
        c = (1-C)/2
        value += c*c*cos(pi*angle/5)/4
    return value


def test_response_law_and_joint_entropy():
    assert law.orientation(0, 1, 4) == 1
    for p in PORTS:
        left, right, center = [], [], []
        for a, b in product(PORTS, repeat=2):
            fixed = [g(p, a, b, h) for h in SIGNS]
            for h, val in zip(SIGNS, fixed, strict=True):
                assert abs(val - 4*from_coins(p, a, b, h)) < 1e-12
                assert abs(val - g(b, a, p, -h)) < 1e-12
            if a == law.network.opp[p] or b == law.network.opp[a]:
                assert fixed == [0, 0]
                continue
            assert min(fixed) > 0
            left.append(fixed[0]/144)
            right.append(fixed[1]/144)
            center.append(g(p, a, b, 0)/144)
        for values in (left, right, center):
            assert abs(fsum(values)-1) < 1e-14
        hl, hr, hc = [-fsum(x*log(x) for x in values) for values in (left, right, center)]
        assert isclose(hl, hr, abs_tol=1e-13)
        assert abs(hr-4.564452791) < 1e-9 and abs(hc-4.565891844) < 1e-9
        kl = sum(u*log(u/v) for u, v in zip(left, right, strict=True))
        assert abs(kl-0.00577995278) < 1e-10
        assert abs(hc-hr-0.00143905255) < 1e-10


def test_vote_and_signal_conditioned_on_each_input():
    linear = np.array([[dot(i, j)/4 for j in PORTS] for i in PORTS])
    constant = np.ones_like(linear)/12
    even = (np.abs(linear) == 0.25)/2 - constant
    for a, b in product((linear, constant, even), repeat=2):
        assert np.allclose(a @ b, a if a is b else 0, atol=1e-14, rtol=0)
    # Replacing the two triple coefficients but keeping their sum fixed
    # cannot be detected from the continuing signal and its vote.
    optimum = mixture.optimum()
    for hand, vote in product((-1, 0, 1), SIGNS):
        predicted = constant+(RHO*linear - vote*hand*ETA*even/5)/(1+vote*hand*ETA)
        for p, b in product(PORTS, repeat=2):
            mass, changed = 0, 0
            for a in PORTS:
                orient = law.orientation(b, a, p)
                weight = (1 + vote*orient)/2
                sigma = law.network.side(p, a)*law.network.side(a, b)*law.network.side(b, p)
                mass += weight*g(p, a, b, hand)/144
                changed += weight*(g(p, a, b, 0)+hand*orient*optimum[sigma])/144
            assert abs(mass-changed) < 1e-14
            assert abs(mass-(1+vote*hand*ETA)*predicted[p,b]/2) < 1e-14
        tv = max(sum(abs(x-y))/2 for x, y in product(predicted, repeat=2))
        assert abs(tv-PHI*RHO/(1+vote*hand*ETA)) < 1e-14
    assert 3*80*PHI*RHO**10 < 1.98e-7


def test_oblique_half_turn_and_affine_obstruction():
    # Build a three-dimensional realization of the measured Gram table.
    gram = np.array([[dot(i, j) for j in PORTS] for i in PORTS])
    eigenvalues, vectors = np.linalg.eigh(gram)
    assert np.allclose(eigenvalues[-3:], 4) and np.allclose(eigenvalues[:-3], 0)
    points = 2*vectors[:, -3:]
    opt = mixture.optimum()
    for q, v in product(PORTS, repeat=2):
        if abs(dot(q, v)) == 1:
            continue
        normal = np.cross(points[q], points[v])
        normal /= np.linalg.norm(normal)
        rotation = 2*np.outer(normal, normal)-np.eye(3)
        images = points @ rotation
        permutation = np.argmax(images @ points.T, axis=1)
        assert sorted(permutation) == list(PORTS)
        assert np.allclose(images, points[permutation], atol=1e-13, rtol=0)
        # Affine input responses are linear here because the free term
        # is odd. Project onto the linear subspace using the tight frame.
        for rule, expected in ((opt, False),
                               ({s: mixture.affine(s) for s in SIGNS}, True)):
            values = np.array([law.orientation(v, q, p) *
                               rule[law.network.side(p, q) * law.network.side(q, v)
                                    * law.network.side(v, p)] for p in PORTS])
            assert np.allclose(gram @ values / 4, values, atol=1e-13, rtol=0) == expected


def test_frozen_mixture_runs_and_margins():
    records = json.loads((trial.HERE / "mixture.json").read_text())
    opt = mixture.optimum()
    assert abs(mixture.price(1, opt[1])-mixture.price(-1, opt[-1])) < 1e-14
    assert abs(sum(opt.values())*5/18 - ETA) < 1e-14
    for run, spec in zip(records, mixture.SERIES, strict=True):
        assert (run["level"], run["first"], run["count"]) == spec
        n = run["repeated"] + sum(m+p for _, m, p in run["distinct"])
        assert n == (300, 2640)[run["level"]]*run["count"]
        neg, pos = list(mixture.report(run))
        for sign, mean, width, lo, hi in (neg, pos):
            assert lo < hi
            assert abs(mean-mixture.affine(sign)) < width < abs(mean-opt[sign])
        assert neg[-1] < pos[-2]


def test_frozen_masked_comparisons():
    records = json.loads((trial.HERE / "results.json").read_text())
    passed = []
    for row, (spec, hand) in zip(records["runs"], product(trial.SERIES, (1, -1, 2)), strict=True):
        assert (row["level"], row["first"], row["count"]) == spec
        assert row["hand"] == hand
        n, total = row["votes"]
        assert n == (300, 2640)[row["level"]]*row["count"]
        sense = hand if hand != 2 else 0
        assert abs(total/n-sense*ETA) < sqrt(2*log(480)/n)
        assert [x[0] for x in row["entries"]] == list(range(2, (6,12)[row["level"]], 2))
        assert all(x[1] == (7,31)[row["level"]]*row["count"] for x in row["entries"])
        scores = {0: 0, -1: sum(x[2] for x in row["entries"]), 1: sum(x[3] for x in row["entries"])}
        passed.append(all(scores[sense] - scores[y] > log(480) for y in scores if y != sense))
    assert passed == [True, False, False, True, True, True]
    for level, entry in enumerate(records["controls"]):
        assert entry["changes"][0] == [[], [0], [], [0]]
        assert entry["changes"][1][3] == ([1], [4])[level]
        assert all(not c[2] and c[1] == c[3] for c in entry["changes"])
        assert all(not any(c) for c in entry["changes"][3-level:])
