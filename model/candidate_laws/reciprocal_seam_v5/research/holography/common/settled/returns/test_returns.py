"""Independent full-sector replay, signed cut controls, and a geometric sign check."""

import json
from fractions import Fraction
from math import cos, log, pi, sin

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm

from . import prefix as p
from . import survey as s


def test_receipts():
    for file, result in [
        ("survey", {**s.paths(), "bank": s.sample()}),
        ("prefix", p.joint()),
    ]:
        assert json.loads(json.dumps(result)) == json.loads(
            (s.HERE / f"{file}.json").read_bytes()
        )


def test_two_orientations():
    checked = 0
    for seats, stamps in ((p.RULER, p.ruler()["order"]), (s.SITES, s.read()["visits"])):
        edges = s.path_edges(stamps)
        native = [(seats[i], seats[j]) for i, j in edges]
        z = s.dynamics.Sector(
            native, {h: 4 * int(i == 0) for i, h in enumerate(seats)}, [0] * 11
        )
        pos = [seats.index(z.owners[word.index(4)]) for word in z.words]
        prob = {}
        for layer, (i, j) in enumerate(edges):
            observed = abs(expm(-1j * z._generator([layer]))) ** 2
            ix = [pos.index(i), pos.index(j)]
            prob[i] = observed[np.ix_(ix, ix)]
        for a in range(10):
            for b in range(a + 2, 11):
                labels = [(k, h) for k in range(a + 1, b) for h in (0, 1)]
                K = np.zeros((len(labels), len(labels)))
                for row, (k, h) in enumerate(labels):
                    for j, delta in enumerate((-1, 1)):
                        dest = k + delta, 1 - j
                        if dest in labels:
                            K[row, labels.index(dest)] = prob[k][j, h]
                visits = np.linalg.inv(np.eye(len(labels)) - K)
                for row, (k, _) in enumerate(labels):
                    predicted = sum(
                        visits[row, j] * prob[k][1, h]
                        for j, (t, h) in enumerate(labels)
                        if t == k
                    )
                    assert abs(predicted - float(s.target(a, b, k))) < 1e-13
                    checked += 1
    assert checked == 660


def test_moving_prefix_and_frozen_control():
    half = Fraction(1, 2)
    e = Fraction(1, 1000)
    for nl, nr in ((0, 0), (0, 3), (4, 1), (2, 2)):
        slopes = np.subtract(
            p.words(nl, nr, half + e), p.words(nl, nr, half - e)
        ) / float(2 * e)
        assert np.allclose(
            slopes, [log(2) * (nr - nl), log(2) * (nl - nr)], rtol=0, atol=2e-12
        )
    reads = s.sample()["returns"]
    l, r = [reads[f"3-9@{k}"] for k in (5, 7)]
    assert l["theory"] == r["theory"] == "4/3"
    assert Fraction(r["one_copy"]) - Fraction(l["one_copy"]) == Fraction(2, 15)


def test_warped_sphere():
    # Radius function f + epsilon psi in geodesic polar gauge.
    for h in (0.0, 0.37, 0.8):
        for R in (0.4, 1.25):
            for power in (3, 5):

                def f(t, h=h):
                    return sin(h * t) / h if h else t

                def W(t, h=h, R=R):
                    return (
                        (cos(h * t) - cos(h * R)) / (h * sin(h * R))
                        if h
                        else (R**2 - t * t) / (2 * R)
                    )

                def bulk(t, p=power, h=h, f=f, W=W):
                    return (
                        4
                        * pi
                        * W(t)
                        * (
                            -2 * cos(h * t) * p * t ** (p - 1)
                            - 2 * f(t) * p * (p - 1) * t ** (p - 2)
                            - 4 * h * h * f(t) * t**p
                        )
                    )

                dV = quad(lambda t, f=f, p=power: 8 * pi * f(t) * t**p, 0, R)[0]
                dA = 8 * pi * f(R) * R**power
                assert (
                    abs(quad(bulk, 0, R)[0] + dA - 2 * cos(h * R) / f(R) * dV) < 1e-11
                )
