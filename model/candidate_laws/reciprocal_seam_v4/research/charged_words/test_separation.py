"""Verify the geometry before using any proposed exchange sign."""

from collections import Counter
from math import pi, sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import RATE
from .separation import E, Separation, sample
from .words import group


def test_charged_lifts_and_neutral_ground_lines():
    a = Separation()
    j = a.adj
    flip = E[:, a.opposite]
    assert np.array_equal(flip @ flip, E) and np.trace(flip) == 0
    assert np.array_equal(j @ (E+flip), np.ones((12, 12))-E-flip)
    assert np.array_equal((j @ j-5*E) @ (E-flip), np.zeros_like(E))
    assert np.array_equal(a.connection @ a.connection, 5*np.eye(6))
    for k, x in enumerate(a.axes):
        v = (E-flip)[:, x]
        predicted = (v-j @ v/sqrt(5))/2
        assert np.linalg.norm(predicted-a.line[k]) < 1e-12
        assert np.linalg.norm(a.h[k] @ predicted-RATE*(14-2*sqrt(5))*predicted) < 1e-12
        assert abs(a.gaps[k][1]-RATE*(2*sqrt(5)-2)) < 1e-12
    # Every port rotation making the same short move agrees on its line.
    checked = 0
    for (i, k), _ in a.routes.items():
        sigma = a.connection[i, k]
        stop = a.axes[i] if sigma == 1 else a.opposite[a.axes[i]]
        for p in set(group().ports):
            if p[a.axes[k]] == stop:
                r = E[:, p]
                assert np.linalg.norm(r @ a.line[k]-sigma*a.line[i]) < 1e-12
                assert np.linalg.norm(r @ a.h[k]-a.h[i] @ r) < 1e-12
                checked += 1
    assert checked == 30*5


def test_exchange_and_nonexchange_alternatives():
    a = Separation()
    assert Counter(row["exchanged"] for row in a.loops()) == {True: 10, False: 10}
    for row in a.loops():
        orientation = -1 if row["exchanged"] else 1
        assert abs(row["contrast"]-orientation) < 1e-12
        assert abs(row["separate"]-1) < 1e-12
        assert abs(row["projected"]+orientation/5**1.5) < 1e-12
    reversed_price = Separation(sign=-1)
    assert all(abs(row["contrast"]-1) < 1e-12 for row in reversed_price.loops())
    cost = a.separation_cost()
    assert abs(cost["sudden"]-pi) < 1e-12 and abs(cost["carried"]) < 1e-12
    assert cost["extra"] > 7


def test_no_inserted_sign_on_any_charged_step():
    data = sample()
    for sign, label in ((1, "charged"), (-1, "reversed")):
        a = Separation(sign=sign)
        assert np.all((a.travel == 1) | (a.travel == 0))
        assert np.all(a.travel.T == a.travel)
        reduced = a.connection if sign == 1 else np.ones((6, 6))-np.eye(6)
        assert np.linalg.norm(a.travel @ a.lift-a.lift @ reduced) < 1e-12
        r = data[label]
        expected = np.array(r["predicted"])
        assert np.max(abs(np.array(r["rates"])[:, 0]-expected)) < 1e-12
        assert np.max(abs(np.array(r["hits"])[:, 0]/data["trials"]-expected)) < data["error"]
        # Check all initial axes with a separate exponential.
        u = expm(-1j*a.generator)
        for t, p in zip(data["stops"], expected, strict=True):
            w = np.linalg.matrix_power(u, t) @ a.lift
            for i in range(6):
                assert abs(np.linalg.norm(w[12*i:12*i+12, i])**2-p) < 1e-12
    assert abs(data["charged"]["frozen"][1][0]-data["charged"]["predicted"][1]) > .27
