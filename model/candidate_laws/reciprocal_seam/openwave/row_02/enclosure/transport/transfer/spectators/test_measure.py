"""Exact projection, free evolution and independent one-count phase checks."""

import cmath
from fractions import Fraction as F
import json
from math import asin, exp, sqrt

import numpy as np
import sympy as sp

from . import measure as m

DATA = json.loads(m.OUT.read_bytes())
SOURCE = json.loads(m.L.src.reference.OUT.read_bytes())
SITES = sorted({i for link in DATA["links"] for i in link})
D = sp.Matrix([[int(x == i)-int(y == i) for x, y in DATA["links"]] for i in SITES])
Q = sp.Matrix([SOURCE["source"]["load_and_thirds"][str(m.L.BASE+i)][1] for i in SITES])
C = m.L.src.incidence(SOURCE["charts"][0]["faces"])[1]
G = (D.col_join(C.T)).gauss_jordan_solve(Q.col_join(sp.zeros(3, 1)))[0]


def test_replay():
    m.L.m.check_readings(json.loads(json.dumps(m.run())), DATA)
    assert DATA["single_rest_energy"] is None
    for row in DATA["trials"]:
        assert m.decode(row["bank"], DATA["cuts"], 8) == row["estimate"]
        assert row["estimate"]["stationary"] == "355/1008"
        assert row["estimate"]["held_phase"] == "-41/378"


def test_missing_directions():
    untouched = (664, 999)
    visible = [i for i, e in enumerate(DATA["links"]) if not set(e) & set(untouched)]
    # The full set of exterior path drops has two missing gradient directions.
    assert D.rank() == 12 and D[:, visible].rank() == 10
    stars = D[[SITES.index(i) for i in untouched], :].T
    assert not any(stars[visible, :]) and stars.T * stars == sp.diag(3, 2)
    assert stars.T * G == sp.Matrix([-3, -3])
    h = stars * sp.Matrix([-1, sp.Rational(-3, 2)])
    assert h.dot(h)/36 == sp.Rational(5, 24)
    for row in DATA["trials"]:
        a, b, c, d = [sp.Matrix(item["write"]) for item in row["bank"]]
        held = sp.Matrix(row["held"]["write"])
        assert held == c-b+d and held.dot(held) == 8
        assert all(not any(stars.T * u) for u in (a, b, c, d, held))
        u = -a+(b+c)/2+d
        assert D * u == D * (G-h)
        assert G.dot(u) == (G-h).dot(G-h) == sp.Rational(145, 28)
        # A deliberately wrong Gauss reference escapes all spectator drops.
        wrong = G + stars[:, 0]
        assert stars.T * wrong == sp.Matrix([0, -3])
        assert all(wrong.dot(w) == G.dot(w) for w in (a, b, c, d, held))
        assert (G.dot(G)-wrong.dot(wrong))/36 == sp.Rational(1, 12)


def test_filter_and_bills():
    assert C.T*C == 7*sp.eye(3)-sp.ones(3)
    kick = sp.eye(18)
    kick[15:, :15] = -C.T/3
    drift = sp.eye(18)
    drift[:15, 15:] = C/3
    step = drift*kick
    # Any transverse electric AND magnetic means drop out for these weights.
    average = sum((p*step**n for p, n in zip(m.WEIGHTS, m.COUNTS, strict=True)),
                  sp.zeros(18))/sum(m.WEIGHTS)
    assert average == sp.diag(sp.eye(15) - C*(C.T*C).inv()*C.T, sp.zeros(3))

    def work(x):
        e, b = x[:15, :], x[15:, :]
        return (e.dot(e) + b.dot(b) - e.dot(C*b)/3)/36

    for trial in DATA["trials"]:
        launch = (G + C*sp.Matrix(trial["pilot"])).col_join(sp.zeros(3, 1))
        bank = [step**n * launch for n in m.COUNTS]
        for obs, expected in zip(trial["bank"], trial["estimate"]["bills"], strict=True):
            w = sp.Matrix(obs["write"])
            kick = w.col_join(sp.zeros(3, 1))
            bills = [work(x+kick)-work(x) for x in bank]
            reported = [(2*w.dot(x[:15, :])+w.dot(w))/36 for x in bank]
            assert list(map(str, reported)) == obs["electric"]
            assert m.average(bills) == m.average(reported) == F(expected)
        if any(trial["pilot"]):
            assert bills[0] != reported[0] and reports_change_sign(trial["bank"][0])
        # Independent integration of the c5 electric fluctuations.
        U, lam, _ = np.linalg.svd(np.array(C, dtype=float), full_matrices=False)
        cov = (U * (9*lam / np.sqrt(1-lam**2/36))) @ U.T
        w = sp.Matrix(trial["held"]["write"])
        v = np.array(w, dtype=float).ravel()
        visibility = exp(-2 * (v @ cov @ v)/108**2)
        assert visibility > 0.97
        for x, reading in zip(bank, trial["held"]["xy"], strict=True):
            phase = -(2*w.dot(x[:15, :])+w.dot(w))/108
            assert abs(visibility*cmath.exp(1j*float(phase)) - m.L.m.xy(reading)) < 1e-12
    assert 0.001 + asin(2*sqrt(2)*0.001/0.97) < 0.004


def reports_change_sign(row):
    values = list(map(F, row["electric"]))
    return min(values) < 0 < max(values)
