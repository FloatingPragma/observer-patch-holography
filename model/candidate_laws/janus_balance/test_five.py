"""Audit the minimum memory, all prepared response tables and every settled book."""

from functools import cache
from itertools import product
import json
from math import atanh, log, sqrt, tanh
from pathlib import Path

from flint import ctx
import numpy as np
import pytest

from . import five, five_replay, five_trial, four


I = np.eye(2)
X = np.array([[0, 1], [1, 0]])
Z = np.diag([1, -1])
Y = 1j*X@Z
G = 1/sqrt(5)
H = atanh(G)
SIGNS = (-1, 1)


def tensor(*axes):
    term = np.array([[1]])
    for axis in axes:
        term = np.kron(term, axis)
    return term


def reference(terms):
    w, basis = np.linalg.eigh(sum(terms))
    weights = np.exp(w-w.max())
    return (basis*(weights/weights.sum())) @ basis.conj().T


def rank(rho, a, b):
    # Flatten the complete spin matrix across the cut, with ket and bra together.
    l, r = 2**a, 2**b
    flat = rho.reshape(l, r, l, r).transpose(0, 2, 1, 3).reshape(l*l, r*r)
    return np.linalg.matrix_rank(flat, tol=1e-12)


@pytest.mark.parametrize("size", range(2, 8))
def test_growth_and_separation(size):
    links = [tensor(*([I]*i+[X, Z]+[I]*(size-i-2))) for i in range(size-1)]
    weights = [(.65+.09*i)*(-1)**i for i in range(len(links))]
    rho = reference([h*op for h, op in zip(weights, links, strict=True)])
    for cut in range(1, size):
        assert rank(rho, cut, size-cut) == 2**min(cut, size-cut)
    if size >= 4:
        a, b = links[0], links[-1]
        cov = np.trace(rho@a@b)-np.trace(rho@a)*np.trace(rho@b)
        assert (-1)**size * weights[0]*weights[-1]*cov > 1e-10
    middle = size//2-1
    links[middle] = np.zeros_like(links[middle])
    assert rank(reference(links), middle+1, size-middle-1) == 1


@cache
def table():
    with ctx.workprec(192):
        rows = five.tables()
        for row in rows.values():
            assert all(p > 0 and p.rad() < 1e-45 for p, _ in row)
            assert sum(p for p, _ in row).contains(1)
        return {key: [(float(p), port) for p, port in row] for key, row in rows.items()}


@cache
def local(key, x, y):
    result = np.zeros((2, 2), dtype=complex)
    for weight, port in table()[key]:
        chosen = five.turn(port, x, y)
        assert chosen == five_replay.rotated(port, x, y)
        a, b, c = map(float, four.coordinates(chosen))
        result += weight*(I+a*X+b*Y+c*Z)/2
    return result


def prepared(parities, cut):
    l, m, n, r = parities
    rho = np.zeros((32, 32), dtype=complex)
    for u, j, k, v in product(SIGNS, repeat=4):
        for weight, pair in table()["flags"]:
            def flank(bit, x, y):
                if cut:
                    return (local("side0", x, y)+local("side1", x, y))/2
                return local(f"side{bit}", x, y)

            rho += weight/16*tensor((I+u*Z)/2, flank(pair//2, l*u, j),
                                    local(f"centre{pair}", m*j, k),
                                    flank(pair % 2, r*v, n*k), (I+v*Z)/2)
    return rho


def predictions(cut):
    b = tanh(sqrt(3)*H)/sqrt(3)
    a, e, d = (G+b)/2, (G-b)/2, G*b
    if cut:
        u = sqrt((1+G)/2)
        a = u-(u-a)/(1+G)
        b /= 2
        e = 0
    return {"P": a, "S": a, "PS": a*a if cut else d, "Q": b, "R": b,
            "QS": a*b if cut else d, "PR": a*b if cut else d, "-PQR": e, "-QRS": e}


@pytest.mark.parametrize("signs", product(SIGNS, repeat=4))
def test_all_questions(signs):
    i, j, k, l = signs
    p, q = i*tensor(Z, X, I, I, I), j*tensor(I, Y, X, I, I)
    r, s = k*tensor(I, I, Y, Y, I), l*tensor(I, I, I, X, Z)
    rho = prepared(signs, False)
    np.testing.assert_allclose(rho, reference([H*(p+q+r+s)]), atol=1e-13, rtol=0)
    assert [rank(rho, cut, 5-cut) for cut in range(1, 5)] == [2, 4, 4, 2]
    for cut in (False, True):
        table_rho = prepared(signs, cut) if cut else rho
        operators = (p, s, p@s, q, r, q@s, p@r, -p@q@r, -q@r@s)
        for op, value in zip(operators, predictions(cut).values(), strict=True):
            assert abs(np.trace(table_rho@op)-value) < 1e-13


def data():
    return json.loads(Path(__file__).with_name("five.json").read_text(encoding="utf-8"))


def test_coordinate_control():
    # The original wrong sign was too small for the planned intervals to catch.
    # Check the entry directly as well as testing the resulting spin matrix.
    _, port = table()["centre2"][0]
    assert float(four.coordinates(9)[2]) < 0 < float(four.coordinates(port)[2])
    archived = json.loads(Path(__file__).with_name("five_port9.json").read_text(encoding="utf-8"))
    for initial, fixed in zip(archived, data(), strict=True):
        assert initial["sha256"] != fixed["sha256"]
        for field in ("start", "size", "atlas", "paths", "homes", "cut"):
            assert initial[field] == fixed[field]
        for word, (minus, plus) in initial["counts"].items():
            assert minus+plus == 1125
            assert abs((plus-minus)/1125-predictions(initial["cut"])[word]) < sqrt(2*log(720)/1125)


@pytest.mark.parametrize("cut", [False, True])
def test_books(cut):
    assert five_trial.collect(cut) == data()[int(cut)]


def test_frozen_intervals():
    radius = sqrt(2*log(720)/1125)
    for row in data():
        cut = row["cut"]
        assert row["paths"] == len(five.paths()) == 15
        assert row["counts"].keys() == predictions(cut).keys()
        for word, (minus, plus) in row["counts"].items():
            assert minus+plus == 1125
            observed = (plus-minus)/1125
            assert abs(observed-predictions(cut)[word]) < radius
            if word in ("Q", "R"):
                assert abs(observed-predictions(not cut)[word]) > radius
