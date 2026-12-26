"""Audit the direction, cancellation and five-period ambiguity of the contact clock."""

from itertools import combinations, product
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
import pytest

from ..janus import network
from . import contact, menu, ring_trial
from .exact import Q, ROOT


G = ROOT/5
SIGNS = (-1, 1)


def bias(m):
    # Iterate odds multiplication without real powers.
    x = Q()
    for _ in range(abs(m)):
        x = (x+G)/(1+x*G)
    return x if m >= 0 else -x


def test_posterior():
    for n in range(5):
        total = Q()
        for answers in product(SIGNS, repeat=n):
            mass = []
            for a in SIGNS:
                v = (1+a*G)/2
                for y in answers:
                    v *= (1+y*a*menu.dot(0, 1))/2
                mass.append(v)
            assert all(p > 0 for p in mass)
            assert (mass[1]-mass[0])/sum(mass) == bias(1+sum(answers))
            total += sum(mass)
        assert total == 1
    assert bias(0) == 0 and bias(5) > G
    with pytest.raises(ValueError, match="Unsupported"):
        contact.settle(0, 0, 0, "single", samples=4)


def forecast(m):
    r = network.frames.R[0]
    a, b = [menu.dot(r[2], r[i % 5]) for i in (m, -m)]
    return (a+b)/2, (a-b)/2, G*(a-b)/2


def test_transfer():
    # Calibrate once. Recover each conjugated question directly from the
    # eigenvalues of the conditional pair, independently of the index rule.
    g = 1/sqrt(5)
    alpha = 2*np.pi/5
    t = alpha/log((1+g)/(1-g))
    identity = np.eye(2)
    z = np.diag([1., -1.])
    q = np.array([[g, 2*g], [2*g, -g]])
    p = q.astype(complex)
    p[0, 1] *= np.exp(-2j*alpha)
    p[1, 0] = p[0, 1].conjugate()
    for m, k, s in product(range(-3, 6), (1, 2), SIGNS):
        rho = (np.eye(4)+s*value(bias(m))*np.kron(z, z))/4
        flow = np.diag(np.exp(-1j*k*t*np.log(np.diag(rho))))
        changed = flow @ np.kron(q, identity) @ flow.conj().T
        a, b, _ = map(value, forecast(k*m))
        for beta in SIGNS:
            probe = np.kron((identity+p)/2, (identity+beta*z)/2)
            assert abs(np.trace(probe @ changed)-(a+b*s*beta)) < 1e-12
    assert len({forecast(m)[:2] for m in (-3, -1, 1, 3, 5)}) == 5
    assert forecast(5) == forecast(0) and bias(5) != bias(0)


def value(x):
    return float(x.a)+sqrt(5)*float(x.b)


def rows():
    return json.loads(Path(__file__).with_name("ring.json").read_text(encoding="utf-8"))


def band(cell):
    minus, plus = cell
    radius = sqrt(2*log(7440)/(minus+plus))
    mean = (plus-minus)/(minus+plus)
    return mean-radius, mean+radius


@pytest.mark.parametrize("index", range(len(ring_trial.BLOCKS)))
def test_books(index):
    row = rows()[index]
    level, n, fixed = ring_trial.BLOCKS[index]
    assert row == ring_trial.collect(level, "single", samples=n, fixed=fixed)
    assert set(map(int, row["groups"])) == set(range(1-n, 2+n, 2))
    assert sum(sum(z[0]) for z in row["groups"].values()) == row["homes"]*row["size"]//2
    for name, cells in row["groups"].items():
        m = int(name)
        expect = [Q(), Q(), bias(m)]
        for k in ((1, 1, 2) if level else (1,)):
            expect.extend(forecast(k if fixed else k*m))
        assert len(set(map(sum, cells))) == 1
        for counts, target in zip(cells, expect, strict=True):
            low, high = band(counts)
            assert low < value(target) < high


def test_distinguish():
    data = rows()
    assert sum(len(c) for r in data for c in r["groups"].values()) == 186
    one, two, four, fixed = [row["groups"] for row in data[2:]]

    def separate(a, b, i):
        for j in (i, i+1):
            x, y = band(a[j]), band(b[j])
            if x[0] > y[1] or y[0] > x[1]:
                return True
        return False

    for i in (3, 6):
        assert all(separate(x, y, i) for x, y in combinations(four.values(), 2))
        for m in ("-1", "1", "3"):
            assert separate(two[m], fixed[m], i) == (m != "1")
        assert band(one["0"][i+1])[1] < value(G)
