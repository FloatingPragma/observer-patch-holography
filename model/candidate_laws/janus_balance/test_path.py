"""Audit the quiet reference and the two-step endpoint observable separately."""

from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
import pytest

from ..janus import network
from . import clock, menu, path, path_trial
from .exact import Q, ROOT


G = ROOT/5
S = (1+G)/2
SIGNS = (-1, 1)


def real(x):
    return float(x.a)+sqrt(5)*float(x.b)


def test_native_instrument():
    assert menu.dot(4, 5) == G
    # Projection at the middle for the two possible sender outcomes.
    for sign, q in ((1, 11), (-1, 9)):
        assert menu.dot(8, q) == S-1-sign*S
    for sign, q in ((1, 5), (-1, 7)):
        table = clock.register(clock.change(menu.sharp(q).outlets, (0,)))
        contrast = 2*G*menu.dot(0, 7)-menu.dot(7, q)
        assert contrast == G*(1-G)/2+sign*S
        for p in network.ports:
            mean = Q()
            for k, u in enumerate(menu.AXES):
                side = table.plus if network.side(p, u) == 1 else table.minus
                if table.masses[k]:
                    mean += table.masses[k]*(side[k][0]-side[k][1])
            assert mean == 2*G*menu.dot(0, p)-menu.dot(p, q)


def tensor(a, b, c):
    return np.kron(np.kron(a, b), c)


def test_endpoint_from_log():
    # Build the quiet density by mixing the four centre choices, never by
    # inserting a prescribed generator. Test all four public parities.
    g = 1/sqrt(5)
    alpha = 2*np.pi/5
    identity = np.eye(2)
    z = np.diag([1., -1.])
    spin = {0: z}
    for i, p in enumerate(network.frames.R[0]):
        v = 2*g*np.exp(1j*i*alpha)
        spin[p] = np.array([[g, v.conjugate()], [v, -g]])
    spin.update({network.opp[p]: -q for p, q in spin.items()})
    for i, j in product(network.ports, repeat=2):
        assert abs(np.trace(spin[i] @ spin[j])/2-real(menu.dot(i, j))) < 1e-14

    d, e = (spin[4]+spin[5])/2, (spin[4]-spin[5])/2
    probes = np.stack([(identity+spin[i])/2 for i in network.ports])
    for left, right in product(SIGNS, repeat=2):
        ref = np.zeros((8, 8), dtype=complex)
        for u, v, bias in product(SIGNS, repeat=3):
            i, j = u*left, v*right
            centre = i*bias*spin[4 if i == j else 5]
            ref += (1+bias*g)/8*tensor((identity+u*z)/2, (identity+centre)/2,
                                       (identity+v*z)/2)
        eigen, basis = np.linalg.eigh(ref)
        assert min(eigen) > 0
        logarithm = (basis*np.log(eigen)) @ basis.conj().T
        gap = log((1+g)/(1-g))
        target = left*tensor(z, d, identity)+right*tensor(identity, e, z)
        centred = logarithm-np.eye(8)*np.trace(logarithm)/8
        assert np.max(np.abs(centred-gap*target/2)) < 1e-13

        turn = (basis*np.exp(-2j*alpha/gap*np.log(eigen))) @ basis.conj().T
        moved = turn @ tensor(spin[1], identity, identity) @ turn.conj().T
        # The far end was absent initially and from the first commutator.
        start = tensor(spin[1], identity, identity)
        far = tensor(identity, identity, spin[1])
        first = target @ start-start @ target
        assert np.max(np.abs(first @ far-far @ first)) < 1e-14
        assert np.max(np.abs(moved @ far-far @ moved)) > .1
        device = np.zeros_like(moved)
        for lam, beta in product(SIGNS, repeat=2):
            middle = spin[11 if right*lam == 1 else 9]
            near = z @ spin[5 if left*beta == 1 else 7] @ z
            device += tensor(near, (identity+beta*middle)/2, (identity+lam*z)/2)
        assert np.max(np.abs(moved-device)) < 1e-13
        differences = np.einsum("abcdef,ida,jeb,kfc->ijk", (moved-device).reshape((2,)*6),
                                probes, probes, probes)
        assert differences.shape == (12, 12, 12)
        assert np.max(np.abs(differences)) < 1e-13


def limits(cell):
    minus, plus = cell
    radius = sqrt(2*log(3040)/(minus+plus))
    mean = (plus-minus)/(minus+plus)
    return mean-radius, mean+radius


@pytest.mark.parametrize("level", [0, 1])
def test_paths(level):
    data = json.loads(Path(__file__).with_name("path.json").read_text(encoding="utf-8"))
    g, s = real(G), real(S)
    intervals = []
    for cut in (False, True):
        row = data[2*level+int(cut)]
        assert path_trial.collect(level, cut) == row
        total = 128*len(path.paths(level))
        assert row["paths"] == (24 if level else 6)
        assert sum(sum(row[name][0]) for name in ("at4", "at5")) == total
        for name, sign in (("at4", 1), ("at5", -1)):
            assert len(set(map(sum, row[name]))) == 1
            targets = (0, 0, 0, 0, g*s, sign*g*(1-s))
            for cell, target in zip(row[name], targets, strict=True):
                a, b = limits(cell)
                assert a < target < b
        expected = (g, -1 if cut else s-1, 0 if cut else -s, g*(1-g)/2, s,
                    0 if cut else -s*s, 0 if cut else -g*s*s)
        for counts, target in zip(row["fresh"], expected, strict=True):
            assert sum(counts) == total
            a, b = limits(counts)
            assert a < target < b
        t, w = map(limits, row["fresh"][-2:])
        intervals.append(t)
        if cut:
            assert t[0]-g*w[1] < 0 < t[1]-g*w[0]
        else:
            assert t[1]-g*w[0] < 0
    assert intervals[0][1] < intervals[1][0]
