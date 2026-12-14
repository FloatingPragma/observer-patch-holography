"""Countercheck the timing, ceilings and coherent removal with the native generator."""

from fractions import Fraction
from itertools import pairwise, permutations
import json

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

from ...dynamics import CHARGE_THIRDS, Sector, _layers
from . import front_gap as f

DATA = json.loads(f.OUT.read_bytes())


def test_launch_and_receipt():
    assert DATA == f.read()
    old = json.loads(f.open_tail.OUT.read_bytes())
    for side, floor in DATA["edge_floor"].items():
        # The earlier two-link instrument multiplies the launch rate by 1/4.
        a, b, x, y = (Fraction(4 * v, old["unit"]) for v in old[side]["free_gap_five"])
        bound = Fraction(floor + 320, 10**6)
        m = (a + b) / 2
        assert (
            min(a, b) > bound
            and (a - bound) * (b - bound) > (x - m) ** 2 + (y - m) ** 2
        )
    for key, trial in DATA["releases"].items():
        d = int(key)
        path = DATA["holders"][-d - 10 :]
        priority = DATA["priorities"][-d - 9 :]
        order = sorted(range(len(priority)), key=priority.__getitem__)
        edges = list(pairwise(path))
        layers = _layers([edges[k] for k in order])
        times = [0]
        # Advance the front within the native schedule, one registration at a time.
        for count in range(1, trial["stop"] + 1):
            if d - len(times) in [order[k] for k in layers[(count - 1) % len(layers)]]:
                times.append(count)
        assert len(times) == d + 1 and times[-1] == trial["stop"]
        assert (len(layers), times) == f.appointments(DATA["priorities"], d)
        q = f.followers(len(layers), times)
        assert q[1] <= f.ONE and q[-2:] == [0, 0]
        for j, r in enumerate(q[1:], 1):
            h = (times[-1] - times[j]) // len(layers)
            if h == 0:
                assert r == 0
            else:
                # The analytic supersolution also bounds the rounded recursion
                # up to a tiny absolute allowance on this finite bank.
                assert Fraction(r, f.ONE) <= Fraction(4, 5) ** j * 8 ** (
                    h - 1
                ) + Fraction(1, 10**30)


def propagate(priority, words, cut, stop, hold=False, check_gap=False):
    # Truncate only the distant inward end for an independent three-stock test.
    n = len(words[0])
    order = sorted(range(n - 1), key=priority.__getitem__)
    edges = [(k, k + 1) for k in order]
    labels = dict(enumerate(words[0]))
    flux = cut + np.cumsum([CHARGE_THIRDS[x] for x in words[0]])
    s = Sector(edges, labels, flux[order])
    x = np.zeros((len(s.words), len(words)), complex)
    for j, w in enumerate(words):
        x[s.words.index(w), j] = 1
    gates = [csr_matrix(-1j * s._generator(layer)) for layer in s.layers]
    assert len(gates) == 4
    picked = np.array([w[0] == 4 for w in s.words])
    for count in range(1, stop + 1):
        assert np.linalg.norm(x[picked]) < 1e-13
        gate = gates[(count - 1) % len(gates)]
        if hold and count == stop:
            active = [k for k in s.layers[0] if order[k] != 0]
            gate = csr_matrix(-1j * s._generator(active))
        x = expm_multiply(gate, x)
        k = stop - count
        if check_gap and k in (1, 2):
            reject = [
                w[: k + 1].count(4) != 1 or w[: 6 - k].count(0) != 5 - k
                for w in s.words
            ]
            x[reject] = 0
    return {w: v for w, v in zip(s.words, x, strict=True)}


def test_amplitudes_and_hold():
    d = 7
    priority = DATA["priorities"][-d - 9 :]
    stop = DATA["releases"][str(d)]["stop"]
    for body, e in [((4, 1, 5), 0), ((4, 1, 4), -3)]:
        words = [(0,) * d + w for w in sorted(set(permutations(body)))]
        valid = [j for j, w in enumerate(words) if w[d] == 4]
        reduced = [(0,) * (d + 1) + words[j][d + 1 :] for j in valid]
        expected = propagate(priority, reduced, e, stop)
        full = propagate(priority, words, e, stop)
        blocked = propagate(priority, words, e, stop, True)
        checked = propagate(priority, words, e, stop, check_gap=True)
        close = np.zeros((len(valid), len(valid)), complex)
        for w, v in full.items():
            if w[0] != 4:
                continue
            target = np.zeros(len(words), complex)
            target[valid] = ((1 + 1j) / 2) ** d * expected[(0,) + w[1:]]
            np.testing.assert_allclose(v, target, rtol=0, atol=2e-13)
            assert np.linalg.norm(blocked[w]) < 1e-13
            if any(w[1:6]):
                close += np.outer(v[valid].conj(), v[valid]) * 2**d
            else:
                np.testing.assert_allclose(v, checked[w], rtol=0, atol=2e-13)
        assert np.linalg.eigvalsh(close).max() <= 1 / 4 + 1e-12
