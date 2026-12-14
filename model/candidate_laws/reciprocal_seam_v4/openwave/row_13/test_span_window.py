"""Independent local overlap, terminal-geometry and full-inventory controls."""

from fractions import Fraction as F
import json

import numpy as np
from scipy.linalg import expm

from . import span_window as s

DATA = json.loads(s.OUT.read_bytes())


def test_gate_bounds():
    # 3.14 < π < 22/7 and sin w / w ≥ 1 - w²/6.
    w2 = F(11, 14) ** 2 + F(1, 6) ** 2
    assert (F(157, 200) * (1 - w2 / 6)) ** 2 > F(24, 49)
    assert F(1, 2) < F(25, 49)
    # Check the actual generators on every pair of admissible electric cuts.
    for e in range(-6, 7):
        for q in [-3, 0, 1]:
            if abs(e + q) > 6:
                continue
            h = np.diag([e**2, (e + q) ** 2]) / 108
            u = expm(-1j * (h + np.pi / 4 * np.array([[1, -1], [-1, 1]])))
            for j in np.eye(2):
                for k in u:
                    y = np.vstack((j, k))
                    assert np.linalg.eigvalsh(y.conj().T @ y).min() > 2 / 7


def test_patterns_and_replay():
    assert s.read() == DATA
    assert len(s.MASKS) == 220
    for span in (10, 11):
        cost, _, _ = s.system(DATA["layers"], [0, 1], span)
        for mask, value in zip(s.MASKS, cost[0], strict=True):
            yes = 0 not in mask and 11 not in mask
            if span == 10:
                yes |= {0, 10}.isdisjoint(mask) or {1, 11}.isdisjoint(mask)
            assert value == yes


def test_last_certain_stops():
    # Two packed launches. For the second, prepare the inverse image of
    # a packed word at count five. Every later operation remains free.
    for side, tail in (("N", [4, 5, 5]), ("P", [5, 4, 4])):
        g, _ = s.source.f.panel(side)
        data, _ = s.source.extension(g, side)
        words, stride, codes, cuts = data
        swaps = [(np.eye(5) + a - 1j * (np.eye(5) - a)) / 2 for a in g.signs]
        gates = [s.source.m.gate(k, data, swaps) for k in range(11)]
        phase = np.exp(-1j * (cuts**2).sum(1) / 108)[:, None, None]
        body = sum(([1, 1, member] for member in tail), [])
        occupied = words != 0
        span = 12 - occupied.argmax(1) - occupied[:, ::-1].argmax(1)
        even = np.eye(5)
        for k in (0, 2, 4):
            even = even @ ((np.eye(5) + g.signs[k]) / 2)
        ray = np.linalg.eigh(even)[1][:, -1]

        def step(x, count):
            x *= phase
            for j in DATA["layers"][count % 4]:
                gates[j](x)

        for limit, offset, packed, final in [
            (10, 0, [0] * 3 + body, 6),
            (11, 5, body + [0] * 3, 11),
        ]:
            x = np.zeros((len(words), 5, 1), complex)
            row = codes.searchsorted(np.array(packed) @ stride)
            assert words[row].tolist() == packed
            x[row, :, 0] = ray
            for t in reversed(range(offset)):
                x = x.conj()
                step(x, t)
                x = x.conj()
            for t in range(final):
                assert np.linalg.norm(x[span > limit]) < 1e-12
                step(x, t)
            assert abs(np.linalg.norm(x) - 1) < 1e-12
            assert np.linalg.norm(x[span > limit]) ** 2 > (24 / 49) ** (limit - 8)
