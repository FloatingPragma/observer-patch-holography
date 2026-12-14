"""Causal windows, conditional disturbance and independent score controls."""

import json
from fractions import Fraction as F
from itertools import product
import numpy as np
import pytest

from . import material_clock as m


def test_early_counts_and_held_source():
    assert m.read() == json.loads(m.OUT.read_bytes())
    # Integer products. Each layer on the marker space has denominator 1+i.
    eye = np.eye(6, dtype=complex)
    a, b = (np.rint((1 + 1j) * z) for z in (m.s.A, m.s.B))
    u = eye
    expected = [[0, 0]] * 4 + [[0, 4], [4, 4], [0, -9], [-9, -9]]
    for n, row in enumerate(expected):
        for i, j in [(0, 1), (1, 0)]:
            v = u[j, i] * u[j, 5 - i].conj()
            assert 64 * v.imag == 2**n * row[i]
        if n < 7:
            u = (a, b)[n % 2] @ u
    assert abs(u[0, 1]) ** 2 == pytest.approx(10)
    assert abs(u[1, 0]) ** 2 == pytest.approx(10)
    # Two source directions invisible to the one-site unprobed histogram.
    trials = dict(m.s.launches())
    base = trials["dephased"]
    for name, sign in [("inner", 1), ("even_inner", -1)]:
        d = trials[name] - base
        np.testing.assert_allclose(d, -sign * m.J / 6)
        np.testing.assert_array_equal(d.diagonal(), np.zeros(6))
        q = m.s.scores(d, 1)[0]
        S = m.nearest(d)[7]
        np.testing.assert_allclose(q.sum(), -64 * S / 9, atol=1e-14)
        for k in [1, 0]:
            u = m.s.A if k else m.s.B
            np.testing.assert_allclose(u @ d @ u.conj().T, d, atol=1e-14)
        np.testing.assert_allclose(
            m.s.scores(d, 1)[2] + m.s.scores(d, 0)[2], 0, atol=1e-14
        )
    # Dephase the same launch, with every intervention and wait still live.
    assert abs(m.nearest(base)).max() < 1e-14
    with pytest.raises(ValueError):
        m.clock(m.J, 9)


def test_no_cancel_bound():
    assert sum(k.conj().T @ k for k in map(m.weak, m.PAIRS)) == pytest.approx(m.s.EYE)
    # Maximal signed effect without averaging over the other sender's pulse.
    for i, j in [(0, 1), (1, 0)]:
        for z in (-1, 0, 1):
            rows = []
            for sign in (-1, 1):
                tags = [z, z]
                tags[i] = sign
                rows.append((m.visit(7) @ m.pulse(tags))[j])
            h = sum(
                sign * np.outer(row.conj(), row)
                for sign, row in zip((-1, 1), rows, strict=True)
            )
            assert np.linalg.matrix_rank(h) == 2
            assert np.linalg.norm(h, ord="nuc") ** 2 == pytest.approx(295 / 1024)
            assert np.trace(-m.J @ h / 6) == pytest.approx(-3 / 64)
    assert F(1732, 1000) ** 2 < 3 and F(537, 1000) ** 2 > F(295, 1024)
    assert F(3, 64) - F(537, 1000) * (1 - F(866, 1000) + F(4, 65)) / 6 > F(29, 1000)


def test_every_reported_first_branch():
    # The triangle bound includes arbitrary conditioning on both first weak bits.
    # Its second part uses the full tracial background, no marker postselection.
    eps = F(1, 65536)
    pulse = F(1, 4)
    t = F(1, 128)
    assert F(518, 1000) ** 2 > 2 - F(1732, 1000)
    first_cost = t * pulse * F(518, 1000) / 6 * F(537, 1000)
    weak_cost = ((1 + eps) / (1 - eps)) ** 4 - 1
    assert weak_cost < F(123, 10**6)
    assert 3 * t / 64 - first_cost - weak_cost > F(153, 10**6)
    assert 3 * t / 64 * pulse * 2 * eps / (1 + eps**2) > F(27, 10**10)
    # Direct check in the prepared one-marker version with a stronger meter.
    eps = F(1, 128)
    a = F(243, 256)
    loss = (a * pulse * F(518, 1000) + (1 + a) * (((1 + eps) / (1 - eps)) ** 4 - 1)) / 6
    assert 3 * a / 64 - F(537, 1000) * loss > F(22, 1000)
    r, h = float(pulse), float(eps)
    u = m.visit(7)
    for sgn in (-1, 1):
        x = (m.s.EYE - float(a) * sgn * m.J) / 6
        for tags in m.PAIRS:
            launched = np.zeros((6, 6), complex)
            for active in product((0, 1), repeat=2):
                weight = r ** sum(active) * (1 - r) ** (2 - sum(active))
                op = u @ m.pulse(np.array(tags) * active)
                launched += weight * op @ x @ op.conj().T
            for bits in m.PAIRS:
                k = np.prod(
                    [1 + bit * h * (2 * m.s.EYE[j] - 1) for j, bit in enumerate(bits)],
                    axis=0,
                )
                post = k[:, None] * launched * k[None, :]
                post /= post.trace()
                assert np.linalg.norm(post - x, ord=2) < float(loss)
                for gap in (8, 10, 64):
                    wait = m.visit(gap) @ u.conj().T
                    assert max(sgn * m.nearest(wait @ post @ wait.conj().T)[7]) < -0.022
