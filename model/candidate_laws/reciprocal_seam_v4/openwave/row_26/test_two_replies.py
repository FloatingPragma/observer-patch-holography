"""Exact repeat controls and a direct check of the two exterior reply settings."""

from itertools import product
import json

import numpy as np
from sympy import Matrix, zeros

from . import outside_history as h
from . import exterior_balance as e


def incoming():
    """Computational diagonals of the 15 source columns times 729·32^7."""
    words = h.s.WORDS
    fixed = np.stack([(words == words[:, g]).all(1) for g in h.w.GROUP], axis=1)
    x = np.zeros(720, dtype=np.int64)
    x[0] = 1
    y = np.zeros_like(x)
    columns = [np.full(729, 32**7)]
    for j in range(1, 8):
        for edge in (1, 3, 0, 2, 4):
            # Coefficients of the powered sweep after each 2T multiplication.
            p = h.w.LEFT[edge]
            x, y = x + y + x[p] - y[p], y - x + y[p] + x[p]
        columns.extend((fixed @ z) * 32 ** (7 - j) for z in (x, y))
    return np.stack(columns, axis=1)


def test_repeat_rates_and_blind_direction():
    outside, rates = h.tables()
    space = Matrix.hstack(*outside.nullspace())
    arms = Matrix.hstack(*h.arms().values())
    assert space.cols == 3 and arms.rank() == 2
    assert outside * arms == zeros(outside.rows, 3)
    diagonal = incoming()

    def event(mask):
        return Matrix([diagonal[mask].sum(axis=0).tolist()]) / (729 * 32**7)

    _, b, i, j, c, _ = h.s.WORDS.T
    repeat = -rates.row(1) / 4
    assert event(b == i) * space / 2 == repeat * space
    assert event(c == j) * space / 2 == repeat * space
    xor = -event((b == i) & (c == j)) / 2
    bits = repeat.col_join(xor)
    q = rates.row(3)
    gain = q * arms[:, :2] * (bits * arms[:, :2]).inv()
    assert gain * bits * arms == q * arms
    assert 3.82438 < gain[0] < 3.82439 and 5.88046 < gain[1] < 5.88047
    assert (repeat * arms)[1] == 0
    assert 0.00113223 < (xor * arms)[1] < 0.00113224
    assert 0.00665807 < (q * arms)[1] < 0.00665808
    blind = space * (bits * space).nullspace()[0]
    blind /= sum(map(abs, blind))
    assert outside * blind == zeros(outside.rows, 1)
    assert bits * blind == zeros(2, 1)
    assert 0.0049646 < abs((q * blind)[0]) < 0.0049648

    # Symmetric setting M on these periodic mirror-symmetric directions.
    # Before A, the central odd probability equals the live i by periodicity.
    assert event(b == j) * space == event(i == c) * space
    mixed = rates.row(1) + rates.row(2) - 2 * event(b == j)
    unread = 2 * mixed - q
    assert (q * arms)[2] == 0
    assert 0.00135863 < (unread * arms)[2] < 0.00135864

    data = json.loads(h.OUT.read_text())
    _, b, c, _, u, v = h.s.WORDS.T
    left, right = b == u, c == v
    flags = np.stack([(left.astype(int) + right) / 2, left != right])
    for n, key in enumerate(h.arms()):
        pair = data["arms"][key]
        diff = np.subtract(pair["plus"], pair["minus"]) / data["scale"]
        target = np.asarray(bits * arms[:, n], dtype=float).ravel()
        np.testing.assert_allclose(16 * (flags @ diff), target, atol=1.2e-7, rtol=0)


def score(b, u, v):
    return 5 - 4 * (b == u) - 8 * (u == v) + 4 * (b == v)


def effects():
    eye = np.eye(3)
    turn = (
        np.eye(9) + 1j * np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    ) / (1 + 1j)
    unread = np.zeros((81, 81), dtype=complex)
    mixed = np.zeros_like(unread)
    for basis in h.one_visit.bases():
        rays = [np.outer(k, k.conj()) for k in basis.T]
        left = [np.kron(k, eye) for k in rays]
        right = [np.kron(eye, k) for k in rays]
        for b, u, v in product(range(3), repeat=3):
            kernel = left[u] @ turn @ left[b]
            pre = kernel.conj().T @ kernel
            raw = turn.conj().T @ right[v] @ turn
            dephased = sum(c @ raw @ c for c in right)
            value = score(b, u, v)
            assert value + 3 == (0 if u == v else 4 if b == u else 12 if b == v else 8)
            unread += value * np.kron(pre, raw) / 4
            mixed += value * np.kron(pre, dephased) / 4
    return unread, mixed


def reflect(op):
    return op.reshape((3,) * 8).transpose(3, 2, 1, 0, 7, 6, 5, 4).reshape(81, 81)


def test_three_letter_operator_on_all_inputs():
    unread, mixed = effects()

    def swap(a, b):
        ids = np.arange(81).reshape((3,) * 4).swapaxes(a - 1, b - 1)
        return np.eye(81)[ids.ravel()]

    def odd(a, b):
        return (np.eye(81) - swap(a, b)) / 2

    def check(actual, expected):
        np.testing.assert_allclose(actual, expected, atol=2e-14, rtol=0)

    t12 = (np.eye(81) + 1j * swap(1, 2)) / (1 + 1j)
    t34 = (np.eye(81) + 1j * swap(3, 4)) / (1 + 1j)
    check(unread, odd(1, 2) + 2 * t34.conj().T @ odd(2, 4) @ t34)
    check(mixed, odd(1, 2) + odd(2, 3) + odd(2, 4))
    direct = 2 * mixed - unread
    q2 = odd(1, 2) + 2 * t12.conj().T @ odd(2, 3) @ t12
    q3 = odd(3, 4) + 2 * t34.conj().T @ odd(2, 3) @ t34
    check((direct + reflect(direct)) / 2, (q2 + q3) / 2)


def test_orientation_flags_and_binary_control():
    u, m = [(op + 3 * np.eye(81)) / 12 for op in effects()]
    success = (2 * m + np.eye(81) - u) / 3
    fail = np.eye(81) - success
    flags = [(success + reflect(success)) / 2, fail / 2, reflect(fail) / 2]
    labels = e.labels("A")
    values = np.repeat(e.VALUES, e.RANKS)
    x0 = np.exp(-e.BETA * values)
    x0 /= x0.sum()
    f0 = (15 + x0 @ values) / 36
    y0 = np.array([f0, (1 - f0) / 2, (1 - f0) / 2])
    gain = 36 * e.BETA / np.log(2 * f0 / (1 - f0))
    assert abs(f0 - 0.4326529551) < 1e-10
    assert abs(gain - 39.41024) < 1e-5
    # Binary success entropy and mean interior entropy have the same slope sign.
    assert np.log((1 - f0) / f0) / 36 > 0

    def divergence(p, ref):
        mask = p > 0
        return p[mask] @ np.log(p[mask] / ref[mask])

    asymmetric = False
    for origin, name, rho in e.preparations():
        if origin != "A":
            continue
        x = np.stack(
            [(labels.conj().T @ r @ labels).diagonal().real for r in e.triples(rho)]
        )
        y = np.array([np.vdot(op, rho).real for op in flags])
        assert min(x.min(), y.min()) > -1e-14
        assert abs(y.sum() - 1) < 1e-14
        assert abs(36 * y[0] - 15 - (x @ values).mean()) < 1e-13
        if name == "reference":
            np.testing.assert_allclose(x, [x0, x0], atol=1e-14, rtol=0)
            np.testing.assert_allclose(y, y0, atol=1e-14, rtol=0)
        asymmetric |= abs(y[1] - y[2]) > 1e-6
        ds = np.mean([e.entropy(p) for p in x]) - e.entropy(x0)
        de = e.entropy(y) - e.entropy(y0)
        deficit = np.mean([divergence(p, x0) for p in x]) + gain * divergence(y, y0)
        assert abs(ds + gain * de + deficit) < 2e-13
    assert asymmetric
