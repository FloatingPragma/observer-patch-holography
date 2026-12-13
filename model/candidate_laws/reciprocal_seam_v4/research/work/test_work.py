"""Independent structural, payment and observer checks."""

from fractions import Fraction
from itertools import product
import json

import numpy as np
import pytest

from ...runner import check
from .receiver import EIGHT, UNIT, offer, playback, standard, strict_flight
from .rule import exchange, repair
from .study import RECEIPT, launch, relay, run, thresholds

Q = (0, 1, 1, 1, 0, -3, -3)


def test_all_primary_inputs_and_coherent_orthogonality():
    # Pairwise disjoint output supports imply orthogonality on these
    # basis columns. The collar orientation is essential to this check.
    seen = set()
    for left, right, f, b in product(range(7), range(7), range(-6, 7), range(19)):
        column = repair(left, right, f, b)
        strict = {left, right} == {0, 6}
        cost = (f + (-3 if left == 0 else 3)) ** 2 - f * f if strict else 0
        assert len(column) == (4 if strict and cost <= b else 1)
        assert sum(Fraction(x.term.amplitude) ** 2 for x in column) == 1
        for x in column:
            t = x.term
            assert x.admitted == (cost <= b)
            assert t.flux + Q[left] == f + Q[t.left]
            assert -t.flux + Q[right] == -f + Q[t.right]
            assert x.reserve >= 0 and x.reserve + t.flux**2 == b + f * f
            key = (t.left, t.right, t.flux, t.collar, x.reserve)
            assert key not in seen
            seen.add(key)
            if not x.admitted:
                assert key == (left, right, f, None, b)


def test_swaps_both_orientations_and_true_funding_boundaries():
    for left, right, f, b in product(range(6), range(6), range(-6, 7), range(19)):
        x = exchange(left, right, f, b)
        y = exchange(right, left, -f, b)
        t = x.term
        assert (t.left, t.right, t.flux, x.reserve) == (
            y.term.right,
            y.term.left,
            -y.term.flux,
            y.reserve,
        )
        assert x.admitted == ((f + Q[right] - Q[left]) ** 2 <= f * f + b)
        assert x.reserve >= 0 and x.reserve + t.flux**2 == b + f * f
        inverse = exchange(t.left, t.right, t.flux, x.reserve)
        assert (
            inverse.term.left,
            inverse.term.right,
            inverse.term.flux,
            inverse.reserve,
        ) == (left, right, f, b)
    for op in (repair, exchange):
        with pytest.raises(ValueError):
            op(1, 0, 0, -1)
        with pytest.raises(TypeError):
            op(1, 0, 0.4, 0)
    with pytest.raises(ValueError):
        exchange(6, 0, 0, 9)
    assert [x["first_reserve"] for x in thresholds().values()] == [9, 0, 1, 0, 8]


def test_whole_path_and_order_independent_sign():
    p, v = launch()
    assert len(p.words) == 6
    assert set(p.reserve) == {0, 9, 18}
    sign = p.occupied_swap()
    assert np.array_equal(sign @ v, -v)
    for i, w in enumerate(p.words):
        assert p.fields[i] == (-Q[w[1]], -Q[w[1]] - Q[w[2]])
        assert p.reserve[i] == {0: 18, 1: 0, 2: 9}[w.index(5)]
    # A and B do not commute. Both commute with the paid sign.
    a, b = p.swaps
    assert not np.array_equal(a @ b, b @ a)
    for k, s in enumerate((a, b)):
        assert np.array_equal(sign @ s, s @ sign)
        ref = np.exp(-1j / 6) * ((1 - 1j) * np.eye(6) + (1 + 1j) * s) / 2
        np.testing.assert_allclose(p.gate(k), ref, atol=1e-14, rtol=0)
    # All clock steps including the waits contribute their common phase.
    free = p.gate(1) @ p.gate(0)
    for n, home, adjacent in [(1, 1 / 4, 1 / 2), (2, 7 / 16, 3 / 8)]:
        u = np.linalg.matrix_power(free, n) @ v
        assert np.isclose(np.linalg.norm(u[[w[0] == 5 for w in p.words]]) ** 2, home)
        assert np.isclose(
            np.linalg.norm(u[[w[2] != 0 for w in p.words]]) ** 2, adjacent
        )


def test_receiver_and_direct_return():
    for mode, expected in (("intact", 1 / 8), ("copy", 1 / 8), ("withdraw", 0)):
        result = strict_flight(mode)
        assert result["paid_return"] == expected
        assert sum(x["probability"] for x in result["terminal"]) == 1
        for x in result["terminal"]:
            assert (
                sum(j * j for j in x["field_A_B"]) + x["reserve_16"] + x["exported"]
                == 9
            )
    # Independent interference control. End with lower at 16 and
    # upper at 0 by interfering an untouched arm with a return through B.
    for mode, prob in (("intact", 1 / 8), ("copy", 3 / 8)):
        rec = strict_flight(mode)["terminal"]
        assert (
            next(x["probability"] for x in rec if x["stock_0_12_16"] == [4, 0, 5])
            == prob
        )
    assert relay()["colour_at_12"] == 1 / 4 and relay(True)["colour_at_12"] == 0
    for b in range(19):
        left, rec = offer(b, (UNIT,) * 19)
        assert left == 0
        assert rec == [(1, 4, 1)] * b + [UNIT] * (19 - b)
    assert offer(9, (EIGHT, UNIT, UNIT)) == (0, [(1, 5, 3), (1, 4, 1), UNIT])
    assert standard() == dict(adjacent_pairs=18, failed=[], displaced_eight=[8, 9])


def test_inverse_fringe_and_ambiguity():
    for loads, residual in (((), 9), ((EIGHT,), 1), ((EIGHT, UNIT, UNIT), 0)):
        for scale in (0, 0.5, 1, 1 + 24 * np.pi):
            r = playback(loads, 12, np.arange(19) * scale)
            z = np.exp(1j * (1 - scale) * residual / 9)
            assert np.isclose(complex(r["real"], r["imag"]), z, atol=1e-11, rtol=0)
            assert r["earned_arm_final_reserve"] == residual


def test_replay():
    check(run(), json.loads(RECEIPT.read_text()))


def test_trigger_return_and_temporary_switch_cost():
    # Include the three charged point launches of the old switch test
    # in different sharp energy sectors, with coherent inputs allowed.
    from scipy.linalg import block_diag, expm
    from .rule import Orbit

    paths = [Orbit((5, 1, 1), (-1, -2), b) for b in (0, 8, 9)]
    w = block_diag(*(np.eye(len(p.words)) * p.total / 18 for p in paths))
    u = [block_diag(*(p.gate(k) for p in paths)) for k in (0, 1)]
    n = len(w)
    i = np.eye(n)
    z = np.zeros_like(i)
    # The custodian's degenerate two-position switch carries the next
    # enrolled visit. Two applications return it exactly on either setting.
    v = np.block([[z, u[1]], [u[0], z]])
    price = block_diag(w, w)
    np.testing.assert_allclose(v.conj().T @ v, np.eye(2 * n), atol=1e-13)
    np.testing.assert_allclose(price @ v, v @ price, atol=1e-13)
    np.testing.assert_allclose(v @ v, block_diag(u[1] @ u[0], u[0] @ u[1]), atol=1e-13)
    assert np.linalg.norm(u[0] @ u[1] - u[1] @ u[0]) > 1
    # A driven realization borrows during the contact and returns the
    # same amount at switch-off, as an operator identity.
    for k in (0, 1):
        s = block_diag(*(p.swaps[k] for p in paths))
        draw = 6 * (np.pi / 4) * (i - s)
        contact = expm(-1j * (w + draw) / 6)
        np.testing.assert_allclose(contact, u[k], atol=1e-13)
        np.testing.assert_allclose(contact.conj().T @ draw @ contact, draw, atol=1e-13)
        assert np.isclose(np.linalg.eigvalsh(draw)[-1], 3 * np.pi)
    # Different switch energies would cost work.
    d = block_diag(w, w + i)
    assert np.linalg.norm(d @ v - v @ d) > 1
