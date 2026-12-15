"""Independent simultaneous and consecutive price records on nine colours."""

from fractions import Fraction as F
import json

import numpy as np
import sympy as s

from . import price_noise as p


def test_two_separate_four_basis_averages():
    j = np.arange(3)
    rays = list(np.eye(3))
    rays.extend(
        np.exp(2j * np.pi * (a * j * j + b * j) / 3) / np.sqrt(3) for a in j for b in j
    )
    eq = sum(np.outer(np.kron(q, q), np.kron(q, q).conj()) for q in rays) / 4
    swap = np.eye(9).reshape(3, 3, 3, 3).swapaxes(0, 1).reshape(9, 9)
    assert np.max(np.abs(eq - (np.eye(9) + swap) / 4)) < 1e-14
    # Sharing one basis across both links is a different event even with
    # the same marginal settings. Use |0000> as a detector control.
    e = np.array(
        [sum(abs(q[0]) ** 4 for q in rays[i : i + 3]) for i in range(0, 12, 3)]
    )
    assert abs(e.mean() ** 2 - 1 / 4) < 1e-14
    assert abs((e**2).mean() - 1 / 3) < 1e-14


def test_switch_and_single_triple_word_as_operators():
    columns, words, *_ = p.n.basis()
    gram = columns.T @ columns
    unit = p.n.EYE
    for e, f in p.SWITCHES:
        a, b = map(p.n.swap, (e, f))
        # Both ordered possibilities, times eight for three projectors.
        hit = (unit - a) @ (unit + b) @ (unit - a) + (unit + a) @ (unit - b) @ (
            unit + a
        )
        assert np.array_equal(hit, 2 * p.changed(e, f))
        assert np.array_equal(hit @ a, a @ hit)
        assert np.array_equal(hit @ b, b @ hit)
        i, j, k = [words[:, p.n.LABELS.index(x)] for x in sorted(set(e + f))]
        score = (i == j).astype(int) + (j == k) + (i == k) - 5 * ((i == j) & (j == k))
        assert np.array_equal(gram @ hit, 8 * columns.T @ (score[:, None] * columns))


def test_replay_on_orthonormal_word_columns():
    columns, words, *_ = p.n.basis()
    frame = np.linalg.qr(columns)[0]
    unit = np.eye(42)
    power = 3 ** np.arange(8, -1, -1)

    def odd(edge):
        i, j = map(p.n.LABELS.index, edge)
        swapped = words.copy()
        swapped[:, [i, j]] = words[:, [j, i]]
        rows = np.searchsorted(words @ power, swapped @ power)
        return (unit - frame.T @ frame[rows]) / 2

    contacts = ("DG", "GH", "GI", "BC", "CD", "BF", "DE", "AB")
    signs = {e: odd(e) for e in contacts}
    turns = {e: unit - (1 + 1j) * z for e, z in signs.items()}
    sweep = np.linalg.multi_dot([turns[e] for e in reversed(contacts)])
    joint, switch = p.matrices()
    for k in range(4):
        v = np.linalg.matrix_power(sweep, k + 1)
        x = (v + v.conj().T) / 2
        direction = (x - unit * np.trace(x) / 42) / 42
        for idx, (e, f) in enumerate(p.SWITCHES):
            # The switch at the end of the first of these two visits.
            j = contacts.index(e)
            survey = direction
            for edge in contacts[: j + 1]:
                survey = turns[edge] @ survey @ turns[edge].conj().T
            a, b = signs[e], signs[f]
            up = np.trace(survey @ (unit - a) @ b @ (unit - a))
            down = np.trace(survey @ a @ (unit - b) @ a)
            assert abs(up - down) < 2e-14
            assert abs(up + down - float(switch[idx, k])) < 2e-14
        for edge in contacts[:2]:
            direction = turns[edge] @ direction @ turns[edge].conj().T
        for idx in range(3):
            e, f = contacts[2 + 2 * idx : 4 + 2 * idx]
            price = signs[e] + signs[f]
            assert abs(np.trace(price @ direction)) < 2e-14
            assert (
                abs(np.trace(price @ price @ direction) - 8 * float(joint[idx, k]))
                < 2e-14
            )
            u = turns[e] @ turns[f]
            direction = u @ direction @ u.conj().T


def test_resolution_and_countercontrol():
    data = p.report()
    assert json.loads(p.OUT.read_text()) == json.loads(json.dumps(data, default=str))
    joint, switch = p.matrices()
    assert joint[:, :3].rank() == 3
    assert switch[:, :3].rank() == 3
    assert max(p.gain(joint[:, :3].inv())) < 662
    held = switch[:, :3] * joint[:, :3].inv()
    assert all(a < b for a, b in zip(p.gain(held), [2.25, 7.25, 13.6], strict=True))
    blind = s.Matrix(data["blind_drive"])
    assert sum(map(abs, blind)) == F(1, 16)
    assert not any(joint * blind)
    assert all(abs(x) > F(6, 100000) for x in switch * blind)
    assert min(map(abs, joint[:, 0] / 4)) > F(6, 10000)
    assert min(map(abs, switch[:, 0] / 4)) > F(14, 10000)


def test_expectation_from_two_active_bits_for_arbitrary_triples():
    unit = np.eye(27)

    def swap(i, j):
        return unit.reshape(3, 3, 3, 27).swapaxes(i, j).reshape(27, 27)

    a, b, c = swap(0, 1), swap(1, 2), swap(0, 2)
    sym = (unit + a + b + c + a @ b + b @ a) / 6
    alt = (unit - a - b - c + a @ b + b @ a) / 6
    target = np.log(10) * sym + np.log(8) * (unit - sym - alt)
    actual = np.zeros((2, 27, 27))
    for u in range(2):
        for v in range(2):
            first = (unit + (-1) ** u * a) / 2
            second = (unit + (-1) ** v * b) / 2
            actual += np.asarray(p.scores(u, v))[:, None, None] * (
                first @ second @ first
            )
    assert np.max(abs(actual[0] - (np.log(27) * unit - target))) < 2e-14
    assert np.max(abs(actual[1] - target)) < 2e-14
    assert abs(p.scores(1, 1)[0] - p.scores(1, 0)[0] - np.log(16)) < 1e-14
    # 000,001 give the same first bit but different colour terms.
    assert a[0, 0] == a[1, 1] == 1 and target[0, 0] != target[1, 1]
    # Additional shared-site reading after the first bit.
    x = unit[[1, 3, 9]].sum(0) / np.sqrt(3)
    assert np.array_equal(a @ x, x) and np.array_equal(b @ x, x)
    label = np.arange(27) // 3 % 3
    dephased = np.outer(x, x) * (label[:, None] == label[None, :])
    assert abs(np.trace(dephased @ (unit - b) / 2) - 1 / 3) < 1e-14
