"""A finite phase kick, a two-turn branch analyser and whole-guide controls."""

import numpy as np
import pytest

from . import mechanical_wall as w, work_translation as t

HALF = np.pi / 2
ROOT = np.sqrt(3)


def close(a, b):
    np.testing.assert_allclose(a, b, atol=2e-13, rtol=0)


def ramp(k, b, delta):
    z = np.zeros(729, complex)
    z[t.wave.IDS] = t.launch(k, b)
    return z * np.exp(1j * delta * (np.arange(6) @ (w.WORDS == 1)))


def analyse(z, K):
    # On all B pairs, phase the right holder and turn, twice.
    for phase in (np.pi - K, np.arccos(-np.sin(K) / np.hypot(1, np.sin(K)))):
        z = w.turn(z * np.exp(1j * phase * np.sum(w.WORDS[1::2] == 1, axis=0)), w.B)
    rates = abs(z[t.wave.IDS]) ** 2
    close(sum(rates), 1)
    return rates.reshape((3, 2))


def scores(z):
    def odd(x):
        return 1 - 2 * w.SAME @ w.terminal(x[:, None])

    initial = odd(z)
    q = [2 * initial[0]]
    for j in range(1, 5):
        a = j - j % 2
        q.append(initial[a] + 2 * odd(w.turn(z, (a,)))[2 * j - 1 - a])
    q = np.array(q + [2 * initial[4]])
    return np.array(
        [3 * sum(q[2:4]), 3 * (q[3] - q[2]), sum(q), q @ np.array([-1, 1] * 3)]
    )


def first(z):
    # Marker population at 290 on fresh stops before and just after the first B.
    return 3 * ((w.WORDS[2] == 1) @ (abs(z) ** 2 - abs(w.turn(z, w.B)) ** 2))


@pytest.mark.parametrize("b", [-1, 1])
def test_matched_and_mixed(b):
    k = b * np.pi / 6
    s = np.sin(k)
    d = np.hypot(1, s)
    transfer = []
    for delta in (-np.pi / 4, 0, np.pi / 4):
        z = ramp(k, b, delta)
        K = k + delta
        r = np.sin(K)
        h = np.hypot(1, r)
        expected = (1 + np.array([1, -1]) * b * (1 + s * r) / (d * h)) / 2
        rates = analyse(z, K)
        close(rates, np.tile(expected / 3, (3, 1)))
        # Only 290 and 481 stay outside the reflected ends on this return.
        after = analyse(w.turn(z, w.B + w.A), K)
        close(after[1], expected / 3)
        close(after[0].sum() + after[2].sum(), 2 / 3)
        transfer.append(first(z))
        close(transfer[-1], b * (s + r) / (2 * d))
        q, m, total, moment = scores(z)
        signs = np.array([1, -1])
        branch_q = 2 * h * (h - signs * np.cos(K))
        close(q, expected @ branch_q)
        close(m, expected @ (branch_q * signs * r / h))
        close(moment, 2 * m / 3)
        close(total, 2 * q / 3 + 4 * (1 - b * np.cos(K) / d) / 6)
    close(transfer[2] - transfer[0], b * np.sqrt(3 / 10))


def test_same_ramp_clean_conversion_or_mixture():
    k = np.pi / 4
    first_input = ramp(k, 1, 0)
    second_input = ramp(-k, -1, 0)
    clean = ramp(k, 1, HALF)
    mixed = ramp(-k, -1, HALF)
    close(abs(np.vdot(clean, second_input)), 1)
    close(abs(np.vdot(ramp(-k, -1, -HALF), first_input)), 1)
    for z, K, expected in [(clean, -k, [0, 1]), (mixed, k, [1 / 3, 2 / 3])]:
        close(analyse(z, K).sum(0), expected)
        close(analyse(w.turn(z, w.B + w.A), K)[1], np.array(expected) / 3)
    for z, q in [(first_input, 3 - ROOT), (second_input, 3 + ROOT), (clean, 3 + ROOT)]:
        close(first(z), 1 / ROOT)
        close(scores(z), [q, q / ROOT, 8 * q / 9, 2 * q / (3 * ROOT)])
    close(first(mixed), 0)
    q = 3 + 1 / ROOT
    close(
        scores(mixed),
        [q, -1 - 1 / ROOT, 2 * q / 3 + 4 * (1 + 1 / ROOT) / 6, -2 * (1 + 1 / ROOT) / 3],
    )


def test_return_phase_ratio():
    for k, expected in [
        (np.pi / 6, (-7 + 1j * np.sqrt(15)) / 8),
        (np.pi / 3, (1 + 3j * np.sqrt(7)) / 8),
    ]:
        values = [t.trial(k * b, b)["measured"] for b in (1, -1)]
        close(values[0]["velocity"], values[1]["velocity"])
        f, g = [complex(*a["step"]) for a in values]
        close(f * g.conjugate(), expected)
