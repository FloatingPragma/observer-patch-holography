"""Carry a hand or an ordered word with one occupied packet."""

import numpy as np

from ..duet_cycle.memory import Cycle
from ..duet_paid.meter import distances
from ..duet_paid.release import layout, seal

MODES = ("bare", "hand", "answer", "price")


def opening(payment, shell):
    sim = Cycle(np.ones(20, int))
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2.fill(6)
    if shell:
        for i, d in distances(0).items():
            if d == shell:
                sim.reserve2[i] += 19
    sim.reserve2[0] += payment
    sim.energy2 = sim.total()
    seal(sim)
    sim.debit(payment, 0)
    seal(sim)
    return sim


def alphabet(sim, mode):
    """Rows are isometries from one empty letter to the possible replies."""
    rows = np.zeros((20, {"answer": 2, "price": 4}[mode]), complex)
    for i, row in enumerate(rows):
        prices, _ = sim.readiness_prices(i, sim.store_levels(i))
        _, (ready, wait) = sim.readiness_amplitudes(prices)
        offset = 2 if mode == "price" and prices[4][0] > 6 else 0
        row[offset : offset + 2] = ready[4], wait[4]
    return rows


def exchange(x, v, letters=None, turn=None):
    """Reverse contact slots and update the memory only on stays."""
    y = 2 * v[:, :, None] * (v[:, :, None] * x).sum(axis=1, keepdims=True) - x
    y[:, :3] = y[:, :3].reshape(60, -1)[layout()[1]]
    y[:, 4] *= -1
    if turn is not None:
        y[:, 3:] = y[:, 3:] @ turn
    if letters is None:
        return y
    # Appending letter j to word k gives 1 + width*k + j. Zero is empty.
    width = letters.shape[1]
    result = np.zeros((20, 5, 1 + width * y.shape[2]), complex)
    result[:, :3, : y.shape[2]] = y[:, :3]
    for j in range(width):
        result[:, 3:, 1 + j :: width] = y[:, 3:] * letters[:, None, j, None]
    return result


def release(sim, mode, stop):
    if mode not in MODES or not 1 <= stop <= 7:
        raise ValueError("Check instrument and stop")
    v = sim.directions()
    x = np.zeros((20, 5, 2 if mode == "hand" else 1), complex)
    x[0, :2, 0] = np.array([1, -1]) / np.sqrt(2)
    letters = alphabet(sim, mode) if mode in ("answer", "price") else None
    turn = None
    if mode == "hand":
        angle = 2 * np.arcsin(v[:, 4])
        c, s = np.cos(angle), np.sin(angle)
        turn = np.stack((c, s, -s, c), axis=1).reshape(20, 2, 2)
    for _ in range(stop):
        x = exchange(x, v, letters, turn)
    if mode == "hand":
        x = x @ (np.array([[1, 1], [1, -1]]) / np.sqrt(2))
    prob = (abs(x) ** 2).sum(axis=1)
    if not abs(prob.sum() - 1) < 1e-13:
        raise ValueError("Lost probability")
    return prob / prob.sum()
