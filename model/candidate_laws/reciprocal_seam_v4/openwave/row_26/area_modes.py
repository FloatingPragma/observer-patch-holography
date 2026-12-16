"""A common fixed-volume area detector on four real signed pulse modes."""

import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq

from . import signed_marks as sign

OUT = Path(__file__).with_suffix(".json")
N = 960
ARMS = ((1 / 80, -1 / 32), (1 / 80, 0), (1 / 80, 1 / 32), (1 / 160, 0))
RADII = (1 / 4, 3 / 8, 1 / 2)


def launch_menu():
    arms = [sign.shape(width, N, shift) for width, shift in ARMS]
    stops = np.arange(arms[0][0][0] - 1, arms[2][0][-1] + 2)
    rows = np.zeros((len(arms), len(stops)))
    for row, (indices, packet) in zip(rows, arms, strict=True):
        row[indices - stops[0]] = packet
    return stops, rows


def measure(stops, packet):
    """Unit-strength pair readings. Return squared norm and three pulse moments."""
    blank, means = sign.launch(stops, packet, stops, sign.blank())
    p = sign.probabilities(blank, means)["agree"]
    weight = 2 * N * (2 * p - 1) / blank**2
    clock = sign.ORIGIN + stops / N
    return np.array([1 / blank - 1, weight.sum(), weight @ clock, weight @ clock**2])


def forms():
    stops, rows = launch_menu()
    out = np.zeros((4, len(rows), len(rows)))
    for i, a in enumerate(rows):
        out[:, i, i] = measure(stops, a)
        for j, b in enumerate(rows[:i]):
            out[:, i, j] = out[:, j, i] = (
                measure(stops, a + b) - measure(stops, a - b)
            ) / 4
    return out


def entropy(observed, radius):
    _, m, e, h = observed
    return (2 * pi / radius) * (e - sqrt(1 - radius**2) * (m / 4 + h))


def cost(levels, p, eta):
    excess = np.maximum(np.asarray(levels) / (4 * pi * eta) - p, 0.0)
    return float(excess @ excess)


def floor(levels, p, inverse_pairs):
    """Equal angular weights. Zero inverse count is the limiting envelope."""
    budget = 2 * (1 - inverse_pairs) * p * (1 - p)
    upper = max(levels) / (4 * pi * p)
    return brentq(lambda eta: cost(levels, p, eta) - budget, upper / 1000, upper)


def effect(levels, p, eta, pairs):
    """Feasible effect on blank, one-packet and matching double-packet axes."""
    delta = np.asarray(levels) / (4 * pi * eta) - p
    single = np.maximum(-delta, 0.0)
    v = np.maximum(delta, 0.0) / sqrt(2 * (1 - 1 / pairs))
    if v @ v > p * (1 - p) + 1e-12:
        raise ValueError("blank variance exhausted")
    column = np.r_[p, np.zeros_like(v), v]
    ans = np.outer(column, column) / p
    ans[1 : len(v) + 1, 1 : len(v) + 1] = np.diag(single)
    return ans


def report():
    obs = forms()
    rows = []
    for radius in RADII:
        p = radius**2
        w = entropy(obs, radius)
        levels = eigh(w, obs[0], eigvals_only=True)
        bound = p + sqrt(2 * p * (1 - p))
        # Conditional capacity test only. K increases the capacity and the budget.
        k = 2
        while cost(levels, p, k * log(2) / (4 * pi)) > 2 * (1 - 1 / k) * p * (1 - p):
            k += 1
        rows.append(
            dict(
                radius=radius,
                entropy_per_unit_packet=levels.tolist(),
                eta_individual_original=max(w.diagonal() / obs[0].diagonal())
                / (4 * pi * bound),
                eta_individual_arbitrary=max(levels) / (4 * pi * bound),
                eta_joint_infinite=floor(levels, p, 0),
                eta_joint_two=floor(levels, p, 1 / 2),
                cost_eta40=cost(levels, p, 40),
                limiting_budget=2 * p * (1 - p),
                conditional_min_pairs_for_one_bit_each=k,
            )
        )
    return dict(
        scope="Finite sign quadrature. Necessary scales for one bounded area reading per rim, no inferred area or coupling.",
        N=N,
        width_shift=ARMS,
        packet_gram=obs[0].tolist(),
        energy=obs[2].diagonal().tolist(),
        rims=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
