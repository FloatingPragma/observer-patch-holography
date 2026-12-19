"""Direct conditional matrix forecasts on recorded appointments, with no hand outcomes."""

import numpy as np

from ...chime import ports, sphere
from ...unison_loom import connection
from ...unison_spindle.law import STEP
from ...unison_weave.law import PLUS, TEST, setup
from ..law import trigger
from . import meter_check


def _kicks(current, total, modes, gain):
    """Seven impulse vectors. An odd pair moves one discrepancy on a nonzero gain."""
    vacancy = np.where(total == 1, current, 0)
    double = np.where(total == 3, current, 0)
    longitudinal, vacancy_grad, double_grad = (
        np.stack([current, vacancy, double]) @ modes @ modes.T
    )
    return (
        current + (gain - 1) * longitudinal,
        current - longitudinal,
        current - vacancy_grad,
        current - double_grad,
        current - vacancy,
        current - double,
        current,
    )


def _contacts(ends, lab, words, pulse, links, hands):
    """Advance every home hand in parallel over the next mutually ready pairs."""
    low, high = ends.T
    left = (lab[low] == high[:, None]).argmax(axis=1)
    right = (lab[high] == low[:, None]).argmax(axis=1)
    if not (
        np.array_equal(lab[low, left], high) and np.array_equal(lab[high, right], low)
    ):
        raise ValueError("missing partner")
    a, b, x, y = (words[low, left] // m % 3 for m in (27, 9, 3, 1))
    if not np.array_equal(words[high, right], 27 * b + 9 * a + 3 * y + x):
        raise ValueError("disagreeing endpoints")
    swap = ((a + b) % 2 == 1) & (a != x)
    cursor = np.zeros(len(lab), int)
    pending = len(low)
    while pending:
        edges = np.flatnonzero((cursor[low] == left) & (cursor[high] == right))
        if not len(edges):
            raise ValueError("cyclic appointment order")
        i, j = low[edges], high[edges]
        forward = pulse[edges] @ hands[:, i]
        reverse = connection.adj(pulse[edges]) @ hands[:, j]
        move = swap[edges]
        # A swap after cancellation still carries a now neutral hand.
        if move.any():
            link = links[:, edges[move]]
            forward[:, move], reverse[:, move] = (
                connection.adj(link) @ reverse[:, move],
                link @ forward[:, move],
            )
        hands[:, i], hands[:, j] = forward, reverse
        cursor[i] += 1
        cursor[j] += 1
        pending -= len(edges)
    if np.any(cursor != 3):
        raise ValueError("incomplete write")
    return x - a, a + b


def predictions(info, tape, rows):
    """Fit one gain at seal. Return all release probabilities on fixed measured paths."""
    if "seed" in info:
        raise ValueError("expected a receiver delivery")
    rows = list(rows)
    a, b, _ = meter_check.stats(info, tape, rows)
    norm = float(a.sum())
    if not norm > 0:
        raise ValueError("unidentified response")
    gain, se = float(b.sum() / norm), float(np.sqrt(3 / norm))
    mesh = connection.Mesh(info)
    axes = setup(info)[-1]
    _, modes = meter_check._modes(tuple(map(tuple, info["faces"])))
    n = len(info["faces"])
    codes = sphere._codes(info).reshape(n, info["passes"], 3).astype(int)
    theta = (tape["lo"] - tape["hi"]) * (np.sqrt(connection.S) / 2)
    hands = np.tile(PLUS[None, None, :, None], (7, n, 1, 1))
    result = [None] * len(rows)
    last = max((r["t"] for r in rows), default=0)
    if last > info["passes"]:
        raise ValueError("missing release label")
    for t in range(last):
        c = np.expm1(1j * theta[t, :, None, None])
        pulse = np.eye(5) + c * ports.P[axes] + c.conj() * ports.Q[axes]
        if t == 0:
            links = np.repeat(pulse[None], 7, axis=0)
            electric = np.zeros_like(links)
        words = codes[:, t]
        hands = STEP @ hands
        current, total = _contacts(
            mesh.ends, tape["lab"][t], words, pulse, links, hands
        )
        ask = trigger(words)
        for k, row in enumerate(rows):
            if row["t"] != t + 1:
                continue
            j, q = row["j"], row["q"]
            if not ask[j] or q not in (-1, 1):
                raise ValueError("invalid release")
            values = abs(TEST[j % 2].conj() @ hands[:, j, :, 0].T) ** 2
            if not np.all((values >= 0) & (values <= 1)):
                raise ArithmeticError("invalid forecast")
            # A vacancy detector loses double moves and conversely.
            other = 3 if q == -1 else 2
            result[k] = dict(
                p=float(values[0]),
                none=float(values[1]),
                other=float(values[other]),
                full=float(values[other + 2]),
                nominal=float(values[6]),
            )
        # Re-preparation is independent of which answer the receiver obtained.
        hands[:, ask, :, 0] = PLUS
        if t + 1 < last:
            for k, kick in enumerate(_kicks(current, total, modes, gain)):
                links[k], electric[k] = mesh.step(links[k], electric[k], kick)
    if any(p is None for p in result):
        raise ValueError("unread release")
    return gain, se, result
