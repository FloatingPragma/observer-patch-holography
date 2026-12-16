"""First detections on D of the signed source. No chart-dependent stop selection."""

from functools import cache
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from ..row_26 import single_stop as solo

OUT = Path(__file__).with_suffix(".json")
ORIGIN = 1542
SENDER = 2  # window starts two sites before the first D tap
RECEIVER = 4
STOCK = np.array(np.unravel_index(np.arange(3**6), (3,) * 6)).T
INPUTS = np.flatnonzero(np.max(STOCK, axis=1) < 2)
WORDS = STOCK[INPUTS]
PILOT = np.flatnonzero(WORDS.sum(axis=1) <= 1)


@cache
def histories(phase, wait=0):
    """Local six-site forward replay, columns for every pre-tag 1,2 word."""
    cols = len(INPUTS)
    effects = np.zeros((4, cols, cols), complex)
    for chosen in (0, 1):
        state = np.zeros((len(STOCK), cols), complex)
        state[INPUTS] = np.eye(cols)
        for age in range(4):
            if age == wait:
                # A local interchange with colour 3, chosen before the run.
                flip = np.arange(3)
                flip[[2, chosen]] = [chosen, 2]
                state = np.take(state.reshape((3,) * 6 + (cols,)), flip, axis=SENDER)
                state = state.reshape(-1, cols)
            for i in range(age % 2, 5, 2):
                q = state.reshape((3,) * 6 + (cols,))
                state = ((q + 1j * q.swapaxes(i, i + 1)) / (1 + 1j)).reshape(-1, cols)
            if age == wait:
                state[STOCK[:, SENDER] == 2] *= phase
            yes = STOCK[:, RECEIVER] == 2
            effects[age] += state[yes].conj().T @ state[yes] / 2
            state[yes] = 0
    return effects


def spectator(packet, blank):
    """Odd rates on independent copies, after the other two first turns."""
    pos = solo.d.TAP
    d = packet[:, pos - 2 : pos + 4]
    left = (d[:, 1] + 1j * d[:, 0]) / (1 + 1j)
    right = (d[:, 4] + 1j * d[:, 5]) / (1 + 1j)
    return [
        float(blank * np.linalg.norm(x - y) ** 2 / 2)
        for x, y in combinations((left, d[:, 3], right), 2)
    ]


def receiver(packet):
    blank = 1 / (1 + np.vdot(packet, packet).real)
    # Trace E and the D exterior. Off-diagonal blank terms vanish by E parity.
    sub = packet[:, solo.d.TAP - 2 : solo.d.TAP + 4]
    cols = sub @ WORDS[PILOT].T
    rho = blank * (cols.T @ cols.conj())
    rho[0, 0] = 1 - rho.trace().real
    return rho, float(blank), spectator(packet, blank)


def launches(shift):
    if shift is None:
        packet, energy = np.zeros((solo.d.SIZE,) * 2), 0.0
    else:
        indices, g = solo.d.source(1 / 80, ((shift, 1),))
        packet = solo.packet(indices, g, 360)
        energy = float(solo.decode(solo.measure(packet), 0.5)[1])
    rho, _, odds = receiver(packet)
    return rho, energy, odds


def clock(early, plus, minus):
    return (plus + minus - early) / (plus + minus + early)


def calibrated(plus, minus, odds):
    c = minus / (plus + minus)
    x = sum(odds) / 4
    return (c - x) / (1 - c - x)


def trial(shift):
    rho, energy, odds = launches(shift)
    records = []
    for delay in (0, 0.25):
        hits = []
        for phase in (1, -1):
            effects = (1 - delay) * histories(phase) + delay * histories(phase, 2)
            p = np.einsum("ijk,kj->i", effects[:, PILOT][:, :, PILOT], rho).real
            hits.append(np.r_[p, 1 - sum(p)].tolist())
        early, plus, minus = hits[0][1], hits[0][3], hits[1][3]
        records.append(
            dict(
                delay=delay,
                first_plus=hits[0],
                first_minus=hits[1],
                inferred=clock(early, plus, minus),
                from_late=calibrated(plus, minus, odds),
            )
        )
    return dict(shift=shift, energy=energy, odd=odds, records=records)


def reciprocal_loads():
    """Reprepare each amplitude and propagate both signs of the prompt tag."""
    idx, g = solo.d.source(1 / 80, ((0, 1),))
    unit = solo.packet(idx, g, 360)
    b = float(np.vdot(unit, unit).real)
    rows = []
    for odds in (0.5, 2):
        load = odds / b
        packet = solo.packet(idx, np.sqrt(load) * g, 360)
        rho, blank, _ = receiver(packet)
        p, r = [
            np.einsum("ijk,kj->i", histories(phase)[:, PILOT][:, :, PILOT], rho).real
            for phase in (1, -1)
        ]
        rows.append(
            dict(
                load=load,
                blank=blank,
                weighted_mean=float(blank * solo.decode(solo.measure(packet), 0.5)[1]),
                early=float(r[1]),
                plus=float(p[3]),
                minus=float(r[3]),
            )
        )
    return rows


def report():
    return dict(
        scope="First colour-3 hit on the signed D guide, four local writes then miss.",
        sender=ORIGIN,
        receiver=ORIGIN + 2,
        sweep=360,
        trials=[trial(k) for k in (None, 0, 6)],
        loads=reciprocal_loads(),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
