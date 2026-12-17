"""The booked detector on a delivered stock that is held against a four-stock reference."""

import json
from itertools import permutations

import numpy as np
from scipy.linalg import block_diag

from .archive import TABLES, table
from .cell import chart_operators, oriented_cell_frames, port_pulses, probe_blades
from .electric import CHARGE_THIRDS

__all__ = [
    "detect",
    "held_pointers",
    "operator_state_tables",
    "parent",
    "probe_blades",
    "strengths",
]

CHART = 30
LABELS = (1, 2, 3, 4, 5)
Q = np.array([CHARGE_THIRDS[i] for i in LABELS])


def reference(i):
    """Four held stocks, outward links along the chain starting at the launch."""
    tail = tuple(j for j in LABELS if j != i)
    flux = tuple(int(v) for v in np.cumsum([CHARGE_THIRDS[j] for j in (i,) + tail])[:-1])
    return tail, flux


def reference_prices():
    """Electric price of the held chain for each label, in units of 1/108 per count."""
    return np.array([int(np.dot(f, f)) for _, f in map(reference, LABELS)])


def operator_state_tables():
    """The 120 signed charts and the 157 trials: idle, 24 single pulses, 132 ordered pairs."""
    frames = [np.array(frame.evalf(), dtype=float).T for frame in oriented_cell_frames()]
    frames = [frame / np.linalg.norm(frame, axis=1)[:, None] for frame in frames]
    rotations = json.loads((TABLES / "atomic-rechart.json").read_bytes())[
        "port_maps_and_native_word_witnesses"
    ]
    charts = [block_diag(*blocks) for blocks in chart_operators(frames, rotations)]
    pulses = {key: block_diag(*blocks) for key, blocks in port_pulses(frames).items()}
    menu = [[]] + [[(p, s)] for p in range(12) for s in (1, -1)]
    menu += [[(a, 1), (b, 1)] for a, b in permutations(range(12), 2)]
    trials = []
    for word in menu:
        unitary = np.eye(5, dtype=complex)
        for step in word:
            unitary = pulses[step] @ unitary
        trials.append(unitary)
    return charts, np.array(trials)


def held_pointers(unitaries, blades):
    """Probability of plus with each charge transfer kept in its own outcome of the return link."""
    residual = Q[:, None] - Q[None, :]
    plus = np.full((len(unitaries), len(blades)), 0.5)
    for flux in np.unique(residual):
        part = np.where(residual == flux, unitaries, 0)
        identity_overlap = np.trace(part, axis1=1, axis2=2) / 5
        blade_overlap = -1j * np.einsum("bij,tij->tb", blades.conj(), part) / 5
        plus += (identity_overlap[:, None].conj() * blade_overlap).real
    return plus


def parent():
    """The production kernel traces the residual link on the last two blades."""
    probabilities = table()["code"].copy()
    probabilities[:, :, 22:, :] = 0.5
    return probabilities


def strengths(plus):
    """Rank and weakest direction of the signed differences, counting every launch."""
    m = plus[1:25:2] - plus[2:25:2]
    arms = [m[:, :, a] for a in (0, 1)]
    spectra = [np.linalg.svd(a, compute_uv=False) for a in [*arms, np.hstack(arms)]]
    return dict(
        rank=[int(np.sum(s > 1e-10)) for s in spectra],
        joint_min=float(spectra[-1][-1]),
    )


def detect(turn, delivery, blades):
    """P(arrive, accept, plus), keeping the outward and return link together."""
    # For launch i and final k, the held reference still names i. Arrival
    # writes -q_i. Returning k writes q_k. Only zero net write overlaps idle.
    m = turn * delivery * (Q[:, None] == Q[None, :])
    idle = np.trace(m, axis1=-2, axis2=-1) / 5
    probe = -1j * np.einsum("bij,...tji->...tb", blades, m) / 5
    p = float(np.mean(abs(delivery) ** 2))
    plus = p / 2 + (idle.conj()[..., None] * probe).real
    if plus.min() < -1e-12 or plus.max() > p + 1e-12:
        raise ArithmeticError("Invalid joint probability")
    return plus
