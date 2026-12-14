"""A one-contact colour impulse, active work and the conserved response."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import source_transport as t
from ..consensus.volume_response import settings
from ..row_27.port_pulse import ANG

OUT = Path(__file__).with_suffix(".json")
C = (1 - np.cos(ANG)) / 2
# Pull the five initial local means back from the ten single-visit observations.
LOCAL = np.array(
    [
        [2, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        [1, -1, -1, 1, 0, 1, 2, 0, 0, 0],
        [-1, 1, 0, 1, 2, 0, 0, 0, 0, 0],
        [0, 1, 2, 0, 0, 0, 0, 0, 0, 0],
        [0, -1, 1, -1, -1, 1, 0, 1, 2, 0],
    ]
)


def kicks():
    # One address in the common chart. Effective axes of the signed port.
    for axis in settings():
        yield axis, [np.eye(3) + np.expm1(1j * h * ANG) * axis for h in (1, -1)]


def effects(reverse=False):
    """Right endpoint sends. Read on the left across one free turn."""
    turn = np.eye(9) - (1 + 1j) * t.src.o.patch.a.ODD
    if reverse:
        turn = turn.conj().T
    effects = np.zeros((2, 9, 9), dtype=complex)
    for axis, pulses in kicks():
        for k, pulse in enumerate(pulses):
            u = turn @ np.kron(np.eye(3), pulse)
            effects[k] += u.conj().T @ np.kron(axis, np.eye(3)) @ u / 12
    return effects


def kick(rho, j):
    """The two signs are separate trials. Here average them for the work test."""
    indices = np.arange(243).reshape((3,) * 5).swapaxes(0, j).ravel()
    x = rho[np.ix_(indices, indices)]
    # Move the bra colour next to its ket counterpart.
    x = x.reshape(3, 81, 3, 81).transpose(0, 2, 1, 3).reshape(9, -1)
    channel = sum(np.kron(g, g.conj()) for _, pulses in kicks() for g in pulses) / 24
    y = (channel @ x).reshape(3, 3, 81, 81).transpose(0, 2, 1, 3)
    return y.reshape(243, 243)[np.ix_(indices, indices)]


def records(rho, layers, meters):
    """Independent trials at each stop. The unperturbed prefix is shared."""
    rates = []
    for k in range(5):
        pairs = [t.src.o.region(rho, j, 2) for j in ([0, 2] if k % 2 == 0 else [3, 1])]
        rates.append(np.einsum("iab,jba->ij", pairs, meters).real)
        u = layers[k % 2]
        rho = u @ rho @ u.conj().T
    return np.array(rates)


def read():
    chart = t.src.shared_relays.preparation(4)
    inputs, layers = t.src.inputs()
    rows = {}
    meters = np.concatenate([effects(), t.src.repeat_effect(False)[None]])
    for name, rho in {
        **{k: inputs[k] for k in ("reference", "uniform", "second_harmonic")},
        **t.arrivals(),
    }.items():
        idle = records(rho, layers, meters)
        hits = idle[:, :, :2]
        impulse = hits[:, :, 0] - hits[:, :, 1]
        odd = 1 / 3 + 2 * impulse
        q = LOCAL @ odd.ravel()
        assert abs(odd - (3 - 4 * idle[:, :, 2])).max() < 1e-12
        initial = np.vdot(t.src.o.patch.a.ODD, t.src.o.region(rho, 3, 2)).real
        assert abs(2 * initial - q[4]) < 1e-12
        answers = {}
        for j in (4, 0, 1) if name in ("reference", "uniform") else (4,):
            after = records(kick(rho, j), layers, meters[2:])[:, :, 0]
            # Price via repeats, independent of the signed impulse hits.
            dp = 4 * (idle[:, :, 2] - after)
            h = int(j == 4)
            work = np.pi / 2 * dp[h].sum()
            gain = np.pi / 8 * np.sum(t.WINDOW * dp)
            assert abs(work + np.pi * C * impulse[h, 0]) < 1e-12
            answers[str(chart["holders"][j])] = dict(
                repeat=t.pack(after), work=t.pack(work), normalized_gain=t.pack(gain)
            )
        incoming = 2 * (odd[1, 0] - initial)
        prediction = -np.pi * C * impulse[1, 0] + np.pi / 8 * C * incoming
        assert abs(answers["480"]["normalized_gain"] / t.UNIT - prediction) < 1e-10
        rows[name] = dict(
            hits=t.pack(hits),
            local=t.pack(q),
            before=t.pack(initial),
            incoming=t.pack(incoming),
            predicted_gain=t.pack(prediction),
            repeat=t.pack(idle[:, :, 2]),
            pulses=answers,
        )
    return dict(
        chart=chart,
        transport_sha256=sha256(t.OUT.read_bytes()).hexdigest(),
        unit=t.UNIT,
        cases=rows,
        proper_stress=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
