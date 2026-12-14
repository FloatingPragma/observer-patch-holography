"""Two end histories, the missing contact and the trace at a three-arm junction."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import junction_marker as marker

j = marker.j
OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
INNER = [-10, 19, 8, -16, 0]
SUM = [-11, 26, 14, -20, -4]


def difference():
    """Exact small integer contrast in the stationary one-marker space."""
    unit = np.eye(6)
    u, _ = j.operator(unit)
    x = 445 * unit - (315 + 719j) * u + (-426 + 438j) * (u @ u) + 296 * (u @ u @ u)
    return (x + x.conj().T) / 2


def read():
    chart = j.chart()
    assert chart == json.loads(j.OUT.read_bytes())["chart"]
    sector, order, _ = marker.positions()
    meter = [marker.repeat_effect(b in (1, 3)) for _, b in j.EDGES]
    eye = np.eye(6)

    # Native evolution, including electric waits. Work in holder order.
    def prefix(count):
        return np.column_stack([sector.evolve(count, v)[order] for v in eye[order]])

    prefixes = [prefix(k) for k in range(4)]
    step = [b @ a.conj().T for a, b in zip(prefixes[:-1], prefixes[1:], strict=True)]

    def sample(initial):
        def rate(contact, lag=0):
            a, b = j.EDGES[contact]
            row = marker.PHASE[contact]
            gate = prefixes[row]
            rho = gate @ initial @ gate.conj().T
            if lag:
                # Unread parity immediately before the first appointment.
                idx = np.arange(6)
                idx[a], idx[b] = b, a
                rho = (rho + rho[np.ix_(idx, idx)]) / 2
                for t in range(row, row + 3 * lag):
                    g = step[t % 3]
                    rho = g @ rho @ g.conj().T
            pair = np.zeros((9, 9), complex)
            pair[np.ix_([3, 1], [3, 1])] = rho[np.ix_([a, b], [a, b])]
            pair[0, 0] = 1 - pair.trace()
            return np.vdot(meter[contact], pair).real

        repeat = np.array([rate(k) for k in range(5)])
        bank = np.array([repeat[1], repeat[2], rate(1, 1), rate(2, 1), rate(1, 2)])
        held = 3 - 4 * repeat
        signs = 3 - 4 * bank
        return dict(
            ordinary=marker.pack(repeat),
            walls=marker.pack(bank),
            predicted=marker.pack([INNER @ signs, SUM @ signs]),
            direct=marker.pack([held[0], sum(held)]),
        )

    y = difference()
    return dict(
        chart=chart,
        unit=UNIT,
        junction_sha256=sha256(j.OUT.read_bytes()).hexdigest(),
        coefficients=[INNER, SUM],
        rows={
            k: sample(x)
            for k, x in {
                "plus": (60 * eye + y) / 360,
                "minus": (60 * eye - y) / 360,
                "uniform": eye / 6,
                "moving_291": np.outer(eye[0], eye[0]),
            }.items()
        },
        wall_pressure=None,
        geometric_angles=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
