"""A one-site sender, local phase references and an uninterrupted return test."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import dispersion_survey as d
from ..row_26 import mechanical_wall as wall

OUT = Path(__file__).with_suffix(".json")
PHASES = (1, 1j)
SIGNS = (1, -1)
SENDER = 2


def near():
    """Sender first, receiver second. Rows are three retained initial colours."""
    swap = np.eye(9)[np.arange(9).reshape(3, 3).T.ravel()]
    turn = (np.eye(9) + 1j * swap) / (1 + 1j)
    one, two, _ = np.eye(3)
    both = []
    for initial in np.eye(3):
        rows = []
        for launch in SIGNS:
            z = (turn @ np.kron(one + launch * two, initial)).reshape(3, 3)
            rows.append(
                [
                    [
                        [
                            float(
                                np.linalg.norm(
                                    (one + sign * phase * two).conj() @ block
                                )
                                ** 2
                                / 12
                            )
                            for sign in SIGNS
                        ]
                        for phase in PHASES
                    ]
                    for block in (z, z.T)
                ]
            )
        both.append(rows)
    return np.array(both)


def amplitude(rows, weight):
    """First axis launch ±, last two axes X/Y and detector ±."""
    q = (rows[0] - rows[1]) @ np.array(SIGNS) / (2 * weight)
    return q[..., 0] + 1j * q[..., 1]


def held():
    """Fresh launch at 290. Keep the environment columns separate after reset."""
    ids = 3 ** np.arange(5, -1, -1)
    empty = np.flatnonzero(wall.WORDS[SENDER] == 0)
    outputs = []
    for sign in SIGNS:
        z = np.zeros((729, 243), complex)
        z[empty, np.arange(243)] = 1
        z[empty + ids[SENDER], np.arange(243)] = sign
        stops = []
        for layer in (wall.A, wall.B, wall.A):
            z = wall.turn(z, layer)
            stops.append(z[np.r_[0, ids]])
        outputs.append(stops)
    return np.array(outputs)


def terminal(columns, source):
    # The named sources have uniform diagonals and no coherence between
    # different marker counts. Tracing out 290 keeps the other five positions.
    keep = np.arange(6) != SENDER
    changes = source[np.ix_(keep, keep)]
    altered = 3 ** np.arange(4, -1, -1)
    rows = []
    for phase in PHASES:
        pair = []
        for sign in SIGNS:
            x = columns[:, :, 0:1, :] + sign * phase.conjugate() * columns[:, :, 1:, :]
            h = x[..., altered]
            weight = (np.abs(x) ** 2).sum(-1) / 243 + d.T * (
                (h @ changes) * h.conj()
            ).sum(-1).real
            pair.append(weight / 4)
        rows.append(np.stack(pair, axis=-1))
    return np.stack(rows, axis=-2)


def bands(alpha, beta):
    # Synthesize the cell on fresh copies from its measured one-turn amplitudes.
    b = np.array([[alpha, beta], [beta, alpha]])
    out = []
    for k in (*d.PITCH, np.pi / 4):
        a = np.array(
            [[alpha, -beta * np.exp(-1j * k)], [-beta * np.exp(1j * k), alpha]]
        )
        u = 1j * a @ b
        _, v = np.linalg.eigh((u.conj().T - u) / (2j))
        out.append(
            dict(
                k=k,
                signed_currents=(abs((u @ v)[0]) ** 2 - abs((b @ v)[0]) ** 2).tolist(),
            )
        )
    return out


def direct(source):
    """The unconditional receiver at 288 has only 0,1,2 in its past at count two."""
    a = np.eye(9) / 9
    a[np.ix_([3, 1], [3, 1])] += d.T * source[:2, :2]
    words = np.arange(27).reshape(3, 3, 3)
    u = np.eye(27)
    for j in [1, 0]:
        u = (u + 1j * u[words.swapaxes(j, j + 1).ravel()]) / (1 + 1j)
    one, two, _ = np.eye(3)
    rows = []
    for sign in SIGNS:
        z = u @ np.kron(a, d.ket(one + sign * two) / 2) @ u.conj().T
        out = np.trace(z.reshape(3, 9, 3, 9), axis1=1, axis2=3)
        rows.append(
            [
                [
                    np.vdot(x, out @ x).real / 2
                    for x in [one + phase * two, one - phase * two]
                ]
                for phase in PHASES
            ]
        )
    return np.array(rows)


def read():
    survey = json.loads(d.OUT.read_bytes())
    near_rows = near()
    alpha, beta = amplitude(near_rows[0], 1 / 3)
    reports = held()
    row = None
    offsets = {}
    arrivals = {}
    for name, rho in d.s.launches():
        source = rho - d.s.EYE / 6
        arrivals[name] = direct(source).tolist()
        raw = terminal(reports, source)
        if row is None:
            row = raw
        offset = raw[0, :, :, 0, 0] - row[0, :, :, 0, 0]
        np.testing.assert_allclose(
            raw, row + offset[None, :, :, None, None], atol=1e-15, rtol=0
        )
        offsets[name] = offset.tolist()
    b = 1 / 243
    signal = amplitude(row, b)
    return dict(
        chart=survey["chart"],
        survey_sha256=sha256(d.OUT.read_bytes()).hexdigest(),
        source_strength=d.T,
        sender=d.s.PATH[SENDER],
        initial_colour_hits=near_rows.tolist(),
        calibration=[[z.real.item(), z.imag.item()] for z in (alpha, beta)],
        pitches=bands(alpha, beta),
        direct_288_count_two=arrivals,
        blank=b,
        terminal_hits=row.tolist(),
        terminal_offsets=offsets,
        impulse=np.stack([signal.real, signal.imag], axis=-1).tolist(),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
