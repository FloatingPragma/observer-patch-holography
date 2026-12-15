"""Signed local rotations and two colour quadratures on one B contact."""

import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from . import mark_dark, signed_marks as marks

OUT = Path(__file__).with_suffix(".json")
EYE = np.eye(3)
LOWER = np.outer(EYE[0], EYE[2])
X = LOWER + LOWER.T
Y = 1j * (LOWER.T - LOWER)
SIGNS = (1, -1)
G = EYE[::-1]  # 1 <-> 3, fixing 2


def turn(angle=pi / 4, extra=1):
    phase = np.exp(-2j * angle)
    swap = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    op = (1 + phase) / 2 * np.eye(9) + (1 - phase) / 2 * swap
    op[[5, 7]] *= extra  # changed-law control on the 23 stock only
    return op


def signs(block, op):
    """Input 21,12 block, with all remaining weight on 11. Keep zero answers."""
    rho = np.zeros((*block.shape[:-2], 9, 9), complex)
    rho[..., 0, 0] = 1 - np.trace(block, axis1=-2, axis2=-1)
    rho[..., [3, 1], :] = block @ np.eye(9)[[3, 1]]
    out = np.empty((*block.shape[:-2], 2, 2, 2, 2))
    for k, sign in enumerate(SIGNS):
        pulse = (EYE - 1j * sign * G) / sqrt(2)
        for a, kick in enumerate((np.kron(pulse, EYE), np.kron(EYE, pulse))):
            u = op @ kick
            for quadrature, obs in enumerate((X, Y)):
                for b, ask in enumerate((np.kron(obs, EYE), np.kron(EYE, obs))):
                    out[..., k, a, b, quadrature] = np.einsum(
                        "...ij,ji->...", rho, u.conj().T @ ask @ u
                    ).real
    return out


def transfer(data):
    """Rows are launch sites, columns are terminal sites."""
    delta = (data[..., 0, :, :, :] - data[..., 1, :, :, :]) / 2
    return -delta[..., 1] + 1j * delta[..., 0]


def ratio(t):
    return -(t[..., 0, 1] * t[..., 1, 0]) / (t[..., 0, 0] * t[..., 1, 1])


def invert(q):
    """Exact mirror angle. Load contrast uses the low-occupancy branch."""
    z = np.sqrt(q)
    y = -abs(z.imag)
    tangent = np.sqrt((abs(q) - y) / (1 - y))
    return np.arctan(tangent), abs((tangent - z) / (tangent + z))


def slope(t0, t1, empty):
    """d log ratio at zero load. Stable gains, fixed turn, t1 at unit load."""
    delta = (t1 / t0 - 1) / empty
    return delta[..., 0, 1] + delta[..., 1, 0] - delta[..., 0, 0] - delta[..., 1, 1]


def before(x):
    """Trace out the other path, undo the last B layer on each observed pair."""
    v = x[:, 1:-1].reshape(len(x), -1, 2)
    u = turn()[np.ix_([3, 1], [3, 1])]
    v = v @ u.conj()
    return np.einsum("aji,ajk->jik", v, v.conj())


def row(n, width):
    packet = mark_dark.packet(n, width)
    stops, p = marks.trials(width, n)
    c = p["blank_chance"]
    h2 = marks.read(n, c, p["agree"])
    flat = pi * float(h2.sum()) / n
    blank = signs(np.zeros((2, 2)), turn())
    blocks = np.stack([before(packet.T), before(packet)])
    raw = signs(c * blocks, turn())
    logs = slope(transfer(blank), transfer(raw), c)
    phase = logs.sum(axis=1)
    energies = []
    for shift in (-1 / 32, 0, 1 / 32):
        times, p = marks.trials(width, n, shift)
        h2 = marks.read(n, p["blank_chance"], p["agree"])
        label = marks.ORIGIN + times[len(stops) // 2] / n
        energies.append(
            dict(
                stop=int(times[len(stops) // 2]),
                sign_energy=pi * float(h2 @ (marks.ORIGIN + times / n)) / n,
                phase_estimate=-n * label * float(phase.imag.sum()),
            )
        )
    record = dict(
        sweeps=n,
        width=width,
        empty=c,
        flat=flat,
        log_imag=phase.imag.tolist(),
        action_estimate=-n * float(phase.imag.sum()),
        max_abs_real=float(np.max(abs(logs.real))),
        launches=energies,
    )
    tap = (len(packet) - 4) // 2
    pair = tap // 2
    q = ratio(transfer(raw[1, pair]))
    angle, z = invert(q)
    n_i = float(c * blocks[1, pair, 0, 0].real)
    record.update(
        contact_price=-float(logs[1, pair].imag) / 2,
        site_occupancy=n_i,
        finite_phase=float(np.angle(q)),
        finite_modulus=float(abs(q)),
        finite_odd=float(2 * z / (1 + 2 * z)),
        angle=float(angle),
    )
    if n == marks.BASE and width == 1 / 80:
        record.update(
            contact="D1543 and D1544, both orientations on separate shots",
            blank=blank.tolist(),
            pulse=raw[1, pair].tolist(),
        )
    return record


def report():
    return dict(
        settings="Kick +,- then sender, receiver, X or Y. Means include zeros.",
        runs=[row(n, width) for width in marks.p.WIDTHS for n in (960, 2560, 10240)],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
