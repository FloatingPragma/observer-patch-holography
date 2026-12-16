"""Read the quadratic time moment of the signed launch at one fixed appointment."""

from functools import cache
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from ..row_26 import mark_dates as d

OUT = Path(__file__).with_suffix(".json")
ARMS = (
    ("centred", ((0, 1),)),
    ("earlier", ((-30, 1),)),
    ("later", ((30, 1),)),
    ("split_plus", ((-30, 1 / sqrt(2)), (30, 1 / sqrt(2)))),
    ("split_minus", ((-30, 1 / sqrt(2)), (30, -1 / sqrt(2)))),
    ("overlap", ((0, 1), (6, -0.75))),
)


def matrices(size):
    """Return two local scores and the extra conserved correction on path D."""
    _, F, _, _ = d.forms(size)
    S = d.hermitian(-1j * F)
    cells = size // 2
    j = np.arange(cells)
    x = np.repeat(j - (size - 4) // 4, 2)
    delta = np.subtract.outer(j, j)
    small = np.eye(cells)
    eye = np.eye(size)
    X = np.array([[0, 1], [1, 0]])
    Y = np.array([[0, -1j], [1j, 0]])
    Z = np.diag([1, -1])

    def local(position):
        return (
            position[:, None] * (S - eye) * position[None, :]
            + np.kron(small, Z - Y) * position / 2
        )

    green = np.kron(small / 4 + abs(delta) / 2, X - np.eye(2))
    green = green + np.kron(np.sign(delta) / (4j), Y + Z)
    return local(x), local(x - 0.5) - (3 * S + eye) / 4, green


def split(form):
    """Score matrices for counts, X, alternating XY, and one XY pattern per cell bit."""
    n = len(form)
    labels = np.arange(n)
    i = labels // 2
    yield np.diag(np.diag(form))
    yield form.real - np.diag(np.diag(form.real))
    # For imaginary entries within a cell choose different axes on its two sites.
    same = i[:, None] == i
    yield 1j * form.imag * same
    bits = i[:, None] ^ i
    bit = 1
    while bit < n // 2:
        yield 1j * form.imag * ((bits & -bits) == bit)
        bit *= 2


@cache
def scores():
    e, f, g = matrices(d.SIZE)
    return [tuple(csr_matrix(y) for y in split(x)) for x in (e, f, g)]


def observed(packet):
    """Same-trial end scores. The launch index and drive do not enter recovery."""
    old = d.readings(packet)
    p = old["blank"]
    re, _, _ = d.panels()
    local_e, local_d, green = scores()
    extra = []
    for setting in (1, 3):
        # One common R setting on the partner, then separate terminal settings.
        for x, score, name in (
            (packet.T, local_e, "E"),
            (packet, local_d, "D"),
            (packet, green, "green"),
        ):
            joint = x.conj().T @ (re[setting] @ x)
            values = [p * float(piece.multiply(joint).sum().real) for piece in score]
            extra.append(dict(setting=setting, leg=name, values=values))
    return dict(lower=old, second=extra)


def recover(records, stop):
    old = records["lower"]
    p = old["blank"]
    result = d.recover(old, stop)
    price, energy = result["price"], result["energy"]
    label = d.marks.ORIGIN + stop / d.N
    local, green = 0.0, 0.0
    for record in records["second"]:
        value = sum(record["values"]) / p
        if record["leg"] == "green":
            green += value
        else:
            local += value
    second = (
        (label**2 + d.N**-2) * price
        + 2 * label * result["correction"]
        - (local - green) / d.N
    )
    return dict(
        M=price,
        E=energy,
        P=second,
        without_green=second - green / d.N,
        width_square=second / price - (energy / price) ** 2,
        inner=2 * pi * 4 * (energy - sqrt(15 / 16) * (second + price / 4)),
    )


def row(name, pieces):
    idx, g = d.source(1 / 80, pieces)
    appointments = []
    for stop in d.STOPS:
        terms = np.stack([d.evolution(stop)[j] for j in idx], axis=1)
        x = sqrt(pi) * (terms[:, :, 0] * g) @ terms[:, :, 1].T
        records = observed(x)
        appointments.append(
            dict(stop=stop, records=records, reading=recover(records, stop))
        )
    stamps = np.arange(idx[0] - 1, idx[-1] + 2)
    p, signals = d.marks.launch(idx, g, stamps, d.marks.blank())
    probs = d.marks.probabilities(p, signals)
    h2 = d.marks.read(d.N, p, probs["agree"])
    clock = d.marks.ORIGIN + stamps / d.N
    signs = [float(pi / d.N * (h2 @ clock**k)) for k in range(3)]
    return dict(name=name, pieces=pieces, signs=signs, appointments=appointments)


def report():
    return dict(
        scope="Signed E,D simulation. Moments in supplied units. Inner is a scalar entropy forecast, not a measured area.",
        N=d.N,
        rows=[row(*a) for a in ARMS],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
