"""A first-arrival entropy can be tuned exactly on one family and fail on another."""

from fractions import Fraction as R
from itertools import product
import json
from math import sqrt
from pathlib import Path
import numpy as np

from . import central_pair, six_radii as s

OUT = Path(__file__).with_suffix(".json")
IDS = 3 ** np.arange(5, -1, -1)
LAUNCHES = dict(s.launches())
ARMS = ("outer", "middle", "inner")
DIFF = np.rint(
    np.array([12 * (LAUNCHES[k] - LAUNCHES["dephased"]) for k in ARMS])
).astype(int)
X = np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]])
Y = np.array([[0, -1j, 0], [1j, 0, 0], [0, 0, 0]])
Z = np.diag([1, -1, 0])


def coefficients(j, axis, analyser):
    """Derivatives divided by ln 2. Axis is an unnormalized real integer vector."""
    r = np.array(axis)
    d = int(r @ r)
    sender, receiver = 2 + j, 3 - j

    def run(phase):
        z = np.zeros((729, 6), complex)
        z[IDS, range(6)] = 1
        gate = d * np.eye(3) + (phase - 1) * np.outer(r, r)
        rows = s.ROWS[sender]
        z[rows] = (gate @ z[rows].reshape(3, -1)).reshape(3, -1, 6)
        for k in range(2 * j - 1):
            for edge in range((sender - 1 + k) % 2, 5, 2):
                z = ((1 - 1j) * z + (1 + 1j) * z[s.SWAP[edge]]) / 2
        m = z[s.ROWS[receiver]].reshape(3, -1)
        val = (analyser @ m).reshape(-1, 6).T @ m.reshape(-1, 6).conj()
        rates = np.einsum("ij,kij->k", val, DIFF)
        assert not rates.imag.any()
        return np.array([R(float(v.real)) / (12 * d * d) for v in rates])

    pos, neg = run(1j), run(-1j)
    assert not run(1).any()
    assert np.array_equal(pos + neg, run(-1))
    return (pos - neg) / 2, (pos + neg) / 2


def matched():
    # Homogenize both quadratures to degree three.
    table = []
    for r in product(range(4), repeat=3):
        if sum(r) != 3:
            continue
        d = sum(k * k for k in r)
        a, b, c = [R(k * k, d) for k in r]
        rows = []
        for j in (1, 2, 3):
            p, q = coefficients(j, r, np.outer(r, r))
            rows.extend([p[-1] * 768 / d, q[-1] * 768 / d])
        assert rows == [
            128 * (a + b - 2 * a * b),
            0,
            0,
            -32 * a * (2 * b * (a - b) + c * (a + 2 * c)),
            -16 * (a + b + a * c),
            40 * a * b * (1 - 2 * a) - 20 * a * a * c,
        ]
        assert rows[5] - R(5, 8) * rows[3] == 40 * a * c * (1 - a)
        table.append([*r, *map(str, rows)])
    return table


def detached():
    # Only the two occupied colours are mixed. Trace and third-colour
    # contributions vanish on each difference. Return Pauli coefficients.
    out = []
    for j in (1, 2, 3):
        block = np.array([coefficients(j, [1, 1, 0], p) for p in (X, Y, Z)]) * 384
        assert all(k.denominator == 1 for k in block.flat)
        out.append(block.astype(int))
    return np.stack(out)


def pooled():
    # Ticket counts obtained from the regional weights, deliberately
    # circular. Keep all four possible questions in one binary histogram.
    tickets = np.array([[9, 0, 9, 155], [66, 21, 66, 193], [219, 114, 186, 0]])
    assert np.array_equal(tickets.sum(1), 173 * s.RADII)
    for _, d, ref in central_pair.cases():
        row = central_pair.trial(d, ref)
        (_, minus), (hit, plus) = row["pair"]
        diffs = [plus // 2, -minus // 2, hit - round(central_pair.UNIT * ref), 0]
        assert np.array_equal(tickets @ diffs, -np.array(row["D"]))
    return tickets.tolist()


def read():
    table = detached()
    # Common readout chosen to mimic the INNER variation, then frozen.
    # raw slopes at -pi/6, in units e/(768 L), using n=(9e,-253e,149)/L.
    assert not table[:, 2, 0].any() and not table[:, :2, 1].any()
    dot = table[:, :2, 0].transpose(0, 2, 1) @ np.array([9, -253])
    assert not (dot % 2).any()
    rates = 149 * table[:, 2, 1] - dot // 2
    assert rates[:, 2].tolist() == [-288, -720, -1120]
    entropy = np.array([[9, 9, 18], [87, 66, 90], [333, 186, 210]])
    assert (rates[:, 2] * np.arange(1, 4) == -16 * entropy[:, 2]).all()
    e = 1 - sqrt(3) / 2
    length = sqrt(149**2 + (9**2 + 253**2) * e**2)
    return dict(
        chart=s.chart(),
        pooled_tickets=pooled(),
        matched_nodes=matched(),
        arms=list(ARMS),
        pauli_by_radius=table.tolist(),
        fit_axis=[9 * e / length, -253 * e / length, 149 / length],
        terminal_units_e_over_768L=rates.tolist(),
        regional_units_one_over_28800j=entropy.tolist(),
        balance_gain=length / (600 * e),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
