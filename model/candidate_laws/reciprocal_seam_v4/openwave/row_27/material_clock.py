"""Two-way phase transmission through the material carrying the weak source."""

from itertools import product
from math import sqrt
import json
from pathlib import Path

import numpy as np

from ..row_26 import six_radii as s
from .port_pulse import ANG

OUT = Path(__file__).with_suffix(".json")
SIGNS = (-1, 1)
PAIRS = list(product(SIGNS, repeat=2))
J = s.EYE[::-1]
EPS = 1 / 8
GAIN = 2 * EPS / (1 + EPS**2)
STEP = 1 / 128
SCALE = 10**12
GAPS = (8, 10, 14, 64, 2780, 13944)


def visit(n):
    """A first. The overall electric phase cancels."""
    u = np.linalg.matrix_power(s.B @ s.A, n // 2)
    return s.A @ u if n % 2 else u


def pulse(signs):
    return np.diag(np.exp(1j * ANG * np.array([*signs, 0, 0, 0, 0])))


def weak(bits):
    k = np.ones(6)
    for j, bit in enumerate(bits):
        k *= (1 + bit * EPS * (2 * s.EYE[j] - 1)) / sqrt(2 * (1 + EPS**2))
    return np.diag(k)


def clock(delta, gap):
    if gap < 8 or gap % 2:
        raise ValueError("choose an even gap of at least eight counts")
    flight = visit(7)
    wait = visit(gap) @ flight.conj().T
    # Four independent choices of the first phase pair. Keep both local
    # weak outcomes. Sum over, rather than condition on, all these branches.
    first = np.zeros((4, 4))
    remaining = np.zeros((6, 6), complex)
    for a, sign in enumerate(PAIRS):
        v = flight @ pulse(sign)
        for b, out in enumerate(PAIRS):
            k = weak(out) @ v
            x = k @ delta @ k.conj().T
            first[a, b] = x.trace().real
            remaining += x / 4
    assert abs(first.sum(1)).max() < 1e-13
    remaining = wait @ remaining @ wait.conj().T
    second = np.zeros((4, 6))
    for j, tag in enumerate(PAIRS):
        u = flight @ pulse(tag)
        second[j] = (u @ remaining @ u.conj().T).diagonal().real
    # Return rows for both independent choices, receiver 0 and receiver 1.
    # The common uniform word gives 1/3 for the final hits and is omitted.
    local = first @ (np.array(PAIRS) > 0)

    def contrast(p):
        return np.array([np.array(PAIRS)[:, 1 - k] @ p[:, k] / 2 for k in (1, 0)])

    return contrast(local), contrast(second), first, second, remaining


def nearest(delta):
    rows = []
    for n in range(8):
        u = visit(n)
        hits = np.array(
            [
                (u @ pulse(tag) @ delta @ pulse(tag).conj().T @ u.conj().T)
                .diagonal()
                .real
                for tag in PAIRS
            ]
        )
        rows.append([np.array(PAIRS)[:, 1 - k] @ hits[:, k] / 2 for k in (1, 0)])
    return np.array(rows)


def packed(x):
    return np.rint(SCALE * x).astype(np.int64).tolist()


def read():
    d = -J / 6
    noise = (1 - sqrt(3) / 2 + 4 * EPS**2 / (1 + EPS**2)) / 6
    influence = sqrt(295) / 32
    margin = 3 / 64 - influence * noise
    assert margin > 0.029
    data = []
    for gap in GAPS:
        a, b, first, last, rho = clock(d, gap)
        assert abs(a + 3 * GAIN / 64).max() < 1e-13
        assert -b.max() > margin
        assert np.linalg.norm(rho - d, ord=2) <= noise + 2e-12
        data.append(
            dict(
                gap=gap,
                first=packed(STEP * a),
                second=packed(STEP * b),
                final_hit_slopes=packed(last[:, :2]),
            )
        )
    return dict(
        chart=s.chart(),
        scale=SCALE,
        phase="±π/6",
        epsilon="1/8",
        step="1/128",
        sign_order=[list(z) for z in PAIRS],
        pulse_order=[288, 291],
        contrasts=["288 to 291", "291 to 288"],
        strong_first_by_count_over_t=packed(nearest(d)),
        first_joint_slopes=packed(first),
        cases=data,
        arbitrary_gap=dict(
            disturbance_norm_over_abs_t_at_most=round(noise, 10) + 1e-10,
            second_magnitude_over_abs_t_above=0.029,
        ),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
