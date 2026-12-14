"""Bulk entropy and terminal phase tests on a weak central preparation."""

from fractions import Fraction as F
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from . import central_record as c, six_radii as s

OUT = Path(__file__).with_suffix(".json")
H = F(1, 128)
BLOCK = F(6, 729)
IDS = 3 ** np.arange(5, -1, -1)
# 3P for the three computational rays and one representative of the other nine.
RAYS = [3 * np.outer(v, v) for v in np.eye(3)] + [np.ones((3, 3))]
WEIGHTS = [1, 1, 1, 9]


def hit(j, ray, phase):
    """Exact first-arrival slope on the six marker columns of the full circuit."""
    i, receiver = 2 + j, 3 - j
    z = np.zeros((729, 6), complex)
    z[IDS, range(6)] = 1
    # Keep the launch factor 3 and detector factor 3 until the end.
    z[s.ROWS[i]] = (
        (3 * np.eye(3) + (phase - 1) * ray) @ z[s.ROWS[i]].reshape(3, -1)
    ).reshape(3, -1, 6)
    for k in range(i - receiver + 1):
        v = z[s.ROWS[receiver]].reshape(3, -1)
        value = np.sum(v.conj() * (ray @ v).reshape(-1, 6)[:, ::-1].reshape(v.shape))
        assert value.imag == 0
        if k == i - receiver:
            return -F(float(value.real)) / (6 * 27)
        assert value == 0
        for e in range((i - 1 + k) % 2, 5, 2):
            z = ((1 - 1j) * z + (1 + 1j) * z[s.SWAP[e]]) / 2


def quadratures(j):
    rows = []
    for r in RAYS:
        a, b, h0, hpi = (hit(j, r, f) for f in (1j, -1j, 1, -1))
        assert h0 == 0 and a + b == hpi
        rows.append(((a - b) / 2, hpi / 2))
    return rows


def mean(rows):
    return sum(n * q for n, q in zip(WEIGHTS, rows, strict=True)) / 12


def secant(p, q, d):
    """Entropy per pair of outcomes p+td, q-td, per unit t in nats."""

    def term(x):
        return -x * log(x)

    u = float(H * d)
    return (term(p + u) + term(q - u) - term(p - u) - term(q + u)) / (2 * float(H))


def uncertainty(epsilon):
    # Either target is chosen before feedback. No trials or timeouts dropped.
    tv = BLOCK * epsilon
    assert F(1, 9) - H / 54 - tv > F(1, 10)
    assert (F(2, 9) + H / 54 + tv) / (F(1, 9) - H / 54 - tv) < F(5, 2)
    assert (F(2, 3) + H / 2 + tv) / (F(1, 3) - H / 2 - tv) < F(5, 2)
    deriv = tv / H + 10 * tv
    local = tv / H + H**2 / 6 * F(9, 4) * F(1, 54) ** 3 / (F(1, 9) - H / 54) ** 2
    hit_sec = tv / H + H**2 / 6 * F(1, 8) / (F(1, 3) - H / 2) ** 2
    return dict(
        full_tv_upper_1e15=c.ceil_units(tv, 10**15),
        derivative_error_upper_1e12=c.ceil_units(deriv, 10**12),
        local_secant_error_upper_1e12=c.ceil_units(local, 10**12),
        hit_secant_error_upper_1e12=c.ceil_units(hit_sec, 10**12),
    )


def read():
    source = c.read()
    error = F(source["output_trace_distance_upper_1e12"], 10**12)
    even, odd = (c.pulse_table(k)[0] for k in (2, 3))
    w = (1 + H / BLOCK) / 2
    assert str(w) == source["odd_command_for_weak_comparison"]
    for sign in [1, -1]:
        weight = float(w if sign > 0 else 1 - w)
        marker = weight * odd + (1 - weight) * even
        assert abs(marker - (s.EYE - sign * float(H / BLOCK) * c.J) / 6).max() < 1e-16
    one = F(9, 4) * F(1, 54)
    local_sec = 9 / 4 * secant(1 / 9, 2 / 9, 1 / 54)
    records = []
    for j in range(1, 4):
        rows = quadratures(j)
        a, b = (mean(col) for col in zip(*rows, strict=True))

        def shift(x, y):
            return -float(x) / 2 + float(y) * (1 - sqrt(3) / 2)

        q = shift(a, b)
        sec = mean([secant(1 / 3, 2 / 3, shift(*row)) for row in rows])
        tickets = F(int(s.COUNTS[j - 1, 2] + s.COUNTS[j - 1, 3]), 2400)
        rec = dict(
            radius_index=j,
            sender=s.PATH[2 + j],
            receiver=s.PATH[3 - j],
            first_count=2 * j - 1,
            central_ticket_fraction=str(tickets),
            local_slope_per_ln2=str(tickets * one),
            local_secant_1e12=round(1e12 * float(tickets) * local_sec),
            hit_per_ray_sin_and_one_minus_cos=[list(map(str, row)) for row in rows],
            hit_average_sin_and_one_minus_cos=[str(a), str(b)],
            hit_slope_minus_pi_6_1e12=round(1e12 * q * log(2)),
            hit_secant_minus_pi_6_1e12=round(1e12 * sec),
        )
        records.append(rec)
    return dict(
        chart=source["chart"],
        step=str(H),
        block_probability=str(BLOCK),
        odd_at_positive=str(w),
        margin=str(F(1, 729) - H / 6),
        preparation_bound=uncertainty(error),
        radii=records,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
