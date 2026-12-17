"""Checks on all admissible contact orders and on the optical prediction."""

import json
from itertools import permutations
from math import sqrt

import numpy as np

from . import pilot_reader as read
from . import pilot_space as space
from .registration import digest


def gate_product(order):
    u = np.eye(7, dtype=complex)
    for e in order:
        a, b = map(space.NAMES.index, e)
        old = u[[a, b]]
        u[[a, b]] = (old * (1 - 1j) + old[::-1] * (1 + 1j)) / 2
    return u


def integer_square(z):
    assert np.array_equal(z, np.round(z))
    return sum(int(v.real) ** 2 + int(v.imag) ** 2 for v in z.ravel())


def tail():
    """Two unlabelled tree shapes. Four leaves and degrees at most three
    force two forks and a single degree-two holder. Subdivide a pendant
    edge or the central edge. Permute all six visits including disjoint ties.
    """
    residuals = []
    for shape in ("BC CD BF DE AB DG", "BC BD BF DE AC DG"):
        orders = set()
        for order in permutations(shape.split()):
            u = gate_product(order)
            d = u[1:4, 1:4]
            # The two orders of disjoint visits agree. Deduplicate
            # equal interior matrices only after evaluating every order.
            orders.add(tuple(d.ravel()))
        maxima = [0, 0]
        for key in orders:
            z = np.array(key).reshape(3, 3) * 8
            assert integer_square(z) < 193
            # Identical to integer multiplication. All intermediates are
            # dyadic integers of size below 6 * 8^16 < 2^53.
            for i, (power, den) in enumerate(((15, 60), (16, 80))):
                value = integer_square(np.linalg.matrix_power(z, power))
                maxima[i] = max(maxima[i], value)
                assert den**2 * value < 64**power
        residuals.append(
            {
                "order": shape,
                "permutations": 720,
                "blocks": len(orders),
                "max_square_numerators_base_64": maxima,
            }
        )
    bound = 16 / (1 - 1 / 80) / 80**2 / 60
    return {"shapes": residuals, "norm_after_48": bound}


def long_paths(u):
    """The denominator is det(I-zD). With D stable, a single nonzero
    numerator term on each long channel rules out any real frequency zero.
    """
    d = u[1:4, 1:4]
    coeff = [1, 0.5 + 1j, -0.5 + 0.625j, -0.25]
    tr = np.trace(d)
    assert coeff[1] == -tr and coeff[2] == (tr**2 - np.trace(d @ d)) / 2
    assert np.array_equal(
        sum(b * np.linalg.matrix_power(d, 3 - j) for j, b in enumerate(coeff)),
        np.zeros((3, 3)),
    )
    hits, _ = space.exit_prediction(u)
    num = {}
    for x, y in permutations(space.END, 2):
        if (x in "AF") == (y in "AF"):
            continue
        z = hits[:4, space.END.index(y), space.NAMES.index(x)]
        polynomial = np.convolve(z, coeff)[:4]
        assert np.count_nonzero(polynomial) == 1
        idx = int(np.flatnonzero(polynomial)[0])
        b = polynomial[idx]
        assert abs(b) >= 1 / 8
        num[x + y] = [idx + 1, float(b.real), float(b.imag)]
    floor = 1 / (8 * sum(abs(x) for x in coeff))
    return {"long_numerators_power_real_imag": num, "modulus_lower_bound": floor}


def run():
    tape = read.read()
    obs = read.contrasts(tape["calibration"], tape["attempts"])
    u, _, _ = read.recover(obs[:, 0], 0)
    p, s, _ = space.local(u)
    q, t, _ = space.local(u.T)
    assert np.array_equal(p, q) and np.array_equal(t, -s)
    assert np.array_equal(space.clocks(p, s)[1]["A"].T, space.clocks(q, t)[1]["A"])
    # The long-short angle at A needs cos >= .3 for any proposed
    # hyperbolic radius or its flat limit. Compare the response dot product.
    measured = space.angle(p, "A", "F", "E")
    assert abs(measured - 1 / sqrt(20)) < 1e-14
    assert measured < 0.3
    return {
        "registration_sha256": tape["registration_sha256"],
        "input_sha256": digest(read.FILE),
        "tail": tail(),
        "spectrum": long_paths(u),
        "bearing_cosine": measured,
        "radar_minimum_cosine": 0.3,
        "reverse_schedule_same_positions": True,
        "reverse_schedule_opposite_skew": True,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
