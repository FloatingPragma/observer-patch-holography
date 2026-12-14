"""Independent physical-port simulation on six qutrits, with all words retained."""

from functools import reduce
from itertools import product
import json

import numpy as np

from . import material_clock, port_pulse

DATA = json.loads(material_clock.OUT.read_bytes())
PAIRS = list(product((-1, 1), repeat=2))
P, Q, _ = port_pulse.rays()  # transported marker and background in the common chart
HIT = np.outer(P, P.conj())


def apply(v, a, site):
    return np.moveaxis(np.tensordot(a, v, axes=(1, site)), 0, site)


def inject(v, signs):
    for site, sign in enumerate(signs):
        v = apply(v, port_pulse.exposure(sign * np.pi / 6), site)
    return v


def advance(v, start, stop):
    # A = 12,34 and B = 01,23,45. Use the actual six-axis exchanges.
    for n in range(start, stop):
        for i in range(1 - n % 2, 5, 2):
            v = (v + 1j * v.swapaxes(i, i + 1)) / (1 + 1j)
    return v


def weak(bit):
    return (8 * np.eye(3) + bit * (2 * HIT - np.eye(3))) / np.sqrt(130)


def contrast(rows):
    # Send from 288 (0) to 291 (1), then reverse. Average over the local choice.
    a, b, c, d = rows
    return np.array([(c[1] + d[1] - a[1] - b[1]) / 2, (b[0] + d[0] - a[0] - c[0]) / 2])


def test_port_and_two_appointments():
    gap = 10  # seven visits, B A B, then another seven beginning with A
    case = next(x for x in DATA["cases"] if x["gap"] == gap)
    unit = DATA["scale"]
    assert DATA["pulse_order"] == DATA["chart"]["holders"][:2] == [288, 291]
    assert DATA["sign_order"] == list(map(list, PAIRS))
    for sign in (-1, 1):
        probe = port_pulse.exposure(sign * np.pi / 6) @ (P + Q) / np.sqrt(2)
        assert (
            abs(abs(np.vdot((1j * P + Q) / np.sqrt(2), probe)) ** 2 - (0.5 + sign / 4))
            < 1e-14
        )

    # The six exceptional eigenvectors are symmetric or antisymmetric pairs.
    # Their columns have support across the physical 729-word basis.
    words = np.stack(
        [reduce(np.kron, [P if j == i else Q for j in range(6)]) for i in range(6)]
    )
    cols = np.concatenate([words[:3] + a * words[:2:-1] for a in (1, -1)]) / np.sqrt(2)
    np.testing.assert_allclose(cols.conj() @ cols.T, np.eye(6), atol=1e-14, rtol=0)
    v = cols.T.reshape((3,) * 6 + (6,))
    # Compute each physical branch separately before pooling first settings (1/4)
    # and summing all weak reports. Never propagate the postselected mixture.
    first = np.zeros((4, 4, 6))
    branches = []
    for i, choices in enumerate(PAIRS):
        z = advance(inject(v, choices), 0, 7)
        for j, (a, b) in enumerate(PAIRS):
            y = apply(apply(z, weak(a), 0), weak(b), 1)
            first[i, j] = (abs(y.reshape(729, 6)) ** 2).sum(0)
            branches.append(y / 2)
    carry = advance(np.concatenate(branches, axis=-1), 7, gap)
    final = np.zeros((4, 2, 6))
    for i, choices in enumerate(PAIRS):
        z = advance(inject(carry, choices), gap, gap + 7)
        for k in (0, 1):
            projected = apply(z, HIT, k).reshape(729, 16, 6)
            final[i, k] = (abs(projected) ** 2).sum((0, 1))

    # The remaining 723 eigenvalues are all 1/729. Use their exact trace:
    # unitaries preserve I, and the summed first instrument is unital.
    effects = [weak(b) @ weak(b).conj().T for b in (-1, 1)]
    np.testing.assert_allclose(sum(effects), np.eye(3), atol=1e-14, rtol=0)
    trace = np.array([np.trace(e).real for e in effects])
    joint = np.kron(trace, trace) * 3**4
    for t in (-1 / 128, 0, 1 / 128):
        weights = 1 / 729 + t * np.repeat([-1, 1], 3) / 6
        f = (joint - first.sum(2)) / 729 + first @ weights
        h = (243 - final.sum(2)) / 729 + final @ weights
        np.testing.assert_allclose(f.sum(1), 1, atol=1e-14, rtol=0)
        np.testing.assert_allclose(
            f,
            joint / 729 + t * np.array(DATA["first_joint_slopes"]) / unit,
            atol=1e-14,
            rtol=0,
        )
        np.testing.assert_allclose(
            h, 1 / 3 + t * np.array(case["final_hit_slopes"]) / unit, atol=1e-14, rtol=0
        )
        for key, rates in [("first", f @ (np.array(PAIRS) > 0)), ("second", h)]:
            np.testing.assert_allclose(
                contrast(rates),
                128 * t * np.array(case[key]) / unit,
                atol=5.1e-13,
                rtol=0,
            )
