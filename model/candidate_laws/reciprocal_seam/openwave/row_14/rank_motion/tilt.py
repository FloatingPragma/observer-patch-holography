"""Independent return calibration with all nine colours and weak charges retained."""

from math import asin, cos, sin, pi

import numpy as np
from scipy.linalg import eigh

from .apparatus import D, finite
from .travel import folded, STEP
from ....electric import CHARGE_THIRDS as Q, swap_term

BITS = 14
UNIT = 2**BITS


def path_check():
    # A calibration copy can use any of the 252 weak assignments.
    # For each verify the transfer of the electric readings and the inverse.
    from ..return_threshold.lines import patterns

    n = 0
    for labels in patterns(9, 1):
        w = [0, *labels]
        fields = np.cumsum([Q[i] for i in w]).tolist()
        old = w.copy(), fields.copy()
        for step in (range(9), range(8, -1, -1)):
            for j in step:
                exchange = swap_term(w[j], w[j + 1], fields[j])
                w[j], w[j + 1], fields[j] = exchange.left, exchange.right, exchange.flux
            if step.start == 0:
                assert w == [*labels, 0] and fields == old[1][1:] + [3]
        assert (w, fields) == old
        n += 1
    assert n == 252
    return n


def readouts(g):
    rows = []
    for i in range(33):
        phi = 2**i * g / 3
        rows.append([round(UNIT * (1 + f(phi)) / 2) for f in (cos, sin)])
    return rows


def test():
    stop = asin(1 / UNIT)
    cut = 3 * stop / STEP
    refs = readouts(0)
    assert all(a == UNIT and b == UNIT // 2 for a, b in refs)
    cases = []
    for scale in (-1.01, -0.99, 0, 0.99, 1.01, 2 * pi / stop):
        ratio = scale * cut
        readings = readouts(ratio)
        failed = [i for i, (x, y) in enumerate(zip(readings, refs)) if x != y]
        assert bool(failed) == (abs(scale) > 1)
        cases.append(
            dict(offset_times_duty=ratio, failed_stages=failed, final=readings[-1])
        )
    assert cases[-1]["final"] == refs[-1]
    # The largest diagonal drift apart from a common scalar. Compute it
    # from all 30 operator differences, with exact integer cancellation of
    # both the quadratic perturbation and common electrode costs.
    _, plus, minus = folded(1, 2)
    slope = finite(1, 2, -2) - finite(1, 2, -4)
    assert np.count_nonzero(slope - np.diag(np.diag(slope))) == 0
    rate = max(abs(np.diag(slope))) / D
    assert rate <= 5 and abs(float(rate)) > 0
    # Diagnostic for offsets inside and outside the meter. Evaluate in
    # the two lowest parity modes after splitting off their common zero.
    # The uniform bound below allows coupling to every higher line.
    g = np.array([plus[0], minus[0]])
    diff = float(minus[1][0] - plus[1][0])
    direct = []
    for rel in (0, 0.99, 1.01, 1000):
        reduced = np.diag([0.0, diff]) + rel * cut * (g @ (slope / D) @ g.T)
        e, v = eigh(reduced)
        u = v @ (np.exp(-2j * STEP * e) * (v.T @ np.array([1, 1]))) / np.sqrt(2)
        direct.append([rel, float(np.linalg.norm((u @ g)[-3:]) ** 2)])
    return dict(
        patterns=path_check(),
        bits=BITS,
        threshold=cut,
        controls=cases,
        maximum_slope=rate,
        conservative_margin=2 * (2 * STEP) * 5 * cut,
        matrix_margin=2 * (2 * STEP) * rate * cut,
        projected_diagnostic=direct,
    )


def monitored_error():
    # Probability distance <= 2 times the operator-norm deviation.
    size = 3 * STEP
    bound = 2 * (46 * size) ** 2 / 2**100
    assert bound < 1e-6
    return dict(max_actions=size, splits=2**100, probability_allowance=bound)
