"""A three-seam readout of directional wave response, with a remote dark reference."""

from collections import deque
from fractions import Fraction
import math

import numpy as np
import sympy as sp

from ..consensus_code.instrument import require
from ..consensus_code.optics import edge

DIVISIONS = 10**8
PROFILES = ("x", "y", "x²", "y²", "(x+y)²", "(2x−3y)²")


def dark_path(chart, f):
    """Shortest oriented dual route from f to a face beyond the update."""
    todo = deque([(f, [])])
    visited = {f}
    while todo:
        i, path = todo.popleft()
        if len(path) == 3:
            return path
        for s in np.flatnonzero(chart.C[:, i].toarray()):
            a, b = int(chart.plus[s]), int(chart.minus[s])
            j = b if i == a else a
            if j not in visited:
                visited.add(j)
                todo.append((j, path + [(int(s), 1 if a == i else -1, j)]))
    raise ValueError("No dark witness")


def profiles(offsets):
    """Closed-loop orders, with a positive integer scale for each profile."""
    table = [
        (x, y, x**2, y**2, (x + y) ** 2, (2 * x - 3 * y) ** 2)
        for x, y in offsets.values()
    ]
    scales = [math.lcm(*(int(sp.denom(a)) for a in row)) for row in zip(*table)]
    orders = np.array([[int(a * b) for a, b in zip(row, scales)] for row in table])
    require(
        sp.Matrix(orders.tolist()) == sp.Matrix(table) * sp.diag(*scales), "Rounding"
    )
    return scales, orders


def recover(counters, owners, scales):
    """Decode independent of the face areas, backgrounds or wave simulator."""
    # Each sum is a multiple of 2/(3d) for an unknown positive number d
    # of corners at the launch focus, d <= 3N. The scale is applied last.
    bound = 9 * owners
    require(len(counters) == 3, "Need three signed seam returns")
    require(4 * bound**2 < DIVISIONS, "Rational separation insufficient")
    result = []
    for order, scale in zip(zip(*counters, strict=True), scales, strict=True):
        total = sum(map(int, order))
        reading = Fraction(total, DIVISIONS).limit_denominator(bound)
        require(abs(reading * DIVISIONS - total) < 2, "Unresolved receipt")
        result.append(sp.Rational(reading) / scale)
    return result


def decode(counters, owners, scales):
    lx, ly, xx, yy, plus, held = recover(counters, owners, scales)
    require(lx == ly == 0, "Chart does not pass the drift control")
    xy = (plus - xx - yy) / 2
    require(held == 4 * xx + 9 * yy - 12 * xy, "Held pulse mismatch")
    gamma = sp.Matrix([[xx, xy], [xy, yy]]) / 2
    require(gamma[0, 0] > 0 and gamma.det() > 0, "Singular survey")
    return gamma, held


def run_probes(chart, stepper, launch_faces, scale, orders, path, banks):
    """On each charged background, sample both signs against a matched blank."""
    pulses = chart.C[:, list(launch_faces)] @ orders
    divergence = np.zeros((chart.owners, len(scale)))
    np.add.at(divergence, chart.seam_a, pulses)
    np.add.at(divergence, chart.seam_b, -pulses)
    require(not divergence.any(), "Launch changes charge")
    seams, signs, _ = zip(*path)
    sample = np.array(seams)
    sign = np.array(signs)[None, :, None]
    # The observer uses E after one comparison minus the matched blank
    # at that comparison and minus the known initial circulation.
    matched = np.asarray(banks).T
    blank = matched.copy()
    stepper.step(blank, np.zeros((chart.F, blank.shape[1])))
    ranges = []
    for s in (1, -1):
        incident = s * pulses
        batch = np.ascontiguousarray(matched[:, :, None] + incident[:, None, :])
        stepper.step(
            batch.reshape(chart.S, -1), np.zeros((chart.F, batch.shape[1] * len(scale)))
        )
        change = batch[sample] - blank[sample, :, None] - incident[sample, None, :]
        values = sign * change.transpose(1, 0, 2)
        counts = np.rint(DIVISIONS * values).astype(np.int64)
        ranges.extend(((s * counts).min(axis=0), (s * counts).max(axis=0)))
        if s == 1:
            first = counts[0]
            answer = recover(first, chart.owners, scale)
        # Check every signed receipt and that even after rounding, each
        # complete three-seam sum gives the same exact rational.
        require(np.max(abs(s * counts - first)) <= 1, "Changed signed counters")
        for entry in np.unique(s * counts, axis=0):
            require(recover(entry, chart.owners, scale) == answer, "Bank effect")
    # Exact audit *after* decoding. Check the extremal signed counter
    # against the native one-step calculation at every receiving seam.
    curl = (chart.C.T @ pulses).astype(np.int64)
    for row, (i, d, _) in enumerate(path):
        for col in range(len(scale)):
            exact = sum(
                Fraction(
                    -2 * d * int(chart.C[i, j]) * int(curl[j, col]),
                    3 * int(chart.area6[j]),
                )
                for j in (chart.plus[i], chart.minus[i])
            )
            require(
                max(abs(exact * DIVISIONS - int(v[row, col])) for v in ranges)
                < Fraction(3, 5),
                "Counter accuracy",
            )
    return first


def acquire(chart, stepper, f, offsets, banks):
    scale, orders = profiles(offsets)
    path = dark_path(chart, f)
    first = run_probes(chart, stepper, offsets, scale, orders, path, banks)
    metric, held = decode(first, chart.owners, scale)
    record = dict(
        neighbours=list(offsets),
        integer_launches=orders.tolist(),
        scales=scale,
        path=[
            dict(seam=list(edge(chart, i)), direction=d, destination=j)
            for i, d, j in path
        ],
        oriented_counts=first.tolist(),
        gamma=[str(metric[i, j]) for i, j in ((0, 0), (0, 1), (1, 1))],
        held_twice_quadratic=str(held),
    )
    return metric, record
