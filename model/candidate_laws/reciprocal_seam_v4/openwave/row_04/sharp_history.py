"""Consecutive launches, with the disturbance from actual position records."""

from itertools import permutations
from math import sqrt

import numpy as np

from . import triple_walls as t

ADJ = np.flatnonzero(t.Z - t.X == 2)
FAR = abs(t.X[ADJ, None] - t.X[None, ADJ]) >= 12
PERIODS = 100
EPS = 1e-6
TOL = 0.001


def propagate(p, layers):
    """One record interval for every sharp launch. Keep all failures."""
    n = len(ADJ)
    v = np.zeros((len(t.X), n), complex)
    v[ADJ] = np.eye(n)
    classical = v.real.copy()
    single = np.eye(t.N, dtype=complex)
    for _ in range(PERIODS):
        for links in layers:
            t.turn(p, v, links)
            for site in links:
                a, b, _ = p[site]
                mean = (classical[a] + classical[b]) / 2
                classical[a] = mean
                classical[b] = mean
                pair = single[site : site + 2]
                pair[:] = (pair + 1j * pair[::-1]) / (1 + 1j)
    assert np.max(abs((abs(v) ** 2).sum(axis=0) - 1)) < 2e-12
    assert np.max(abs(classical.sum(axis=0) - 1)) < 2e-12
    assert np.linalg.norm(single.conj().T @ single - np.eye(t.N)) < 1e-12
    # The changed double-occupancy phase equals the one-marker determinant.
    seats = np.column_stack([t.X[ADJ], t.Y[ADJ], t.Z[ADJ]])
    minors = single[seats[:, None, :, None], seats[None, :, None, :]]

    def envelope(error):
        moduli = np.sqrt(abs(minors) ** 2 + error)
        return (
            sum(
                np.prod(moduli[..., range(3), order], axis=-1)
                for order in permutations(range(3))
            )
            ** 2
        )

    return {
        "independent_upper": envelope(0),
        "with_calibration_error": envelope(TOL),
        "registered": abs(v[ADJ]) ** 2,
        "changed_phase": abs(np.linalg.det(minors)) ** 2,
        "random_swap": classical[ADJ],
    }


def histories(matrix):
    # Columns label the most recent record, rows the next one.
    step = FAR * matrix
    once = step.sum(axis=0)
    twice = once @ step
    return dict(
        once=once.tolist(),
        twice=twice.tolist(),
        mean_twice=float(twice.mean()),
        min_twice=float(twice.min()),
        max_twice=float(twice.max()),
    )


def guarantee(weight, leakage, checks):
    """Probability of all successes by comparison with the undisturbed part."""
    cost = checks * leakage
    if cost >= weight:
        return 0.0
    return ((weight - cost) / (sqrt(weight) + sqrt(cost * (1 + cost - weight)))) ** 2


def certificate(p, pre, layers):
    v, phase = t.modes(p, pre)
    m = v.copy()
    weights = []
    leak = {6: [], 8: [], 10: []}
    for links in layers:
        weights.append(np.linalg.norm(m[ADJ], axis=1) ** 2)
        for width, bounds in leak.items():
            tail = m[t.Z - t.X > width]
            gram = tail.conj().T @ tail
            upper = float(np.linalg.eigvalsh(gram)[-1]) + 1e-8
            gap = upper * np.eye(t.COUNT) - gram
            root = np.linalg.cholesky(gap)
            assert np.linalg.norm(gap - root @ root.conj().T) < 1e-13
            bounds.append((sqrt(upper) + EPS) ** 2)
        t.turn(p, m, links)
    assert np.linalg.norm(m - v * phase) < 1e-11
    weight = (np.sqrt(weights).min(axis=0) - EPS) ** 2
    by_width = {}
    for width, bounds in leak.items():
        b = max(bounds)
        by_width[str(width)] = dict(
            tail_square_by_offset=bounds,
            all_positions={
                str(k): guarantee(float(weight.min()), b, k) for k in (1, 2, 10, 100)
            },
            interior={
                str(k): guarantee(float(weight[3:-3].min()), b, k)
                for k in (1, 2, 10, 100)
            },
        )
    return dict(
        min_weight_by_position=weight.tolist(),
        widths=by_width,
        worst_by_position=[guarantee(float(x), max(leak[6]), 1) for x in weight],
    )


def read(mounted=False):
    wire = t.w.path.step.wire(mounted)
    pre, layers = t.layout(wire)
    p = list(t.exchanges())
    bounds = certificate(p, pre, layers)
    matrices = propagate(p, layers)
    law = FAR * matrices["registered"]
    third = np.array(bounds["worst_by_position"]) @ law @ law
    return dict(
        **{
            k: wire[k] for k in ("seed", "manifest_sha256", "archive_sha256", "release")
        },
        holders=wire["holders"][t.OFFSET : t.OFFSET + t.N],
        layers=layers,
        positions=t.X[ADJ].tolist(),
        counts_between_records=PERIODS * len(layers),
        distance=12,
        single_probability_error=TOL,
        histories={name: histories(a) for name, a in matrices.items()},
        bound=bounds,
        both_moves_then_within_six=third.tolist(),
    )


if __name__ == "__main__":
    t.w.cli(read, __file__)
