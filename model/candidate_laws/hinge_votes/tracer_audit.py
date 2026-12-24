"""Separate full-sphere arithmetic checks. Never used to infer a launch or a clock."""

import numpy as np
from flint import fmpq as Q
from ..hinge_ratio.enclosure import propagate
from . import kernel, tracer


def execute(s, op, groups):
    signs, q = kernel.launch(s, op, 0)
    unit = 1 << 144
    expected = []

    def audit():
        for book in kernel.independent(s, op, 0, unit):
            expected.append(tracer.edge_counts(book).sum(axis=1))
            yield book

    data, digest, error = propagate(s, signs, q, groups, 144, audit())
    if s.level == 2:
        exact = kernel.independent(s, op, 0, None)
        for t in range(3):
            state = next(exact)
            if np.any(abs(data[t] - state[:, :, :3]) > error):
                raise ValueError("Exact execution missed")
            mean = sum((state.sum(axis=1) ** 2).flat)
            difference = sum(tracer.edge_counts(state).flat)
            if mean != 5 * sum((q.sum(axis=1) ** 2).flat) or difference != 5 * sum(
                tracer.edge_counts(q[:, :, None]).flat
            ):
                raise ValueError("Exact channel balance failed")
    return data, digest, error, np.stack(expected) * Q(1, unit * unit)
