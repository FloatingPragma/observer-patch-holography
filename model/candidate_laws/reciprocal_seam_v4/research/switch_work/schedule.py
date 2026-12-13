"""Finite registered sweeps with only a remote priority chain changed."""

from math import pi

import numpy as np

from ...dynamics import _layers, RATE
from ..free_records.box import cli
from .early import Cone, address, edges


def schedule(n, period, capacity=None):
    """Four paths beyond a central path. The first arm carries the remote continuation."""
    if period < 3 or n < 1:
        raise ValueError("At least three layers and one sweep")
    assigned = list(edges(n))
    x = 2 * n
    if capacity is None:
        capacity = period
    if capacity < period:
        raise ValueError("The tree must fit the priority chain")
    # Put the unused suffix first, in disjoint even and odd matches. It has
    # no effect on the growing chain beyond its last edge's earlier neighbour.
    for i in (0, 1):
        for at in range(x + period - 2 + i, x + capacity - 2, 2):
            assigned.append((address(0, at), address(0, at + 1), i, False))
    # x-1 is odd, hence already on layer 1.
    for k in range(2, period):
        assigned.append((address(0, x), address(0, x + 1), k, False))
        x += 1
    pairs = [(a, b) for a, b, _, _ in assigned]
    layers = _layers(pairs)
    assert len(layers) == period
    assert all(assigned[j][2] == i for i, m in enumerate(layers) for j in m)
    return pairs


def first_exchange(c, v):
    """Evaluate the physical full swap signs before the next even layer."""
    n = c.n // 4
    padded = Cone((n - 1) // 2 + 1)
    ids = padded.number[tuple(c.cc.T)]
    w = np.zeros((padded.n, padded.count), complex)
    w[: c.n, ids] = v.reshape(c.n, c.count)
    signs = []
    lower = np.arange(padded.n)
    for x in range(0, n, 2):
        for arm in range(4):
            a, b = address(arm, x), address(arm, x + 1)
            perm = lower.copy()
            perm[a], perm[b] = b, a
            raw = perm[padded.cc]
            sign = np.ones(len(raw))
            for i, j in ((0, 1), (0, 2), (1, 2)):
                sign *= np.where(raw[:, i] > raw[:, j], -1, 1)
            target = padded.number[tuple(np.sort(raw, axis=1).T)]
            swapped = w[perm[:, None], target] * sign
            signs.append(float(np.vdot(w, swapped).real))
    return signs


def read(mounted=False):
    # Five sweeps. Give each arm two extra sites so the next even contact exists.
    n = 5
    c = Cone(n)
    squares = c.squares()
    start = 6 / 108 + 4 * RATE
    rows = []
    for period in (3, 100, 8143):
        pairs = schedule(n + 1, period, 8143)
        v = c.launch(1)
        rem = period - 216 * pi * round(period / (216 * pi))
        phase = np.exp(-1j * rem * squares / 108)
        for t in range(1, n + 1):
            c.sweep(v, t)
            v *= phase
        p = abs(v) ** 2
        np.testing.assert_allclose(p.sum(), 1, atol=2e-11, rtol=0)
        signs = first_exchange(c, v)
        electric = float(p @ squares) / 108
        end = electric + RATE * sum(1 - s for s in signs)
        rows.append(
            dict(
                layers=period,
                contacts=len(pairs),
                first_layer_signs=signs,
                mean_square_sum=108 * electric,
                probability_above_80=float(p[squares > 80].sum()),
                cumulative_bridge_work=6 * (end - start),
            )
        )
    # Each link pays only during its own visit. Pull all its electric
    # phases to the left of the other edges, which leave its flux alone.
    v = c.launch(1)
    phase = np.exp(-1j * squares / 108)
    for t in range(1, n + 1):
        for a, b, _, is_core in edges(t):
            c.act(v, a, b, 0, is_core)
        v *= phase
    p = abs(v) ** 2
    np.testing.assert_allclose(p.sum(), 1, atol=2e-11, rtol=0)
    return dict(
        sweeps=n,
        start_bridge_work=6 * start,
        cases=rows,
        visit_only=dict(
            mean_square_sum=float(p @ squares),
            probability_above_80=float(p[squares > 80].sum()),
        ),
    )


if __name__ == "__main__":
    cli(read, __file__)
