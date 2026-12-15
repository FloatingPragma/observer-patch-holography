"""What two return ports miss on three marks. Exact sign and gap comparison."""

import json
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import numpy as np

from ...research.strings import finite

OUT = Path(__file__).with_suffix(".json")
SIZE = 64
R = 34
INTACT, SPLIT, SLOPE = Fraction(4028, 3087), Fraction(331, 224), Fraction(343, 22)
ERROR = Fraction(1, 10000)


def certificate(q, c):
    """Common lower tangents in cos²(K/2) and upper cost of the gap partition."""
    cost = 3 * finite.root_upper(Fraction(2)) * Fraction(355, 113) ** 2 / (R - 1) ** 2
    return (SPLIT - SLOPE * (1 + c) / 2 - q - cost) / (SPLIT - INTACT)


def launch():
    # Two blank holders on each end. Use the identical rounded preparations.
    n = SIZE + 4
    sites = np.array(list(combinations(range(n), 3)))
    w = finite.tables(3, SIZE)
    internal = (sites[:, 0] >= 2) & (sites[:, 2] < SIZE + 2)
    loc = sites[internal] - 2
    values = np.ones(len(loc), dtype=complex)
    for j, row in enumerate(w):
        table = np.array([[complex(*entry) / finite.UNIT for entry in r] for r in row])
        k = (loc < j).sum(axis=1)
        occupied = (loc == j).any(axis=1)
        values *= table[k, occupied.astype(int)]
    state = np.zeros(len(sites), dtype=complex)
    state[internal] = values / np.linalg.norm(values)
    return sites, state


def visit(sites, initial, origin):
    n = SIZE + 4
    lookup = np.full((n, n, n), -1, dtype=int)
    lookup[tuple(sites.T)] = np.arange(len(sites))
    v = initial.copy()
    for j in range(origin, n - 1, 2):
        # Apply the registered turn on 10,01. Equal inputs are unchanged.
        for row in range(3):
            ix = np.flatnonzero(sites[:, row] == j)
            if row != 2:
                ix = ix[sites[ix, row + 1] != j + 1]
            moved = sites[ix].copy()
            moved[:, row] += 1
            iy = lookup[tuple(moved.T)]
            diff = (1 + 1j) * (v[iy] - v[ix]) / 2
            v[ix] += diff
            v[iy] -= diff
    return v


def phase(p, k):
    def high(x):
        return np.pi - np.arcsin((1 - np.cos(x)) / 2)

    return 2 * high(p) + high(k - 2 * p) - 2 * np.pi


def report():
    q, c, _ = finite.readings(finite.tables(3, SIZE), 3)
    margin = finite.split_lower(3, c) - q
    sites, v = launch()
    mid = visit(sites, v, 0)
    end = visit(sites, mid, 1)
    t = np.vdot(v, end)
    k = np.arccos(float(c))
    target = np.arcsin(-t.imag)
    # Total pitch matches the real shift. Bisection supplies the folded phase.
    lo, hi = k / 3, np.pi
    assert phase(lo, k) > target > phase(hi, k)
    for _ in range(60):
        p = (lo + hi) / 2
        if phase(p, k) > target:
            lo = p
        else:
            hi = p
    close = (np.diff(sites, axis=1) <= R).all(axis=1)
    return dict(
        launch_sites=SIZE,
        matched_writes=[0, 1, 2],
        translation=float(c),
        sign_sum=float(q),
        sweep_real=float(t.real),
        sweep_imag=float(t.imag),
        high_branch_pitches=[p, p, k - 2 * p],
        low_branch_weight=(1 - t.real / np.cos(target)) / 2,
        split_margin_lower=float(margin),
        both_gaps_max_links=R,
        probability_lower=float(certificate(q, c)),
        error_per_complete_mean=float(ERROR),
        probability_lower_with_errors=float(certificate(q + ERROR, c + ERROR)),
        predicted_close=[float(np.sum(abs(a[close]) ** 2)) for a in (v, mid, end)],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
