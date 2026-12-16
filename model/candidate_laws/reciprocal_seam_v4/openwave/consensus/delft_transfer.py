"""Transfer two measured wing tensors through specified Delft analyzer channels."""

from bisect import bisect_left
from itertools import accumulate, product
import json
from math import comb, cos, pi, prod, sin
from pathlib import Path

import numpy as np

OUT = Path(__file__).with_suffix(".json")
WINGS = OUT.with_name("wing_records.json")
# Gill, Table A1. Rows 11, 12, 21, 22. Columns ++, +-, -+, --.
COUNTS = np.array([[23, 3, 4, 23], [33, 11, 5, 30], [22, 10, 6, 24], [4, 20, 21, 6]])
N = COUNTS.sum(axis=1)
GAME = np.array([1, 1, 1, -1])
X, Y = np.array(list(product((1, -1), repeat=2))).T
WIN = np.outer(GAME, X * Y) == 1
TARGET = int(COUNTS[WIN].sum())
# Hensen et al., Figs. 2, 4 and accompanying text.
ANGLES = ((0, 0.5), (-0.776, 0.776))
READOUT = ((0.971, 0.002), (0.963, 0.003))


def correlations(tensor):
    t = np.asarray(tensor)
    assert (t[0] == [1, 0, 0, 0]).all() and (t[:, 0] == t[0]).all()

    def direction(a):
        return np.array([sin(pi * a), 0, cos(pi * a)])

    return np.array(
        [direction(a) @ t[1:, 1:] @ direction(b) for a, b in product(*ANGLES)]
    )


def table(c, left, right):
    """Channel parameters (gain, bias) give E[reported sign | sign]."""
    s, a = left
    t, b = right
    return (1 + a * X + b * Y + np.outer(a * b + s * t * c, X * Y)) / 4


def deviance(p):
    return float(2 * (COUNTS * np.log(COUNTS / (N[:, None] * p))).sum())


def distribution(win_rates):
    # Independent trials conditional on the four observed setting counts.
    pmf = np.array([1.0])
    for n, p in zip(N, win_rates, strict=True):
        for _ in range(n):
            pmf = np.convolve(pmf, [1 - p, p])
    return pmf


def summary(p):
    w = (p * WIN).sum(axis=1)
    pmf = distribution(w)
    return dict(
        expected=(N[:, None] * p).tolist(),
        chsh=float(GAME @ p @ (X * Y)),
        wins=float(N @ w),
        deviance=deviance(p),
        win_mass_tail=float(pmf[pmf <= pmf[TARGET] * (1 + 1e-12)].sum()),
    )


def envelope(c, base, widths):
    """Extrema on the product of local channel polygons, without fitting counts."""

    def vertices(f, e):
        for j, k in product((-1, 1), repeat=2):
            s = 2 * (f + j * widths * e) - 1
            yield s, k * (1 - s)

    corners = np.array(
        [table(c, a, b) for a, b in product(*(vertices(*d) for d in READOUT))]
    )
    assert corners.min() > 0
    rates = (corners * WIN).sum(axis=2)
    wins = rates @ N
    # Tangent lower bound and convex upper bound over all tables.
    lower = deviance(base) + 2 * (COUNTS * (1 - corners / base)).sum(axis=(1, 2)).min()
    return dict(
        wins=[float(wins.min()), float(wins.max())],
        deviance=[float(max(0, lower)), max(map(deviance, corners))],
        upper_tail_bound=float(distribution(rates.max(axis=0))[TARGET:].sum()),
    )


def label_tail():
    """Exact conditional deviance tail of labels, given each equality total."""
    bins = COUNTS[:, [0, 3, 1, 2]].reshape(8, 2)
    threshold = prod(int(k) ** int(k) for k in COUNTS.flat)

    def half(groups):
        scores = [(1, 1)]
        for group in groups:
            n = int(sum(group))
            scores = [
                (
                    d * k**k * (n - k) ** (n - k),
                    w * comb(n, k) * (1 if 2 * k == n else 2),
                )
                for d, w in scores
                for k in range(n // 2 + 1)
            ]
        return scores

    keys, weights = zip(*sorted(half(bins[4:])), strict=True)
    below = list(accumulate(weights, initial=0))
    total = sum(
        w * below[bisect_left(keys, (threshold + d - 1) // d)]
        for d, w in half(bins[:4])
    )
    return 1 - total / 2 ** int(N.sum())


def marked_tail(j=2):
    """Equality split for rows j,3 if their common equality rate is unknown."""
    k, other = map(int, COUNTS[[j, 3]][:, [0, 3]].sum(axis=1))
    n, m = int(N[j]), int(N[3])
    return sum(
        comb(n, i) * comb(m, k + other - i) for i in range(k, min(n, k + other) + 1)
    ) / comb(n + m, k + other)


def report():
    data = json.loads(WINGS.read_bytes())
    out = dict(
        manifest=data["manifest"],
        counts=COUNTS.tolist(),
        angles_in_pi=ANGLES,
        fidelities=READOUT,
        observed_wins=TARGET,
        observed_chsh=float(GAME @ ((COUNTS @ (X * Y)) / N)),
        conditional_label_tail=label_tail(),
        marked_equality_tail=marked_tail(),
        marked_equality_control=[marked_tail(i) for i in range(3)],
    )
    for source in ("conditional", "marked"):
        c = correlations(data[source])
        raw = data[source + "_raw"]
        assert np.array_equal(data[source], raw @ np.diag([1, 1, -1, -1]))
        symmetric = [(2 * f - 1, 0) for f, _ in READOUT]
        nominal = table(c, *symmetric)
        out[source] = dict(
            ideal=summary(table(c, (1, 0), (1, 0))),
            symmetric=summary(nominal),
            omit_right_exchange=summary(table(correlations(raw), *symmetric)),
            asymmetric=envelope(c, nominal, 0),
            twice_width=envelope(c, nominal, 2),
        )
    return out


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
