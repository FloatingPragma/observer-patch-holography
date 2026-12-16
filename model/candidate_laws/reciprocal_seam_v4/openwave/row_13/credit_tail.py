"""Sharp initial credit for nine CLC visits. One rung is 1/108 radian per write."""

import json
from itertools import accumulate
from pathlib import Path

from flint import arb, ctx
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

from ...dynamics import Sector
from . import work_order

OUT = Path(__file__).with_suffix(".json")
START = (0, 0, 0, 0, 1, -3, 1, 0)  # mobile 216..223
TOP = (0, -3, 0, 0, 1, 0, 1, 0)


def ceiling(times):
    """Bound every active block by every allowed history, ignoring cancellations."""
    k = 27 * arb.pi()

    def gap(d):
        return (k * k + (arb(d) / 2) ** 2).sqrt()

    def hop(d):
        return (k * (gap(d) / 108).sin() / gap(d)) ** 2

    level = 102 + sum(k + arb(d) / 2 + gap(d) for d in (27, -11, -9))
    rate = hop(32) * hop(27) ** 3 * (1 - hop(9)) * hop(11)
    for d in (27, -11, -9):
        rate *= (1 - d / (2 * gap(d))) / 2

    def cuts(word):
        return tuple(accumulate(word[:-1], initial=-3))[1:]

    initial = sum(x * x for x in cuts(START))
    words = {START}
    sizes = []
    for t in range(9):
        sizes.append(len(words))
        edges = np.flatnonzero(times[216:223] == t % 7).tolist()
        for word in words:
            assert times[215] != t % 7 or word[0] == 0
            assert times[223] != t % 7 or word[-1] == 0
            f = cuts(word)
            high = arb(sum(x * x for x in f) - initial)
            for j in edges:
                if word[j] or word[j + 1]:
                    d = (f[j] - word[j] + word[j + 1]) ** 2 - f[j] ** 2
                    high += k + arb(d) / 2 + gap(d)
            if t == 8 and word == TOP:
                assert high.overlaps(level)
            else:
                assert high < 615 < level
        if t == 8:
            assert TOP in words
        for j in edges:
            words |= {w[:j] + (w[j + 1], w[j]) + w[j + 2 :] for w in words}

    def floor_scaled(x):
        return int((10**9 * x).floor().unique_fmpz())

    return dict(
        layouts_before=sizes,
        peak_rungs=floor_scaled(level),
        peak_radians=floor_scaled(level / 108),
        peak_probability=floor_scaled(rate),
    )


def terminal(names, times):
    """Independent native replay with explicit colours and unobserved prefixes."""
    path = names[216:224]
    labels = dict(zip(path, (0, 0, 0, 0, 1, 5, 2, 0), strict=True))
    g = Sector(
        list(zip(path[:-1], path[1:], strict=True)), labels, [-3] * 4 + [-2, -5, -4]
    )
    a = g.launch()
    b = a[g.swaps[4, g.swaps[5, g.swaps[4]]]]
    x = np.column_stack((a + b, a - b)) / np.sqrt(2)
    out = {}
    for t in range(9):
        h = g._generator(np.flatnonzero(times[216:223] == t % 7))
        if t in (1, 8):
            levels, axes = np.linalg.eigh(h)
            excess = 108 * (levels - g.electric[0])
            y = axes.T @ x
            for label, threshold in (
                ("pi", 108 * np.pi),
                ("pi_plus_13_rungs", 108 * np.pi + 13),
                ("615_rungs", 615),
            ):
                high = y[excess > threshold]
                gram = high.conj().T @ high
                assert abs(gram[0, 1]) < 1e-11
                out[f"B{t + 1}_over_{label}"] = np.round(
                    gram.diagonal().real, 10
                ).tolist()
        if t < 8:
            x = expm_multiply(-1j * csr_matrix(h), x)
    return out


def report():
    names, times, manifest = work_order.chart()
    with ctx.workdps(50):
        proof = ceiling(times)
    return dict(
        manifest=manifest,
        holders=names[216:224],
        floor_billionths=proof,
        even_odd=terminal(names, times),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
