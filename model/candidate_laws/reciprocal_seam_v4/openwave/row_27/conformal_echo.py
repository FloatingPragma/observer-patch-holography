"""Four central timestamps distinguish two conformal realizations of the same ranges."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from math import cosh, log
from pathlib import Path

import numpy as np

from ..row_26 import response_ranges as r
from ..rest_reference.eligible import require

OUT = Path(__file__).with_suffix(".json")
WAVES = "0b56b34ba5a72a531ed23daa144cce7d4c7c0979001ac869c6ee2e61b9d271be"


def ratio(t):
    a, b, c = (y - x for x, y in zip(t, t[1:]))
    if min(a, b, c) <= 0:
        raise ValueError("ordered clock readings required")
    return (a + b) * (b + c) / (a * c)


def flat(start, multiplier):
    """start = exp(initial conformal time), multiplier = exp(two-way optical interval)."""
    z = [start * multiplier**i for i in range(4)]
    return [(x - 1) / (x + 1) for x in z]


def gates(d, delta=0.02, tol=0.05):
    if not (d > delta >= 0 and 0 <= tol < 1):
        raise ValueError("range and tolerance")
    scale = ((1 + tol) / (1 - tol)) ** 2
    return [4 / scale, 4 * scale], [
        4 * cosh(d - delta) ** 2 / scale,
        4 * cosh(d + delta) ** 2 * scale,
    ]


def probes():
    key, _ = r.v.find(r.md.GROUP)
    # Coordinates supplied solely by the first charge experiment.
    _, measured = r.read(key, 0)
    for left, right in combinations(measured, 2):
        a, b = measured[left], measured[right]
        x, y, h = r.halfspace(a)
        u, v, k = r.halfspace(b)
        d2, d = r.distances(a, b)
        yield left, right, (x - u, y - v, 0.0, h, k), d2, d


def replay():
    """Optional independent worktree check. Normal operation needs no research checkout."""
    from ...research.conformal_path import normal_translation as n

    require(
        sha256(Path(n.__file__).read_bytes()).hexdigest() == WAVES,
        "surface source digest",
    )
    rows = list(probes())
    answers = []
    for seed in n.SEEDS:
        a, b = n.waves(2, 18, seed + 2), n.waves(4, 18, seed + 4)
        values = np.array([n.compare(row, a, b) for _, _, row, _, _ in rows])
        exact = np.array([1 / (1 + D) for _, _, _, D, _ in rows])
        answers.append(
            [
                seed,
                float(abs(values.sum(axis=1) - exact).max()),
                float(abs(values[:, 0] - exact).max()),
            ]
        )
    return answers


def report():
    # Choose the centre and the + twin with measured collision rapidity log 2.
    rows = {}
    for left, right, setting, d2, d in probes():
        rows[left + "_" + right] = dict(
            setting=np.round(setting, 10).tolist(),
            field=round(1 / (1 + d2), 10),
            collision=round(cosh(d), 10),
        )
        if left == "centre" and right == "twinA":
            require(abs(d - log(2)) < 1e-10, "optical comparator")
    # Symmetric first three pulses have identical gaps even in the flat diamond.
    series = flat(F(1, 4), 4)
    require(ratio(series) == F(25, 4), "flat control")
    ds, mink = gates(log(2))
    return dict(
        source_sha256=sha256(r.OUT.read_bytes()).hexdigest(),
        manifest_sha256=r.v.o.ci.g.PIN,
        group=r.md.GROUP,
        normal_translation_sha256=WAVES,
        settings=rows,
        comparison=["centre", "twinA"],
        conditional=dict(
            round_trip_over_R=2 * log(2),
            lapse_ratio=0.8,
            static_cross_ratio=4,
            flat_example=list(map(str, series)),
            flat_cross_ratio=float(ratio(series)),
            distance_tolerance=0.02,
            relative_interval_tolerance=0.05,
            static_interval=ds,
            flat_interval=mink,
        ),
        measured_echo_times=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--surface", action="store_true")
    print(json.dumps(replay() if parser.parse_args().surface else report(), indent=2))
