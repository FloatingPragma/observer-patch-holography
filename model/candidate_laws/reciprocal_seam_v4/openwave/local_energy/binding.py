"""Terminal moving apertures on every compact launch of the verified path."""

from functools import cache
from fractions import Fraction
from itertools import pairwise
from math import hypot, pi, sin
import json

import numpy as np

from ...dynamics import _layers
from ...research.common_source.price import pulse
from ...research.free_records.box import cli
from ...research.tie_code.path import PINS, path
from ...research.tie_code.study import camera, source
from ...source import RELEASE


def apparatus(mounted):
    chart, _ = source(mounted)
    line, leg = path(mounted)
    sites = line + [leg]
    ranks = {}
    for name in PINS:
        record = json.loads(
            (camera.HERE.parents[1] / "row_04" / f"{name}.json").read_bytes()
        )
        for i, j, rank, *_ in record["gateways"]:
            if rank:
                key = tuple(sorted((i, j)))
                assert ranks.setdefault(key, rank) == rank
    priority = [ranks[tuple(sorted(e))] for e in pairwise(sites)]
    assert all(i != j for i, j in pairwise(priority))
    order = sorted(range(len(priority)), key=priority.__getitem__)
    layers = [[order[i] for i in m] for m in _layers([(k, k + 1) for k in order])]
    return dict(
        release=RELEASE,
        manifest_sha256=chart["manifest_sha256"],
        sites=sites,
        priority=priority,
        layers=layers,
    )


def compare(size):
    # Both pre- and post-transfer cut fields are bounded by total positive charge.
    limit = {4: 3, 10: 6}[size]
    g = pi / 4
    tests = []
    for label, q in [(1, 1), (5, -3)] + ([(4, 0)] if size == 10 else []):
        for f in range(-limit, limit + 1):
            if abs(f - q) > limit:
                continue
            d = ((f - q) ** 2 - f**2) / 216
            w = hypot(g, d)
            p = (g * sin(w) / w) ** 2
            assert abs(pulse(label, 0, f)[0] - p) < 1e-13
            assert abs(pulse(0, label, f - q)[0] - p) < 1e-13
            tests.append([label, f, f - q, p])
    # Deliberately round outward. The note gives independent elementary bounds.
    lower = {4: 0.499, 10: 0.497}[size]
    assert all(lower < p < 0.50000000000001 for *_, p in tests)
    return dict(transfer=tests, lower=lower)


def widths(occupied, keep):
    sites = sorted(occupied)
    return min(b - a + 1 for a, b in zip(sites, sites[keep - 1 :]))


@cache
def distance(tree, k, num=1, den=1):
    """Largest total variation from fair transfers within the interval model."""
    if tree is None:
        return Fraction(max(0, num - den), den)
    stay, move = tree
    fair = distance(stay, k, num, den) + distance(move, k, num, den)
    tilted = distance(stay, k, num * (1000 - k), den * 500) + distance(
        move, k, num * k, den * 500
    )
    return max(fair, tilted) / 2


def bounds(layers, initial, keep, lower):
    """Optimize each terminal pass independently over conditional transfers."""
    windows = np.arange(keep, keep + 5)
    schedules = [j for m in layers for j in m]
    assert len(set(schedules)) == len(schedules)
    seen = set()

    def branch(i, load):
        while i < len(schedules):
            j = schedules[i]
            i += 1
            if (j in load) == (j + 1 in load):
                continue
            stays, left = branch(i, load)
            moves, right = branch(i, load ^ {j, j + 1})
            lo = stays + lower * (moves - stays)
            hi = (stays + moves) / 2
            return np.stack(
                (np.minimum(lo[0], hi[0]), hi[1], np.maximum(lo[2], hi[2]))
            ), (left, right)
        assert load not in seen
        seen.add(load)
        return np.tile((windows >= widths(load, keep)).astype(float), (3, 1)), None

    result, tree = branch(0, frozenset(initial))
    return result, len(seen), distance(tree, round(lower * 1000))


def scan(layers, n, size, keep):
    table = compare(size)
    scores = []
    for start in range(n - size + 1):
        scores.append(bounds(layers, range(start, start + size), keep, table["lower"]))
    a = np.stack([s for s, _, _ in scores])
    max_tv = max(tv for _, _, tv in scores)
    assert max_tv < Fraction(1, 100)
    assert (a[:, 0] <= a[:, 1] + 1e-15).all() and (a[:, 1] <= a[:, 2] + 1e-15).all()
    i = int(a[:, 2, 0].argmin())
    # Gap longer than either front can cross in the observation window.
    x = n // 2
    split = [*range(x - size // 2, x), *range(x + 20, x + 20 + (size + 1) // 2)]
    other, _, _ = bounds(layers, split, keep, table["lower"])
    assert not other.any()
    return dict(
        size=size,
        keep=keep,
        windows=list(range(keep, keep + 5)),
        **table,
        launches=len(scores),
        tight_fit_upper_percentiles=np.percentile(
            a[:, 2, 0], [0, 25, 50, 75, 100]
        ).tolist(),
        worst_upper=a[:, 2].max(axis=0).tolist(),
        best_upper=a[:, 2].min(axis=0).tolist(),
        average=a.mean(axis=0).tolist(),
        maximum_control_difference=float(np.max(abs(a[:, [0, 2]] - a[:, 1:2]))),
        all_load_events_tv_ceiling=str(max_tv),
        all_load_events_tv_decimal=float(max_tv),
        example=dict(start=i, terminal_patterns=scores[i][1], bounds=a[i].tolist()),
        separated=dict(loads=split, bounds=other.tolist()),
    )


def read(mounted=False):
    chamber = apparatus(mounted)
    return dict(
        **chamber,
        comparisons=[
            scan(chamber["layers"], len(chamber["sites"]), size, keep)
            for size, keep in ((4, 4), (10, 10), (10, 9))
        ],
    )


if __name__ == "__main__":
    cli(read, __file__)
