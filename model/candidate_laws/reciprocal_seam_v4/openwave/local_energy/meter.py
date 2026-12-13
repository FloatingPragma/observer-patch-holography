"""Exact static charge contrasts at all receivers on the Level 1 chart."""

from itertools import combinations

import sympy as sp

from ...research.free_records.box import cli
from ...source import check_chart
from .reach import matrices

CONTACTS = ((10, 11), (10, 13))


def longitudinal(chart, d, k):
    # Any 26 of the 27 oriented face boundaries span the cycle space here.
    c = sp.zeros(len(chart.seams), chart.faces - 1)
    for j, face in enumerate(chart.curl[:-1]):
        for i, sign in face.items():
            c[i, j] = sign
    assert d.rank() + c.cols == c.rows == 105 and (d * c).is_zero_matrix
    static = sp.eye(c.rows) - c * (c.T * c).inv() * c.T
    assert (static * k).is_zero_matrix and d * static == d
    return static


def margins(values):
    """Minimum shift per unit transfer from each sharp site, allowing mixtures."""
    result = []
    for i, value in enumerate(values):
        others = values[:i] + values[i + 1 :]
        result.append(max(0, value - max(others), min(others) - value))
    return tuple(result)


def read(mounted=False):
    info = check_chart(mounted)
    chart, d, k, _ = matrices()
    static = longitudinal(chart, d, k)
    a, b = (chart.index[p] for p in CONTACTS)
    rows = range(len(chart.seams))
    circuits = [r for r in rows if k[r, r]]
    bridges = [r for r in rows if r not in circuits]
    assert len(circuits) == 101 and len(bridges) == chart.bridges == 4
    offsets = [(sp.S.Zero, 3 * static[r, a], 3 * static[r, b]) for r in rows]
    assert all(len(set(offsets[r])) == 3 for r in circuits)
    assert all(not any(offsets[r]) for r in bridges)
    cross = sum(1 for r in circuits for s in circuits if r != s and static[r, s])
    assert cross == 10100
    remote = [
        r
        for r in circuits
        if not set(chart.seams[r]) & {10, 11, 13} and not k[r, a] and not k[r, b]
    ]
    assert len(remote) == 78
    margin = [margins(v) for v in offsets]
    gap = [min(abs(u - v) for u, v in combinations(row, 2)) for row in offsets]
    best = max(remote, key=gap.__getitem__)
    worst = min(remote, key=gap.__getitem__)
    sharp = max(remote, key=lambda r: (margin[r][0], chart.seams[r]))
    centre_extreme = sum(1 for r in remote if margin[r][0])
    assert centre_extreme == 17
    # For sharp 10 and opposite signs a complete departure can be invisible.
    _, x, y = offsets[best]
    p = y / (y - x)
    assert 0 < p < 1 and p * x + (1 - p) * y == 0
    floor = min(margin[sharp][0], *margin[best][1:])
    assert floor > sp.Rational(4326, 100000)

    def receiver(r):
        return dict(
            seam=list(chart.seams[r]),
            offsets=list(map(str, offsets[r])),
            k=list(map(str, (k[r, a], k[r, b]))),
            min_gap=str(gap[r]),
            sharp_margins=list(map(str, margin[r])),
        )

    return dict(
        manifest=info["manifest_sha256"],
        archive=info["archive_sha256"],
        contacts=list(map(list, CONTACTS)),
        ordered_nonzero_cross=cross,
        distinct_off_contact=len(circuits) - 2,
        remote=len(remote),
        remote_centre_extreme=centre_extreme,
        bridges=[list(chart.seams[r]) for r in bridges],
        two_meter_margin=str(floor),
        controls=[receiver(chart.index[e]) for e in ((6, 20), (0, 3), (0, 16))],
        widest=receiver(best),
        narrowest=receiver(worst),
        strongest_centre=receiver(sharp),
        invisible_mix_at_widest=list(map(str, (0, p, 1 - p))),
    )


if __name__ == "__main__":
    cli(read, __file__)
