"""Three disjoint trine sources. Deliver one chosen sign per source to a single observer."""

from dataclasses import replace
from itertools import pairwise
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE.parent / "acquire.py"))
A, D = T["A"], T["D"]

# For each facing pair, list U and V, both alternative outlet routes, then
# the common tail through the observer. Physical addresses refer to one
# complete Level 4 sphere and the common interior of the two Level 202 mounts.
WHOLE = (
    (
        1566,
        1563,
        (1565, 1540, 1543, 1536, 2049),
        (1546, 1551, 1548, 2067, 2076, 2053),
        (2054, 2051, 1028),
    ),
    (
        22,
        21,
        (17, 1032, 1039, 1036, 1049),
        (26, 31, 24, 3, 6, 5),
        (1026, 1031, 1028),
    ),
    (
        1074,
        77,
        (1085, 1086, 1083, 1066, 1133, 1144, 1151),
        (78, 73, 1072, 1121, 1126, 1125),
        (1148, 1139, 1044, 1047, 1042, 1053, 1028),
    ),
)
COLLAR = (
    (
        32674422,
        32674421,
        (32674417, 32674320, 32674327, 32674322, 32674333),
        (32674426, 32674431, 32674428, 32674405, 32674314, 32674331),
        (32674334, 32674329, 32674306),
    ),
    (
        33363970,
        33360901,
        (
            33363993,
            33363998,
            33363997,
            33363972,
            33358339,
            33358342,
            33358337,
            32670720,
            32676865,
        ),
        (33360902, 33360897),
        (32674304, 32674311, 32674306),
    ),
    (
        32676968,
        32676905,
        (32676945, 32676950, 32676949, 32676954, 32676939, 32676980, 32676983),
        (32676910, 32676907, 32676972, 32676985, 32676990, 32676989),
        (32676978, 32676885, 32676890, 32676895, 32676892, 32676869, 32674306),
    ),
)


def layout(width, sense):
    assert (width, sense) in A["MOUNTS"]
    a, ids = A["mesh"](width, sense)
    paths = WHOLE if width == 4 else COLLAR
    root = paths[0][-1][-1]
    incoming = A["doors"](a, ids, root)
    assert incoming == tuple(tail[-2] for _, _, _, _, tail in paths)

    def other(u, v):
        return A["receivers"](a, ids, u, v)

    parent = {root: incoming[0]}
    cells = []
    depths = []
    for i, (u, v, left, right, tail) in enumerate(paths):
        x, eu = other(u, v)
        y, g = other(v, u)
        assert u % 2 == 0 and (x, y) == (left[0], right[0]) and tail[-1] == root
        cu = other(eu, u)[int(i == 1)]
        cell = dict(u=u, v=v, x=x, y=y, g=g, eu=eu, cu=cu)
        for k, r in enumerate(other(g, v)):
            e, blank = other(r, g)
            cell[f"r{k}"] = r
            cell[f"e{k}"] = e
            cell[f"k{k}"] = blank
            cell[f"c{k}"] = other(e, r)[0]
        cells.append(cell)

        for path in (left + tail[:1], right + tail[:1], tail):
            for s, t in pairwise(path):
                assert s not in parent
                parent[s] = t
        # U first issues in lane zero. V starts one service lane later.
        depths.append((len(left + tail) - 1, len(right + tail)))
    assert max(*depths[0], *depths[1]) < min(depths[2])

    # The first two branches have both delivered when the observer can pay.
    # Each return reaches a relay whose next door pays a vacant neighbour.
    ends = {other(s, root)[0] for s in incoming[:2]}
    private = {c[k] for c in cells for k in D["template"]()}
    sites = private | set(parent) | ends
    assert len(sites) == 39 + len(parent) + 2
    assert sites.isdisjoint((-1, A["physical"](a, 0), A["physical"](a, a.bea)))
    chart = {
        str(u): [
            [A["physical"](a, int(i)) for i in side[ids[u]]]
            for side in (a.near, a.priority)
        ]
        for u in sites
    }
    stock, hand, mask = map(np.zeros_like, (a.stock, a.hand, a.mask))
    for cell in cells:
        for k, (target, m, n) in D["template"]().items():
            u = cell[k]
            hand[ids[u]] = chart[str(u)][0].index(cell[target])
            stock[ids[u]] = n
            mask[ids[u]] = m
    for u, v in parent.items():
        hand[ids[u]] = chart[str(u)][0].index(v)
        stock[ids[u]] = int(u != root)
    opening = replace(
        a, stock=stock, hand=hand, mask=mask, sources=np.flatnonzero(mask).tolist()
    )
    return opening, ids, cells, chart, parent, root
