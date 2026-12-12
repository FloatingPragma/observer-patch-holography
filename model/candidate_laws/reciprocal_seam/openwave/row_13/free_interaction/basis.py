"""Calibrate all rectangular pair interactions on nine fixed holders."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import sys

import networkx as nx
import numpy as np
import sympy as sp

from ....electric import repair_terms, swap_term
from ..common_motion import move
from ..uniform_release import measure as delivery
from ..uniform_source import measure as source

HERE = Path(__file__).resolve().parent
TAGS = delivery.END[:-1]
GROUPS = (
    ((6, 20, 7), (10, 11, 36), (37, 39, 78)),
    ((6, 10, 37), (20, 11, 39), (7, 36, 78)),
    ((6, 11, 78), (20, 36, 37), (7, 10, 39)),
)
CONTROL = (6, 10, 7, 36)
COLUMNS = list(combinations(sorted(TAGS), 2))
S = 10**12


def rect(t):
    i, j, k, z = t
    v = [0] * 36
    for a, b in product((i, j), (k, z)):
        v[COLUMNS.index(tuple(sorted((a, b))))] = 1 if (a == i) == (b == k) else -1
    return v


def menu(groups):
    return [
        (*x, *y)
        for g, h in combinations(groups, 2)
        for x, y in product(combinations(g, 2), combinations(h, 2))
    ]


def basis():
    entries = [(k, t) for k, groups in enumerate(GROUPS) for t in menu(groups)]
    assert len(entries) == 81 and (1, CONTROL) in entries
    entries.sort(key=lambda z: z[1] != CONTROL)
    M = sp.Matrix([rect(t) for _, t in entries])
    # Fixed after greedy unit-pivot exchanges starting from rref().
    # Every other rectangle is an INTEGER combination of these readings.
    picked = [
        0,
        1,
        2,
        4,
        6,
        12,
        11,
        13,
        14,
        21,
        26,
        24,
        23,
        28,
        30,
        31,
        32,
        37,
        39,
        41,
        58,
        46,
        49,
        54,
        76,
        59,
        63,
    ]
    A = M[picked, :]
    back = A.T * (A * A.T).inv()
    # Column space of A^T is exactly the space of arrays with zero row sums.
    U = sp.Matrix([[int(x in e) for x in sorted(TAGS)] for e in COLUMNS])
    assert U.rank() == 9 and A * U == sp.zeros(27, 9)
    assert A * back == sp.eye(27)
    assert back * A == sp.eye(36) - U * (U.T * U).inv() * U.T
    all_rect = sp.Matrix(
        [rect(a + b) for a, b in combinations(COLUMNS, 2) if not set(a) & set(b)]
    )
    assert all_rect.rows == 378 and all_rect * back * A == all_rect

    assert all(z.is_integer for z in all_rect * back)

    def ampl(M):
        return str(max(sum(map(abs, M.row(i))) for i in range(M.rows)))

    return [entries[i] for i in picked], back, ampl(back), ampl(all_rect * back)


def inputs(g, c, m):
    # Use the production columns directly instead of a separate Collider checkout.
    def arm(t):
        x = dict(left=t.left, right=t.right, changeThirds=t.flux)
        if t.collar:
            x.update(
                coin=t.collar[0],
                collar=t.collar[1],
                amplitudeHalves=int(2 * t.amplitude),
            )
        return x

    law = dict(
        repair={6: {0: list(map(arm, repair_terms(6, 0)))}},
        exchange=[[[arm(swap_term(i, j))] for j in range(7)] for i in range(7)],
    )
    s = source.Direct(g, m, law, source.HOST, (0, 9))
    src = source.build(s)
    tree = source.spanning(s)
    assert nx.utils.graphs_equal(tree, delivery.opening_tree(g))
    paths = tuple(delivery.columns(g, tree, t) for t in (delivery.OLD, delivery.END))
    pre = json.loads((HERE.parent / "gradient_release/impulses.json").read_bytes())
    post = json.loads((HERE.parent / "uniform_release/word.json").read_bytes())
    assert tuple(post["addresses"]) == delivery.END
    program = np.array(pre["impulses"]) @ c.C.T, np.array(post["post"]) @ c.C.T
    return (s, src, tree), paths, program


def run(mounted=False):
    data, g = move.support.source(mounted)
    c = move.chart(g, mounted)
    m = delivery.Meter(g)
    controls = inputs(g, c, m)
    layouts = []
    for groups in GROUPS:
        s = sum(groups, ()) + (9,)
        assert sorted(s) == sorted(delivery.END)
        r = delivery.conditioned(g, c, m, controls[0], s, 0, *controls[1:])
        layouts.append(
            dict(
                groups=[list(t) for t in groups],
                radius=r["uniform_residual_upper"],
                words=r["native_words_per_collar"],
                work=r["decimal"],
            )
        )
    radius = max(F(v["radius"]) for v in layouts)
    assert radius < F(1, 200)
    matches, back, g1, g2 = basis()
    h = sp.Matrix([int(m.exact[a, b]) for a, b in COLUMNS]) / m.den
    readings = []
    for k, t in matches:
        i, j, a, b = t
        value = (sp.Matrix([rect(t)]) * h)[0]
        assert abs(value) < 1
        readings.append(
            dict(
                layout=k,
                pairs=list(t),
                M=str(value),
                phase=round(float(-value * 16 / 54), 11),
            )
        )
    meas = sp.Matrix([sp.Rational(v["M"]) for v in readings])
    coeff = back * meas
    assert sum(coeff[i] for i, e in enumerate(COLUMNS) if 6 in e) == 0
    r2 = radius**2 / 36
    # One phase error per release ratio comes from two initial and two final quadratures.
    assert all(rect(t)[COLUMNS.index((6, 7))] == 0 for t in menu(GROUPS[0]))
    shift = F(-16, 6 * 50)
    ck = readings[0]
    assert tuple(ck["pairs"]) == CONTROL
    return dict(
        release=data["release"],
        manifest_sha256=data["level1_manifest_sha256"],
        archive_sha256=data["sphere_sha256"],
        port=9,
        unit=S,
        sha256={
            name: sha256((HERE.parent / name).read_bytes()).hexdigest()
            for name in [
                "gradient_release/impulses.json",
                "uniform_release/word.json",
                "uniform_source/readings.json",
            ]
        },
        layouts=layouts,
        rank=len(matches),
        counts=[Counter(k for k, _ in matches)[i] for i in range(3)],
        readings=readings,
        canonical_gain=g1,
        all_rectangles_gain=g2,
        mode_phase_upper=-(-20 * r2 * S // 1),
        visibility_lower=int((1 - 8 * r2) * S),
        control=dict(
            phase_shift=str(shift),
            with_interaction=round(ck["phase"] + float(shift), 10),
            canonical_6_7=str(coeff[COLUMNS.index((6, 7))]),
        ),
    )


if __name__ == "__main__":
    x = run("--archive" in sys.argv)
    p = HERE / "basis.json"
    if "--write" in sys.argv:
        p.write_text(json.dumps(x, indent=2) + "\n")
    assert json.loads(p.read_bytes()) == x
    print(
        x["layouts"],
        x["canonical_gain"],
        x["all_rectangles_gain"],
        x["mode_phase_upper"],
        x["control"],
    )
