"""Exact extent of motion at a fixed full position law for sharp launches."""

import json

import numpy as np
from flint import acb, arb, arb_mat, ctx

from . import axis_words as w


def apply(rows, ops):
    for wait, steps in ops:
        rows = [[phase * z for z in row] for phase, row in zip(wait, rows, strict=True)]
        for gate in steps:
            rows = [
                [a * x + b * y for x, y in zip(row, rows[j], strict=True)]
                for row, (j, a, b) in zip(rows, gate, strict=True)
            ]
    return rows


def boxes():
    _, s, start, labels = w.apparatus()
    ops = list(w.probe_rank.updates(s))
    rows = [[acb(int(x)) for x in row.real] for row in start[:, :10]]
    place = [list(np.flatnonzero(mask)) for mask in (labels == 1).T]

    def position(x):
        return arb_mat(
            [
                [sum(abs(x[i][j]) ** 2 for i in seat) for seat in place]
                for j in range(10)
            ]
        )

    for _ in range(19):
        rows = apply(rows, ops)
    first = position(rows)
    after = position(apply(rows, ops))
    # The common oblique frame follows from the calibrated colour Gram.
    g = 1 / arb(5).sqrt()
    gram = arb_mat([[1, g, g], [g, 1, -g], [g, -g, 1]])
    coords = arb_mat(
        [[0, 0, 0], [1, 0, 0], [1, 1, 0], [2, 1, 0], [2, 1, 1], [3, 1, 1], [1, 1, -1]]
    )
    means = after * coords
    joint = arb_mat([first.tolist()[i] + means.tolist()[i] for i in range(10)])
    assert not joint.det().contains(0)
    dual = arb_mat(joint.inv().tolist()[7:]).transpose()
    squared = dual * gram.inv() * dual.transpose()
    norms = [squared[i, i].sqrt() for i in range(10)]
    radii = [1 / (10 * y) for y in norms]
    limiting = min(range(10), key=lambda i: float(radii[i]))
    assert all(i == limiting or v > radii[limiting] for i, v in enumerate(radii))
    # Test one common nonzero displacement along each unit oblique arm.
    shifts = []
    for k in range(3):
        for sign in (1, -1):
            mix = arb_mat([[arb(1) / 10 + sign * dual[i, k] / 1000 for i in range(10)]])
            assert all(x > 0 for x in mix.tolist()[0])
            receipt = mix * joint
            assert all(
                (
                    receipt[0, i]
                    - sum(joint[j, i] for j in range(10)) / 10
                    - arb(sign * int(i == 7 + k)) / 1000
                ).contains(0)
                for i in range(10)
            )
            assert max(x.rad() for x in receipt.tolist()[0]) < arb("1e-30")
            shifts.append([float(y) for y in mix.tolist()[0]])
    radius = radii[limiting]
    assert radius > arb(".00104324496") and radius < arb(".00104324497")
    return {
        "joint_det": float(joint.det()),
        "limiting_word_zero_based": limiting,
        "facets": [float(r) for r in radii],
        "radius_interval": [0.00104324496, 0.00104324497],
        "six_recipes": shifts,
        "first_position_law": [
            float(sum(first[i, j] for i in range(10)) / 10) for j in range(7)
        ],
    }


def make():
    with ctx.workprec(384):
        return {
            "source": w.apparatus()[0],
            "scope": "Sharp neutral releases mixed classically. The certified ball is centred at the equal mixture, for the next mean at 60 conditional on exactly fixing the distribution comparison at 57 on separate copies. Recipes rounded for display. The proof uses unrounded solutions.",
            **boxes(),
        }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
