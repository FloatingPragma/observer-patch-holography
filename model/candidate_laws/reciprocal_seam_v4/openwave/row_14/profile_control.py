"""Stationary comparison with uniform occupied labels and the same vacancy symmetry."""

from itertools import combinations

import numpy as np

from ..row_13 import mobile_nine as neutral

s = neutral.s
UNIT = 10**9


def words(name):
    # The minority weak label is U on N and L on P.
    rows = []
    for weak in combinations(range(9), 3):
        for only in weak:
            rows.append(
                [
                    1 if i not in weak else 4 if ((i == only) == (name == "N")) else 5
                    for i in range(9)
                ]
            )
    return np.asarray(rows)


def tag_rank():
    signs = s.p.e.projection()[0]
    p = np.eye(5)
    for j in (0, 2, 4):
        p = p @ (np.eye(5) + signs[j]) / 2
    assert np.linalg.norm(p - p.T) < 1e-12
    assert np.linalg.norm(p @ p - p) < 1e-12
    assert abs(np.trace(p) - 1) < 1e-12
    return 1


def trial(name):
    rows = words(name)
    charge = np.asarray(neutral.m.Q)[rows]
    layout = ((rows.reshape(-1, 3, 3) == 1).sum(2) == 2).all(1)
    passing = tag_rank()
    n = len(rows)
    assert len(set(map(tuple, rows))) == n == 252
    assert np.all(charge.sum(1) == (0 if name == "N" else 3))
    panels = []
    for vacancy in range(10):
        # Condition only for this diagnostic. For unconditional reports average
        # all ten blocks, giving zero score to every excluded centre or tag.
        occupied = np.delete(np.arange(10), vacancy)
        dist = abs(occupied - occupied[4])
        shells = np.stack([charge[:, dist == k].sum(1) for k in range(6)], axis=1)
        panels.append(
            dict(
                vacancy=vacancy,
                centre=int(occupied[4]),
                all_thirds=(5 * shells.sum(0)).tolist(),
                tag_thirds=(passing * shells[layout].sum(0)).tolist(),
            )
        )
    # A successful centre change requires V at its destination. Those
    # incident rows have no coherence with a second copy of that same V.
    incoming = 0 if name == "N" else -3
    before = incoming + charge[:, :4].sum(1)
    after = before + charge[:, 4]
    g = np.pi / 4
    omega = np.hypot(g, (before**2 - after**2) / 216)
    swap = (g * np.sin(omega) / omega) ** 2
    joint_each_way = passing * swap[layout].sum() / (10 * 5 * n)
    return dict(
        dimension=10 * 5 * n // (2 if name == "N" else 3),
        denominator_per_vacancy=5 * n,
        layout_per_vacancy=5 * int(layout.sum()),
        tag_per_vacancy=passing * int(layout.sum()),
        panels=panels,
        tag_cross_each_direction=round(float(joint_each_way) * UNIT),
    )


def read(mounted=False):
    chart = s.wiring(mounted)
    route = neutral.m.route(11, mounted)
    assert route["holders"][1:] == chart["holders"]
    return dict(
        **chart, companion=route["holders"][0], unit=UNIT, N=trial("N"), P=trial("P")
    )


if __name__ == "__main__":
    s.p.e.cli(read, __file__)
