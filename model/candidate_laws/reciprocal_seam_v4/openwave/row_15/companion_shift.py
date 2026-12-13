"""Duration comparisons compatible with each electric cut and each visit."""

from itertools import combinations

import numpy as np

from ..row_13 import escape as e
from ..row_13.work import swap

NEUTRAL = list(combinations(range(4), 2))
K = (np.eye(6) + np.ones((6, 6)) - np.eye(6)[::-1]) / 6


def sectors(data):
    """Rows by charge layout, columns by lexicographic pair of upper ranks."""
    w, stride, _, _ = data
    neutral = (w == 4) | (w == 0)
    layout = np.where(neutral, 0, w) @ stride
    rank = (w[neutral].reshape(-1, 4) == 4) @ [8, 4, 2, 1]
    groups = np.lexsort((-rank, layout)).reshape(-1, 6)
    assert groups.shape == (13860, 6)
    assert np.all(layout[groups] == layout[groups[:, :1]])
    assert np.all(rank[groups] == [12, 10, 9, 6, 5, 3])
    return groups


def check_inputs(v, floor, groups, w):
    # All 22 columns are sums over distinct sharp charge patterns. The 16
    # determinant controls have one pattern each, the six launches have 27.
    occupied = np.any(v != 0, axis=(1, 2))
    assert not np.any(occupied & floor)
    assert occupied.sum() == 162 and floor.sum() == 16
    assert np.max((occupied | floor)[groups].sum(1)) == 1
    for label in (0, 1):
        # Every adjacent rank of this species can occur on the fourth visit.
        mask = (w == label) if label else ((w == 0) | (w == 4))
        ranks = mask[:, :5].sum(1)[mask[:, 5] & mask[:, 6]]
        assert set(ranks) == set(range(5 if label else 3))


def samples(v, floor, d, data):
    # A input of each class and one separately prepared split. In columns
    # 2..5 only the last occupied seat and its vacant neighbour are varied.
    x = np.zeros((len(v), 5, 7), complex)
    x[:, :, :2] = v[:, :, [0, 3]]
    move = e.m.release.block(10, e.m.RATE, *data)[2]
    other = x[move, :, :2]
    for j, sign in [(2, 1), (4, -1)]:
        x[:, :, j : j + 2] = (x[:, :, :2] + sign * other) / np.sqrt(2)
    x[np.flatnonzero(floor)[0], :, 6] = d
    return x


def readings(x, groups):
    # Resolve electric layout only, then measure the signs on the neutral
    # seats. Sector probabilities from the symmetric and flip-odd projections.
    y = x[groups]
    norm = np.linalg.norm(x.reshape(-1, 7), axis=0) ** 2
    np.testing.assert_allclose(norm, 1, rtol=0, atol=1e-12)
    one = np.sum(abs(y.sum(1)) ** 2, axis=(0, 1)) / 6
    third = np.sum(abs(y - y[:, ::-1]) ** 2, axis=(0, 1, 2)) / 4
    weights = np.column_stack((1 - third - one, third, one))
    mean = third / 3 + one
    return dict(
        weights=weights.tolist(),
        odd=((1 - mean) / 2).tolist(),
        stationary_radians_per_sweep=(52 / 27 + np.pi / 4 * (34 / 3 - mean)).tolist(),
    )


def read(mounted=False):
    chart = e.m.route(12, mounted)
    assert chart["layers"] == [[8, 4, 0], [9, 3, 7, 1], [6, 10, 2], [5]]
    data, spaces, ids = e.m.sector(12)
    groups = sectors(data)
    v, price, _, floor = e.setup(data, spaces, ids)
    check_inputs(v, floor, groups, data[0])
    swaps, d = e.projection()
    x = samples(v, floor, d, data)
    turns = [(np.eye(5) + a - 1j * (np.eye(5) - a)) / 2 for a in swaps]
    phase = np.exp(-1j * price / 108)[:, None, None]
    stops = [dict(count=0, **readings(x, groups))]
    raw = np.zeros(7)
    for count, layer in enumerate(chart["layers"], start=1):
        # Fresh copies stopped before each visit, without the calibration.
        raw += price @ np.sum(abs(x) ** 2, axis=1) / 108
        for k in layer:
            delta = x - swap(data[0], x, k, swaps)
            raw += np.pi / 8 * np.sum(abs(delta) ** 2, axis=(0, 1))
        x *= phase
        for k in layer:
            e.m.gate(k, data, turns)(x)
        r = readings(x, groups)
        np.testing.assert_allclose(
            r["weights"], stops[0]["weights"], rtol=0, atol=1e-12
        )
    stops.append(dict(count=4, **r))
    return dict(
        release="20261203-electric-seams-v1",
        manifest_sha256=e.m.source(mounted)[0]["manifest_sha256"],
        **chart,
        charge_layouts=len(groups),
        columns=["N_A", "P_A", "N_A+", "P_A+", "N_A-", "P_A-", "split_0"],
        eigenvalues=[0, 1 / 3, 1],
        raw_first_sweep=raw.tolist(),
        readings=stops,
    )


if __name__ == "__main__":
    e.cli(read, __file__)
