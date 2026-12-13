"""Full-sweep invariants jointly readable with a binary endpoint charge."""

from fractions import Fraction as F
from itertools import combinations
from math import hypot, sin, pi

import numpy as np

from . import escape as e
from ..row_15 import companion_shift as c

ROOT = "CNCNCNCNCLCL"
PATHS = ((0, 2), (7, 5), (8, 10, 6, 4, 2))


def isolated(x):
    same = [
        a + str(x[: i + 1].count(a))
        for i, (a, b) in enumerate(zip(x, x[1:]))
        if a == b and a != "L"
    ]
    assert len(same) <= 1
    return same[0] if same else None


def certificate():
    assert isolated(ROOT) is None
    markers = {}
    paths = []
    for path in PATHS:
        x = ROOT
        rows = []
        for i in path:
            assert x[i] != x[i + 1]
            x = x[:i] + x[i : i + 2][::-1] + x[i + 2 :]
            pair = isolated(x)
            rows.append(dict(edge=i, layout=x, isolated=pair))
            if pair:
                markers[pair] = x
        paths.append(rows)
    assert sorted(markers) == ["C1", "C2", "C3", "C4", "C5", "N1", "N2", "N3"]
    return paths


def prefix(layouts, order):
    # From left charges through i reconstruct the new projectors for i+1.
    # Use the opposite order if i+1 would visit its right neighbour first.
    rows = []
    for i in range(10):
        direction = 1 if order[i] < order[i + 1] else -1
        known = layouts[:, : i + 1]
        d = layouts[:, i + 1] - layouts[:, i]
        # Prefix plus nonzero change determines the extended prefix uniquely.
        # The unseparated cases have just one further value by complement.
        x = np.unique(np.column_stack((known, d)), axis=0)
        rows.append(
            dict(
                cut=i,
                direction=direction,
                new=len(x),
                transfers=int((x[:, -1] != 0).sum()),
            )
        )
    assert rows[-1]["new"] == len(layouts) == 13860
    return rows


def binary(order):
    # Alternative letters B represent either L or N. R_j interchanges
    # B_j and C_{j+1}. Put the prospective B,B contact before that hop.
    r = "CB" * 6
    turns = []
    for j in range(5):
        k = 2 * j + 1
        y = r[:k] + "CB" + r[k + 2 :]
        same = [i for i in range(11) if y[i] == y[i + 1]]
        assert same == [k - 1, k + 1]
        turns.append(
            dict(
                edge=k,
                layout=y,
                direction=1 if order[k + 1] < order[k] else -1,
            )
        )
    # Sharp layout readout. At alternating r, all contacts are
    # unlike. The declining sequence is a product of scalar stay rates.
    sweep = sorted(range(11), key=order.__getitem__)
    roots = []
    for where in combinations(range(6), 2):
        v = [q for j in range(6) for q in (1, -3 if j in where else 0)]
        prefix = [1.0]
        differences = []
        for k in sweep:
            a = sum(v[: k + 1])
            b = a - v[k] + v[k + 1]
            d = abs(b * b - a * a)
            assert (d % 2 == 0) == (k // 2 in where)
            differences.append(d)
            w = hypot(pi / 4, d / 216)
            prefix.append(prefix[-1] * (1 - ((pi / 4) * sin(w) / w) ** 2))
        roots.append(dict(lower=list(where), delta=differences, stay=prefix))
    assert len({tuple(t["delta"]) for t in roots}) == 15
    lookup = [
        (max(abs(a - b) for a, b in zip(s["stay"], t["stay"])), s["lower"], t["lower"])
        for s, t in combinations(roots, 2)
    ]
    return dict(
        steps=turns, order=sweep, alternating=roots, minimum_separation=min(lookup)[0]
    )


def one_setting(alternating):
    # The first four serialized contacts. Transferring at 4 leaves all
    # incident labels and the prefix charge at 9 intact.
    assert alternating["order"][:4] == [8, 4, 0, 9]
    rates = []
    for row in alternating["alternating"]:
        p = row["stay"]
        rates.append(p[1] * (1 - p[2] / p[1]) * (p[3] / p[2]) * (1 - p[4] / p[3]))
    return dict(
        no_crossing=[8, 0],
        crossing=[4, 9],
        rates=rates,
        separation=float(min(np.diff(sorted(rates)))),
    )


def branch_floor():
    # Prefix charges lie in [-6,6] before and after a hop.
    w2 = F(31416, 40000) ** 2 + F(36, 216) ** 2
    assert w2 < 1
    low = (F(31415, 40000) * (1 - w2 / 6)) ** 2
    assert low > F(12, 25)
    # sin(w)/w decreases. At zero detuning g=pi/4 gives T=1/2.
    return F(12, 25)


def contrast(data, v, price, layers):
    # Q: is the rightmost occupied report negative? Record every attempt.
    w = data[0]
    last = 11 - (w[:, ::-1] > 0).argmax(1)
    accept = w[np.arange(len(w)), last] == 5
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in e.m.colour()]
    z = v.copy()
    h = np.exp(-1j * price / 108)[:, None, None]

    def rates():
        return (abs(z[accept]) ** 2).sum((0, 1)).tolist()

    before = rates()
    for layer in layers:
        z *= h
        for k in layer:
            e.m.gate(k, data, turns)(z)
    return [before, rates()]


def read(mounted=False):
    chart = e.m.route(12, mounted)
    layers = chart["layers"]
    assert sorted(sum(layers, [])) == list(range(11))
    order = [sum(layers, []).index(i) for i in range(11)]
    assert all(a != b for a, b in zip(order, order[1:]))
    data, spaces, ids = e.m.sector(12)
    groups = c.sectors(data)
    w, _, _, cuts = data
    layouts = np.asarray(e.m.Q)[w[groups[:, 0]]]
    assert np.max(abs(cuts)) == 6
    v, price, _, floor = e.setup(data, spaces, ids)
    c.check_inputs(v, floor, groups, w)
    left = binary(order)
    return dict(
        release="20261203-electric-seams-v1",
        manifest_sha256=e.m.source(mounted)[0]["manifest_sha256"],
        **chart,
        left=prefix(layouts, order),
        right=prefix(layouts[:, ::-1], order[::-1]),
        binary_left=left,
        short_control=one_setting(left),
        binary_right=binary(order[::-1]),
        root=ROOT,
        visits=certificate(),
        minimum_branch_probability=str(branch_floor() ** 11),
        launch_columns=["N_A", "N_B", "N_C", "P_A", "P_B", "P_C"],
        negative_last_occupied=contrast(data, v, price, layers),
    )


if __name__ == "__main__":
    e.cli(read, __file__)
