"""Independent H,Y probe after two balanced eight-home transports on World fork 204."""

import json
from functools import cache
from itertools import pairwise
from math import atan2, log, pi, sqrt

import numpy as np
from scipy.linalg import expm

from ..scatter import load, path, radii

N = 1 << 30
SEED = 202612171411
EPS = sqrt(log(2 * 200 / 1e-6) / (2 * N))
H, Y = path.H, path.Y
HOMES = path.HOMES + (H, Y)
BRIDGE = (path.T, H)
HY = (H, Y)
EDGES = path.EDGES + (BRIDGE, HY)
PRIORITY = (28, 27, 31, 19, 20, 3, 1, 12, 31)
ORDER = tuple(sorted(range(len(EDGES)), key=PRIORITY.__getitem__))
FIELDS = (0, 0, 0, 0, 1, 0, -1, -2, -1)
CLEAR = (
    (558, 553),
    (Y, 558),
    (582, 583),
    (549, 582),
    (557, 549),
    (582, 588),
    (549, 582),
)
K = pi / 4
SOURCES = ("centre", "plus", "minus")
CHECK = ((0, 0), (0, 1), (0, -1), (1, 0), (-1, 0), (1, -1))
close = load.check


@cache
def prepare():
    reg = load.stock()
    s = path.p.survey
    data = json.loads((s.HERE / "sites.json").read_bytes())
    offset = data["base"] - path.p.BASE
    rows = {r[0] + offset: r for r in data["rows"]}

    def edge(i, j):
        a, b = rows[i], rows[j]
        rank = s.lens.links(a)[j - offset]
        field = a[5][a[2].index(j - offset)]
        assert rank and s.lens.links(b)[i - offset] == rank
        assert b[5][b[2].index(i - offset)] == -field
        return rank, field

    assert tuple(edge(i, j)[0] for i, j in EDGES) == PRIORITY
    assert edge(Y, 557) == (33, -1) and edge(557, 549) == (29, 0)
    vacancy = {553, 583, 588}
    for seat in set(sum(CLEAR, ())) - {Y}:
        row = rows[seat]
        q = path.p.law.Q[row[4]] + sum(e for e in row[5] if e != -128)
        assert bytes.fromhex(row[3])[1] == q == int(seat not in vacancy)
    # Y holds the positive label after the registered HY restoration.
    links = {}
    receipt = []
    p = reg["stock_then_HY_probability"]
    for i, j in CLEAR:
        assert i not in vacancy and j in vacancy
        rank, field = edge(i, j)
        f = links.get((i, j), field)
        for label in (1, 2, 3):
            sec = path.p.law.Sector([(i, j)], {i: label, j: 0}, [f])
            assert sec.fluxes[1] == (f - 1,)
            assert dict(zip(sec.owners, sec.words[1], strict=True)) == {i: 0, j: label}
            chance = float(abs(sec.evolve(2)[1]) ** 2)
            if label == 1:
                success = chance
            close(chance, success)
        links[i, j] = f - 1
        vacancy.remove(j)
        vacancy.add(i)
        p *= success
        receipt.append([i, j, rank, f, f - 1, success])
    assert vacancy == {Y, 557, 549} and links[557, 549] == -1
    return {**reg, "clear": receipt, "stock_one_pass": p, "fields_ten": list(FIELDS)}


@cache
def hardware():
    # All edges participate. Order is fixed by the reciprocal priorities.
    sector = path.p.law.Sector(
        [EDGES[i] for i in ORDER],
        {h: 4 * int(h in (path.D, H)) for h in HOMES},
        [FIELDS[i] for i in ORDER],
    )
    assert len(sector.words) == 45
    occ = np.array(
        [[w[sector.owners.index(h)] // 4 for h in HOMES] for w in sector.words]
    )
    close(sector.electric, 7 / 108)
    base = np.diag(sector.electric)
    h = [(sector._generator([ORDER.index(i)]) - base) / K for i in range(9)]
    gates = [expm(-1j * K * a) for a in h]
    periods = {}
    for joined in (False, True):
        u = np.eye(len(occ))
        cost = 0
        for layer in sector.layers:
            indices = [j for j in layer if joined or EDGES[ORDER[j]] != BRIDGE]
            if not indices:
                continue
            gen = sector._generator(indices)
            cost = cost + u.conj().T @ (gen - base) @ u / K
            u = expm(-1j * gen) @ u
        periods[joined] = (u, cost)
    close(
        sector.evolve(2 * len(sector.layers)), periods[True][0] @ periods[True][0][:, 0]
    )
    return occ, gates, periods, sum(h[i] for i in (0, 2, 4, 6)), sector.layers


@cache
def analyzer(axis):
    # Only the one-neutral block contributes. Total zero and two retain
    # those counts through the analyzer and score zero.
    sites = (H, Y, 557, 549)
    edges = list(pairwise(sites))
    sec = path.p.law.Sector(edges, {i: 4 * int(i == H) for i in sites}, [-1, -1, -1])
    pos = [
        next(i for i, w in enumerate(sec.words) if w[sec.owners.index(h)] == 4)
        for h in sites
    ]
    u = np.eye(4)
    seq, plus, minus = path.sky.analysis(0, axis)
    for j in seq:
        gate = expm(-1j * sec._generator([j]))
        u = gate[np.ix_(pos, pos)] @ u
    p, m = (u[hits, :2] for hits in (plus, minus))
    close(p.conj().T @ p - m.conj().T @ m, path.sky.PAULI["XYZ".index(axis)])
    return p, m


def read(v, axis):
    occ = hardware()[0]
    arms = np.stack([(occ[:, j, None] * occ[:, :8]).T @ v for j in (8, 9)])
    n = occ[:, 8:].sum(axis=1)
    both = (n == 2) @ abs(v) ** 2
    empty = (n == 0) @ abs(v) ** 2
    yes, no = [
        np.sum(abs(np.einsum("ij,jkl->ikl", a, arms)) ** 2, axis=(0, 1))
        for a in analyzer(axis)
    ]
    out = np.stack([yes, no, both, empty], axis=1)
    close(out.sum(axis=1), 1)
    return out


def mean(v, a):
    return (v.conj() * (a @ v)).sum(axis=0).real


def responses(joined=True):
    occ, gates, periods, price, _ = hardware()
    u, cost = periods[joined]
    arrivals = np.hstack([radii.register(name)[0] for name in SOURCES])
    start = occ[:, 8, None] * (occ[:, :8] @ arrivals)
    splits = [np.linalg.matrix_power(gates[8], j) @ start for j in (1, 3)]
    close(mean(start, price), np.tile([2, 2, 0], 3))
    readings = {}
    for n in (1, 2):
        for tag, v in enumerate(splits):
            z = np.linalg.matrix_power(u, n) @ v
            for axis in "XY":
                readings[n, tag, axis] = read(z, axis)
    forward = splits[0]
    first = u @ forward
    second = u @ ((1 - occ[:, 8, None]) * first)
    f1, f2 = (occ[:, 8] @ abs(v) ** 2 for v in (first, second))
    readings["stops"] = np.stack([f1, f2, 1 - f1 - f2], axis=1)
    readings["late"] = occ[:, 8] @ abs(u @ first) ** 2
    readings["price"] = mean(u @ first, price)
    readings["budget"] = mean(forward, cost) + mean(first, cost)
    return readings


def weights(u, t, side="plus"):
    row = np.zeros((3, 3))
    for j, p in ((0, 0.5 + u + t), (SOURCES.index(side), 0.5 + u - t)):
        assert 0 <= p <= 1
        row[j] = [p / 4, p / 4, (1 - p) / 2]
    return row.ravel()


def contrast(rows, n, axis):
    a, b = [rows[n, tag, axis] for tag in (0, 1)]
    return (a[:, 0] - a[:, 1] - b[:, 0] + b[:, 1]) / 2


def slopes(x):
    return np.array(
        [
            weights(0, 0) @ x,
            (weights(1 / 4, 0) - weights(-1 / 4, 0)) @ x * 2,
            (weights(0, 1 / 4) - weights(0, -1 / 4)) @ x * 2,
            (weights(0, 1 / 4, "minus") - weights(0, -1 / 4, "minus")) @ x * 2,
        ]
    )


def exact(rows):
    table = {
        f"{axis}{n}": slopes(contrast(rows, n, axis)) for axis in "XY" for n in (1, 2)
    }
    table.update(
        H1=slopes(rows["stops"][:, 0]),
        H2=slopes(rows["stops"][:, 1]),
        unmonitored=slopes(rows["late"]),
        source_after=slopes(rows["price"]),
        two_period_cost=slopes(rows["budget"]),
    )
    pooled = sum(rows[2, tag, "X"] for tag in (0, 1)) / 2
    table["unreversed_X2"] = slopes(pooled[:, 0] - pooled[:, 1])
    return {k: v.tolist() for k, v in table.items()}


def forecast(x1, x2):
    u = 8 * (x1 + 7 / 16)
    t = 128 / 3 * (x2 + 7 / 256) + u / 3
    return u, t, 9 / 64 + u / 32, 889 / 2048 + 3 * u / 256 - t / 64, -33 / 128 - u / 64


def trial(rows, rng, u, t, side):
    w = weights(u, t, side)
    data = {}

    def probe(n, axis):
        paired = []
        for tag in (0, 1):
            p = w @ rows[n, tag, axis]
            counts = rng.multinomial(N, np.clip(p, 0, 1))
            data[f"{axis}{n}_{tag}"] = counts.tolist()
            paired.append((int(counts[0]) - int(counts[1])) / N)
        return (paired[0] - paired[1]) / 2

    x1, x2 = probe(1, "X"), probe(2, "X")
    prediction = forecast(x1, x2)
    y1, y2 = probe(1, "Y"), probe(2, "Y")
    first, second, miss = rng.multinomial(N, np.clip(w @ rows["stops"], 0, 1))
    late = int(rng.binomial(N, w @ rows["late"]))
    residual = np.array(prediction) - [u, t, first / N, second / N, y2]
    if side == "plus":
        assert all(abs(residual) <= EPS * np.array([16, 91, 1.5, 2.5, 2.25]))
    return {
        "side": side,
        "u": u,
        "t": t,
        "quadratures": data,
        "signed": [x1, x2, y1, y2],
        "prediction": list(prediction),
        "first_second_miss": [int(first), int(second), int(miss)],
        "late_without_mark": late,
        "phase_advance": atan2(y2 * x1 - x2 * y1, x2 * x1 + y2 * y1),
        "residual": residual.tolist(),
    }


def run():
    reg = prepare()
    rows, off = responses(), responses(False)
    table, control = exact(rows), exact(off)
    close(table["X1"], [-7 / 16, 1 / 8, 0, 0])
    close(table["Y1"], [0, 0, 0, 0])
    close(table["X2"], [-7 / 256, -1 / 128, 3 / 128, -1 / 128])
    close(table["Y2"], [-33 / 128, -1 / 64, 0, 0])
    close(table["H1"], [9 / 64, 1 / 32, 0, 0])
    close(table["H2"], [889 / 2048, 3 / 256, -1 / 64, 1 / 1024])
    for key in ("X1", "X2", "Y1", "Y2", "H1", "H2"):
        close(np.array(control[key])[1:], 0)
    rng = np.random.default_rng(SEED)
    trials = [
        trial(rows, rng, a / 16, b / 16, side)
        for side, pairs in [("plus", CHECK), ("minus", ((0, 1), (0, -1)))]
        for a, b in pairs
    ]
    total = len(trials) * 10 * N
    return {
        "registration": reg,
        "seats": list(HOMES),
        "order": list(ORDER),
        "layers": [list(a) for a in hardware()[-1]],
        "seed": SEED,
        "N": N,
        "epsilon": EPS,
        "total_completed": total,
        "stock_retries": int(rng.negative_binomial(total, reg["stock_one_pass"])),
        "X_launch_retries": int(rng.negative_binomial(total, 0.5)),
        "tagged_H2_probabilities": rows["stops"].tolist(),
        "connected": table,
        "disconnected": control,
        "trials": trials,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
