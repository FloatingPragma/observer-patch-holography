"""Three-site charge calibration and two visitors' electric work on separate copies."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ....electric import CHARGE_THIRDS as Q, repair_terms, swap_term

HERE = Path(__file__).parent
NAME = "level4-seed2026120113.npz"
CHART = HERE.parents[2] / "runs" / NAME
ROOT = Path(
    "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"
)
MANIFEST = "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6"
DIGEST = "bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593"
SITES = (481, 483, 482)
CUTS = [(481, 483), (483, 482)]
WORDS = [(5, 4, 4), (4, 5, 4), (4, 4, 5), (0, 6, 4), (4, 6, 0)]
RISES = [0.03, 0.04, 0.05, 0.1, 0.3, 0.5, 0.75, 1, 1.5, 2, 2.5]
HORIZON = 1024
UNIT = 10**13


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def graph(level):
    with np.load(CHART.parent / f"level{level}-seed2026120113.npz") as data:
        n, r = data["neighbors"], data["primary_rows"]
        edges = nx.Graph(
            (int(i), int(n[i, u])) for i, u in zip(*np.where(r[:, 4:7] >> 4 != 3))
        )
    bridges = nx.Graph(nx.bridges(edges))
    candidates = []
    for c in bridges:
        if edges.degree(c) != 3:
            continue
        v = sorted(i for i in bridges[c] if edges.degree(i) >= 2)
        candidates.extend((a, c, b) for a, b in combinations(v, 2))
    return edges, bridges, candidates


def certify(mounted):
    assert digest(CHART) == DIGEST
    if mounted:
        path = ROOT / "level4/manifest.json"
        assert digest(path) == MANIFEST
        assert (
            json.loads(path.read_bytes())["files"]["level4/" + NAME]["sha256"] == DIGEST
        )
    assert all(not graph(i)[2] for i in (1, 2, 3))
    g, t, choices = graph(4)
    assert choices == [SITES]
    for cut in CUTS:
        assert t.has_edge(*cut)
    d = nx.single_source_shortest_path_length(g, 482)
    with np.load(CHART) as data:
        n, r, rev, port = (
            data[k] for k in ("neighbors", "primary_rows", "reverse", "mouths")
        )
        assert min((d[i], i) for i in d if r[i, 2] == 2) == (2, 403)
        cases = []
        for x, y in [
            (403, 400),
            (403, 401),
            (401, 482),
            (482, 494),
            (483, 480),
            (481, 290),
            (290, 291),
            *CUTS,
        ]:
            assert g.has_edge(x, y)
            s = int(np.flatnonzero(n[x] == y)[0])
            u = int(rev[x, s])
            assert n[y, u] == x and rev[y, u] == s
            rank = [
                int(r[z, 8 + 2 * j]) + 256 * int(r[z, 9 + 2 * j])
                for z, j in [(x, s), (y, u)]
            ]
            assert rank[0] == rank[1] and 0 < rank[0] < 65535
            cases.append([x, s, int(port[x, s]), y, u, int(port[y, u]), rank[0]])
        assert cases[0][-1] == 23 and r[403, 0] == 2 and r[400, 0] == 0
        assert r[403, 3] == cases[0][1] and r[400, 3] == cases[0][4]
    return cases


def hardware():
    # Orient every path from the small left side towards the original double.
    links = [
        (291, 290),
        (290, 481),
        *CUTS,
        (480, 483),
        (494, 482),
        (482, 401),
        (401, 403),
        (403, 400),
    ]
    base = {
        291: 2,
        290: 0,
        481: 4,
        483: 0,
        482: 0,
        480: 1,
        494: 3,
        401: 0,
        403: 6,
        400: 0,
    }
    initial = dict(zip(links, [1, 1, 1, 2, 1, 1, 3, 3, 0]))

    def gauss():
        total = Counter()
        for (x, y), v in field.items():
            total[x] += v
            total[y] -= v
        assert all(total[x] == Q[a] for x, a in stock.items())

    def move(x, y):
        direct = (x, y) in field
        edge = (x, y) if direct else (y, x)
        sign = 1 if direct else -1
        z = swap_term(stock[x], stock[y], sign * field[edge])
        stock[x], stock[y] = z.left, z.right
        field[edge] = sign * z.flux
        gauss()

    def exchange(path):
        edges = list(zip(path, path[1:]))
        for a, b in edges + edges[-2::-1]:
            move(a, b)

    def column(u, v):
        src = repair_terms(6, 0, 0)
        assert len(src) == 4 and len({t.collar for t in src}) == 2
        z = np.zeros(5)
        for t in src:
            w = [4, 4, 4]
            w[u] = t.left
            w[v] = t.right
            z[WORDS.index(tuple(w))] += float(t.amplitude) / np.sqrt(2)
        assert abs(z @ z - 1) < 1e-12
        return z

    for t in repair_terms(6, 0, 0):
        stock, field = base.copy(), initial.copy()
        gauss()
        stock[403], stock[400] = t.left, t.right
        field[403, 400] = t.flux
        gauss()
        exchange([403, 401, 482, 483])
        exchange([400, 403, 401, 482])
        assert tuple(stock[z] for z in SITES) == (4, t.left, t.right)
        assert all(field[e] == initial[e] for e in links[:2] + links[4:6])
        assert all(field[e] == 0 for e in links[6:])
    seed = column(1, 2)
    copies = stock.copy()
    gates = []
    for j in range(2):
        delta = np.eye(5)[3 + j] - column(1, 2 * j)
        gate = np.eye(5) - np.outer(delta, delta)
        assert np.max(abs(gate @ gate - np.eye(5))) < 1e-12
        gates.append(gate)

    def visit(j, undo):
        # Stage colour and vacancy on opposite sides, price just their crossing.
        seat, end = ((290, 481), (401, 482))[j]
        move(480, 483)
        move(seat, end)
        assert stock[483] in (1, 2) and stock[end] == 0
        old = field[CUTS[j]]
        move(483, end)
        price = (field[CUTS[j]] ** 2 - old**2) / 18
        if undo:
            move(483, end)
        move(seat, end)
        move(480, 483)
        return price

    values = []
    for word in WORDS:
        stock = copies.copy()
        stock.update(zip(SITES, word))
        field = initial.copy()
        field.update({e: 0 for e in links[6:]})
        field[CUTS[0]] = 1 + Q[word[0]]
        field[CUTS[1]] = -1 - Q[word[2]]
        gauss()
        start = (stock.copy(), field.copy())
        F = [field[e] for e in CUTS]
        shifted = []
        for j in range(2):
            visit(j, False)
            shifted.append([field[e] for e in CUTS])
            path = [480, 483, SITES[2 * j], (290, 401)[j]]
            exchange(path)
            assert (stock, field) == start
        long = [291, 290, 481, 483, 482, 401]
        exchange(long)
        joined = [field[e] for e in CUTS]
        exchange(long)
        assert (stock, field) == start
        # Replace the first visitor with a differently coloured, equal-charge reader.
        exchange([480, 483, 481, 290, 291])
        assert stock[480] == 2 and field == start[1]
        prices = [visit(j, True) for j in range(2)]
        exchange(long)
        joint_price = sum(field[e] ** 2 - start[1][e] ** 2 for e in CUTS) / 18
        exchange(long)
        exchange([480, 483, 481, 290, 291])
        assert (stock, field) == start
        values.append(
            dict(
                word=word,
                F=F,
                shifted=shifted,
                prices=prices,
                joined=joined,
                joint_price=joint_price,
            )
        )
    return values, seed, gates


def stationary(U, seed):
    # Independent waits kill each nonzero phase difference by a positive 3-age average.
    ages = np.ones(1)
    for a, b in combinations(np.linalg.eigvals(U), 2):
        gap = abs(np.angle(a / b))
        h = int(np.ceil(np.pi / (2 * gap)))
        weights = np.zeros(2 * h + 1)
        weights[[0, h, 2 * h]] = [1, -2 * np.cos(gap * h), 1]
        assert min(weights) >= 0
        ages = np.convolve(ages, weights / weights.sum())
    rho = np.zeros((5, 5), complex)
    for wt in ages:
        rho += wt * np.outer(seed, seed.conj())
        seed = U @ seed
    assert np.max(abs(U @ rho @ U.conj().T - rho)) < 1e-12
    return rho, ages


def ticks(v):
    return np.rint(np.asarray(v) * UNIT).astype(np.int64).tolist()


def acquire(ops, order):
    bank, seed, gates = ops
    F = np.array([v["F"] for v in bank])
    V = np.array([v["shifted"] for v in bank])
    W = np.array([v["prices"] for v in bank])
    D = np.diag(np.exp(-1j * 12 * np.sum(F * F, axis=1) / 108))
    U = gates[order[1]] @ gates[order[0]] @ D
    rho, ages = stationary(U, seed)
    bare = np.diag(rho).real

    def evolve(phase, source=rho, step=U, count=HORIZON):
        a = phase[:, None] * source * phase.conj()
        result = []
        for _ in range(count):
            a = step @ a @ step.conj().T
            result.append(np.diag(a).real)
        return np.array(result)

    # Separate charge calibration using opposite local quarter turns.
    calibration = []
    for j in range(2):
        for phi in (1j, -1j):
            phase = np.ones(5, complex)
            phase[2 * j] = phi
            calibration.append(ticks(evolve(phase, count=256)[:, [0, 2]]))

    # Independent weak response to two whole visits of different measured duration.
    weight = np.exp(-np.outer(RISES, np.arange(1, HORIZON + 1)))
    records = []
    errors = []
    for j in range(2):
        delta = np.sum(V[:, j, :] ** 2 - F**2, axis=1)
        for duration in (1, 2):
            phase = np.exp(-1j * duration * delta / 108)
            cost = evolve(phase) @ W
            for source, step in [(np.diag(bare), U), (rho, D)]:
                pulse = evolve(phase, source, step)
                blank = evolve(np.ones(5), source, step)
                errors.append(np.max(abs((pulse - blank) @ W)))
            records.append(
                dict(
                    writer=j,
                    duration=duration,
                    means=ticks((weight @ cost) / weight.sum(axis=1)[:, None]),
                )
            )
    both = np.array([v["joined"] for v in bank])
    total = np.array([v["joint_price"] for v in bank])
    delta = np.sum(both**2 - F**2, axis=1)
    joint = []
    for duration in (3, 6, 9, 12):
        phase = np.exp(-1j * duration * delta / 108)
        cost = evolve(phase) @ total
        joint.append(ticks((weight @ cost) / weight.sum(axis=1)))
    return dict(
        order=order,
        ages=ticks(ages),
        initial=ticks(bare),
        baseline=ticks(bare @ W),
        quarter=calibration,
        visits=records,
        mark_and_idle=ticks(errors),
        joint=joint,
        joint_base=int(ticks(bare @ total)),
    )


def run(mounted=True):
    links = certify(mounted)
    ops = hardware()
    return dict(
        manifest=MANIFEST,
        sphere=DIGEST,
        design=digest(HERE / "DESIGN.md"),
        unit=UNIT,
        links=links,
        ledger=ops[0],
        rise=RISES,
        horizon=HORIZON,
        trials=[acquire(ops, order) for order in [(0, 1), (1, 0)]],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--local",
        action="store_true",
        help="Verify the pinned chart without the mounted release",
    )
    print(json.dumps(run(not cli.parse_args().local), separators=(",", ":")))
