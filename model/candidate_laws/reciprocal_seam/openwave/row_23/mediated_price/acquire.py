"""Level 4 staging, signed exchange prices and inclusive two-probe counts."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ....electric import swap_term
from ..released_radius import acquire as initial

HERE = Path(__file__).parent
UNIT = 10**12
TOTAL = 38
PROBES = ((288, 290), (481, 482))
BITS = initial.BITS
SETTINGS = ("XX", "YZ", "ZY")
X = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
Y = X @ np.diag([1, -1j])
BASIS = {"X": X, "Y": Y, "Z": np.eye(2)}


def ticks(p):
    assert abs(p.sum() - 1) < 1e-12 and p.min() > -1e-12
    return np.rint(UNIT * p).astype(int).tolist()


def layout(graph, bridges, last):
    prev = initial.staging(graph, bridges, (290, 483), False)
    cuts = prev["inner"]
    tree = nx.Graph(cuts)
    seats = (*PROBES, (291, last))
    drags = [(482, 290), (482, 291), (482, 481), (482, 480)]
    if last == 480:
        drags.append((480, 483))

    def route(a, b):
        steps = list(nx.utils.pairwise(nx.shortest_path(tree, a, b)))
        return steps + steps[-2::-1]

    stage = sum((route(*p) for p in drags), [])
    fields, prices = [], []
    for bits, old in zip(BITS, prev["currents"], strict=True):
        stock = dict.fromkeys(tree.nodes, 4)
        for v, pair in zip(bits, (*initial.COLUMNS, (290, 483)), strict=True):
            stock[pair[v]] = 5
        E = dict(zip(cuts, old, strict=True))
        start = stock.copy(), E.copy()

        def gauss():
            return [
                sum(e * ((x == i) - (y == i)) for (x, y), e in E.items())
                - initial.Q[stock[i]]
                for i in stock
            ]

        boundary = gauss()

        def apply(walk):
            for i, j in walk:
                x, y = (i, j) if (i, j) in E else (j, i)
                z = swap_term(stock[x], stock[y], E[x, y])
                stock[x], stock[y], E[x, y] = z.left, z.right, int(z.flux)
                assert gauss() == boundary

        apply(stage)
        assert all(
            stock[p[b]] == 5 and stock[p[1 - b]] == 4
            for p, b in zip(seats, bits, strict=True)
        )
        fields.append(list(E.values()))
        ready = stock.copy(), E.copy()
        row = []
        for bit, pair in zip(bits, seats, strict=True):
            apply(route(*pair))
            assert stock[pair[1 - bit]] == 5
            row.append(sum(e**2 - ready[1][s] ** 2 for s, e in E.items()))
            apply(route(*pair))
            assert (stock, E) == ready
        prices.append(row)
        apply(reversed(stage))
        assert (stock, E) == start
    return dict(cuts=cuts, seats=seats, swaps=stage, currents=fields, exchange18=prices)


def mix():
    # In signed location coordinates the strict write is the plus vector.
    plus = np.array([0, 1, 1]) / np.sqrt(2)
    v = np.array([1, 0, 0]) - plus
    echo = np.eye(3) - np.outer(v, v)
    turn = echo @ np.diag([1j, 1, 1]) @ echo
    np.testing.assert_allclose(turn[0, 1:], 0, atol=1e-15)
    return turn[1:, 1:]


def trial(stage, k, arm):
    costs = np.sum(np.array(stage["currents"]) ** 2, axis=1).reshape(4, 2)
    step = np.exp(-1j * costs / (6 * k))
    cal = []
    for word in step:
        cal.append([ticks(abs(U @ word) ** 2 / 2) for U in (X, Y)])
    # The controller does not read the sign of either probe.
    Q = mix() if arm != "free" else np.eye(2)
    sources = np.eye(2) if arm == "mark" else np.ones((1, 2))
    rows = []
    for n in range(TOTAL + 1):
        banks = []
        for phase in [1, 1j]:
            rho = np.zeros((4, 4), complex)
            weights = np.zeros((4, 2))
            for init in sources:
                psi = (
                    ((step**n * init * [1, phase]) @ Q.T)
                    * step ** (TOTAL - n)
                    / np.sqrt(8)
                )
                rho += psi @ psi.conj().T
                weights += abs(psi) ** 2
            assert np.allclose(weights.sum(axis=1), 0.25)
            banks.append(ticks(weights.ravel()))
            if phase == 1:
                hits = []
                for i, j in SETTINGS:
                    basis = np.kron(BASIS[i], BASIS[j])
                    hits.append(ticks(np.diag(basis @ rho @ basis.conj().T).real))
        rows.append([banks, hits])
    return dict(kappa=k, arm=arm, one=cal, records=rows)


def acquire(mounted):
    contact = initial.release.certify(mounted)[0]
    graph, bridges, _ = initial.release.graph(4)
    runs = []
    for last in (483, 480):
        stage = layout(graph, bridges, last)
        runs.append(
            dict(
                stage=stage,
                banks=[
                    trial(stage, k, arm)
                    for k, arm in [
                        (18, "free"),
                        (18, "turn"),
                        (18, "mark"),
                        (27, "turn"),
                    ]
                ],
            )
        )
    return dict(
        manifest_sha256=initial.release.MANIFEST,
        archive_sha256=initial.release.DIGEST,
        rank23=contact,
        plan_sha256=sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        unit=UNIT,
        total=TOTAL,
        bits=BITS,
        settings=SETTINGS,
        runs=runs,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive-only", action="store_true")
    r = acquire(not parser.parse_args().archive_only)
    print(json.dumps(r, separators=(",", ":")))
