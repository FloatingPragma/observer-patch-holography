"""Dressed staging followed by unbooked field records and terminal c1 readout."""

import argparse
from itertools import product
from functools import reduce
from hashlib import sha256
import json
from pathlib import Path
import networkx as nx
import numpy as np
from ....electric import CHARGE_THIRDS as Q, repair_terms, swap_term
from ..two_cut import acquire as release

HERE = Path(__file__).parent
UNIT = 10**12
TIMES = [0, 1, 2, 3, 4, 5, 6, 9, 10, 19]
SERVICES = ((288, 291), (483, 480), (403, 400))
COLUMNS = ((288, 482), (291, 480))
TARGETS = ((290, 481), (481, 483), (290, 483))
SETTINGS = "ZZZ XZZ YZZ ZXZ ZYZ XXZ XYZ YXZ YYZ ZZX ZZY".split()
BITS = list(product((0, 1), repeat=3))


def staging(g, bridges, target, control):
    # Tree outward from 482. All currents on the six inner bridges are
    # determined by the sharp charges. Exterior is common across all arms.
    tree = nx.bfs_tree(g, 482, sort_neighbors=sorted)
    all_links = [
        e for e in tree.edges() if e[1] in {288, 291, 290, 481, 483, 480, 401, 403, 400}
    ]
    assert (291, 288) in all_links and (403, 400) in all_links
    inner = [
        (a, b)
        for a, b in all_links
        if bridges.has_edge(a, b) and b in {483, 480, 481, 290, 291, 288}
    ]
    assert len(inner) == 6 and all(
        tuple(sorted(e)) in {tuple(sorted(f)) for f in inner} for e in SERVICES[:2]
    )
    # The control places one balancing charge at the unoccupied inner site.
    colours = [494, 489, 402, 406, 491, 608, 414, 609, 407]
    if control:
        colours[-1] = {(290, 481): 482, (481, 483): 290, (290, 483): 481}[target]
    links = all_links.copy()
    for x in colours:
        for e in nx.utils.pairwise(nx.shortest_path(tree, 482, x)):
            if e not in links:
                links.append(e)
    sub = nx.DiGraph(links)
    sites = set(sub)
    base = {x: 4 for x in sites}
    for x in colours:
        base[x] = 1
    for a, b in SERVICES:
        base[a], base[b] = 6, 0
    base_field = {
        (a, b): -sum(Q[base[x]] for x in nx.descendants(sub, b) | {b}) for a, b in links
    }
    assert sum(Q[v] for v in base.values()) == 0

    def check():
        for x in sites:
            assert Q[stock[x]] == sum(field[e] for e in sub.out_edges(x)) - sum(
                field[e] for e in sub.in_edges(x)
            )

    def apply(a, b, t):
        stock[a], stock[b] = t.left, t.right
        if (a, b) in field:
            field[a, b] = t.flux
        else:
            field[b, a] = -t.flux
        check()

    def flux(a, b):
        return field[a, b] if (a, b) in field else -field[b, a]

    def transposition(a, b):
        path = list(nx.utils.pairwise(nx.shortest_path(sub.to_undirected(), a, b)))
        return path + path[-2::-1]

    moves = sum(
        (
            transposition(a, b)
            for a, b in ((291, 482), (483, 291), (403, target[0]), (400, target[1]))
        ),
        [],
    )
    exterior = set()
    rows = {}
    for branches in product(
        *(
            repair_terms(6, 0, base_field.get((a, b), -base_field.get((b, a), 0)))
            for a, b in SERVICES
        )
    ):
        stock = base.copy()
        field = base_field.copy()
        check()
        bits = tuple(int(t.left == 4) for t in branches)
        assert all(
            t.amplitude**2 * 4 == 1 and {t.left, t.right} == {4, 5} for t in branches
        )
        for (a, b), term in zip(SERVICES, branches, strict=True):
            apply(a, b, term)
        opened = stock.copy(), field.copy()
        for a, b in moves:
            apply(a, b, swap_term(stock[a], stock[b], flux(a, b)))
        assert all(
            stock[pair[bit]] == 5 and stock[pair[1 - bit]] == 4
            for pair, bit in zip(COLUMNS + (target,), bits, strict=True)
        )
        exterior.add(tuple(field[e] for e in links if e not in inner))
        values = tuple(int(field[e]) for e in inner)
        assert rows.setdefault(bits, values) == values
        # At readout the same permutations undo every sharp staging.
        for a, b in reversed(moves):
            apply(a, b, swap_term(stock[a], stock[b], flux(a, b)))
        assert (stock, field) == opened
    assert len(exterior) == 1 and len(rows) == 8
    return dict(
        returns=colours,
        inner=inner,
        exterior=[
            (e, int(x))
            for e, x in zip(
                [e for e in links if e not in inner], next(iter(exterior)), strict=True
            )
        ],
        swaps=moves,
        currents=[rows[b] for b in BITS],
    )


def probabilities(currents, k, marked):
    # The basis incorporates the minus sign of the strict branch.
    mats = {
        "X": np.array([[1, 1], [1, -1]]) / np.sqrt(2),
        "Y": np.array([[1, -1j], [1, 1j]]) / np.sqrt(2),
        "Z": np.eye(2),
    }
    costs = np.sum(np.array(currents) ** 2, axis=1)
    project = np.equal.outer(np.arange(8) % 2, np.arange(8) % 2) if marked else 1
    bank = []
    for t in TIMES:
        amp = np.exp(-1j * t * costs / (6 * k)) / np.sqrt(8)
        rho = np.outer(amp, amp.conj()) * project
        counts = []
        for setting in SETTINGS:
            U = reduce(np.kron, (mats[c] for c in setting))
            p = np.diag(U @ rho @ U.conj().T).real
            assert abs(p.sum() - 1) < 1e-12 and p.min() > -1e-12
            counts.append(np.rint(UNIT * p).astype(int).tolist())
        bank.append(counts)
    return bank


def acquire(mounted):
    check = release.certify(mounted)
    g, bridges, _ = release.graph(4)
    runs = []
    for target in TARGETS:
        for returns in (False, True):
            hardware = staging(g, bridges, target, returns)
            for label, k, mark in (
                ("released", 18, False),
                ("marked", 18, True),
                ("changed", 27, False),
            ):
                runs.append(
                    dict(
                        target=target,
                        control=returns,
                        kind=label,
                        staging=hardware,
                        counts=probabilities(hardware["currents"], k, mark),
                    )
                )
    return dict(
        release="20261203-electric-seams-v1",
        seed=2026120113,
        level=4,
        manifest_sha256=release.MANIFEST,
        archive_sha256=release.DIGEST,
        rank23=check[0],
        design_sha256=sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        origins=SERVICES,
        probes=COLUMNS,
        settings=SETTINGS,
        times=TIMES,
        outcomes=BITS,
        unit=UNIT,
        runs=runs,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive-only", action="store_true")
    parser.add_argument("--write", action="store_true")
    options = parser.parse_args()
    r = acquire(not options.archive_only)
    path = HERE / "records.json"
    if options.write:
        with path.open("x") as f:
            f.write(json.dumps(r, separators=(",", ":")) + "\n")
    stored = json.loads(path.read_bytes())
    actual = json.loads(json.dumps(r))
    for a, b in zip(actual["runs"], stored["runs"], strict=True):
        np.testing.assert_allclose(a.pop("counts"), b.pop("counts"), atol=1, rtol=0)
    assert actual == stored
    print("Verified all staging words and 1980 joint comparisons.")
