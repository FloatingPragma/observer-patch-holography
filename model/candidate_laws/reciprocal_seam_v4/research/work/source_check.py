"""Strict openings on real bridges. Absolute Gauss fields require fresh balanced inputs."""

import argparse
from hashlib import sha256
from itertools import product
import json

import networkx as nx
import numpy as np

from ...source import MANIFEST, RUNS, SEED, digest
from ....reciprocal_seam import RELEASE
from ....reciprocal_seam.engine import native_inputs
from .rule import repair


# Mounted run manifest, deposited whole-sphere archive.
PINS = {
    1: (
        "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3",
        "7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e",
    ),
    2: (
        "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594",
        "81382f8608b0123fc68cf1fec7362bd68a2737022b863e8cd95cf8e94ba8cdeb",
    ),
    3: (
        "3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135",
        "61bfc1810eefd91ab2fdd49aaba7e90a5ba15c5ad3598ba4e42c86052848d130",
    ),
    4: (
        "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6",
        "bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593",
    ),
}


def sphere(level, mounted):
    run = f"level{level}"
    name = f"{run}-seed{SEED}.npz"
    pin, archive = PINS[level]
    assert digest(RUNS / name) == archive
    with np.load(RUNS / name, allow_pickle=False) as data:
        assert int(data["level"]) == level and int(data["seed"]) == SEED
        raw, el = data["primary_rows"], data["electric"]
        ports, loads = native_inputs(data["neighbors"], data["reverse"], raw)
    if mounted:
        folder = MANIFEST.parent.parent / run
        assert digest(folder / "manifest.json") == pin
        m = json.loads((folder / "manifest.json").read_bytes())
        assert m["release"] == RELEASE and m["seed"] == SEED
        for file, expected in [
            (name, archive),
            ("material/electric.i8", sha256(el.tobytes()).hexdigest()),
        ]:
            assert (
                digest(folder / file)
                == m["files"][f"{run}/{file}"]["sha256"]
                == expected
            )
    graph = nx.Graph()
    graph.add_nodes_from(range(len(loads)))
    strict = {}
    rank = np.ascontiguousarray(raw[:, 8:14]).view("<u2")
    for i, neighbors in enumerate(ports):
        for slot, j in neighbors:
            graph.add_edge(i, j)
            if raw[i, 4 + slot] >> 4 == 1 and loads[i] == 2:
                assert loads[j] == 0
                back = next(b for b, k in ports[j] if k == i)
                delta = int(el[j, back])
                assert delta in (-3, 0) and int(el[i, slot]) == -delta
                strict[i, j] = int(rank[i, slot]), delta
    assert 2 * len(strict) == np.count_nonzero(raw[:, 4:7] >> 4 == 1)
    return graph, loads, list(map(int, el[:, 5])), strict


def balance(component, loads, initial, protected, overrides):
    """Change sharp single charges outside all protected tips. Preserve every load."""
    q = {i: overrides.get(i, initial[i]) for i in component}
    n, r = divmod(-sum(q.values()), 4)
    for charge, count in [(-3, n), (0, r)]:
        choices = [
            i for i in sorted(component - protected) if loads[i] == 1 and q[i] == charge
        ]
        assert 0 <= count <= len(choices)
        for i in choices[:count]:
            q[i] = 1
    assert sum(q.values()) == 0
    assert all(v in ((0,), (-3, 0, 1), (-3,))[loads[i]] for i, v in q.items())
    return q


def threshold(f):
    """Vacancy end. Require both arms and include the quiet-transfer outcome."""
    return max(0, (f - 3) ** 2 - f**2)


def run(level, mounted=False):
    graph, loads, initial, strict = sphere(level, mounted)
    component = max(nx.connected_components(graph), key=len)
    assert all({i, j} <= component for i, j in strict)
    bridges = {frozenset(e) for e in nx.bridges(graph)}
    cuts = {}
    for i, j in sorted(strict):
        if frozenset((i, j)) not in bridges:
            continue
        graph.remove_edge(i, j)
        small = min((nx.node_connected_component(graph, k) for k in (i, j)), key=len)
        graph.add_edge(i, j)
        cuts[i, j] = small
    protected = set().union(*cuts.values())
    q = balance(component, loads, initial, protected, {})
    # Independent integer realization. Orient each tree edge out of the child.
    # Set the readings on the remaining edges to zero.
    subtree = q.copy()
    field = {}
    for parent, child in reversed(list(nx.bfs_edges(graph, min(component)))):
        field[child, parent] = subtree[child]
        field[parent, child] = -subtree[child]
        subtree[parent] += subtree[child]
    assert all(sum(field.get((i, j), 0) for j in graph[i]) == q[i] for i in component)
    rows = []
    for (i, j), side in cuts.items():
        singles = [k for k in sorted(side) if loads[k] == 1]

        def vacancy_flux(assign):
            return (1 if j in side else -1) * sum(assign[k] for k in side)

        f = vacancy_flux(q)
        assert f == field[j, i]
        variants = []
        for labels in product((-3, 0, 1), repeat=len(singles)):
            assignment = balance(
                component,
                loads,
                initial,
                protected,
                dict(zip(singles, labels, strict=True)),
            )
            value = vacancy_flux(assignment)
            b = threshold(value)
            for left, right, flux in [(0, 6, value), (6, 0, -value)]:
                funded = repair(left, right, flux, b)
                assert len(funded) == 4 and all(x.admitted for x in funded)
                assert sorted(x.reserve for x in funded) == sorted(
                    [b, b, b + 6 * value - 9, b + 6 * value - 9]
                )
                if b:
                    assert not any(x.admitted for x in repair(left, right, flux, b - 1))
                assert all(x.admitted for x in repair(left, right, flux, 9)) == (b <= 9)
            variants.append((value, b))
        rank, delta = strict[i, j]
        rows.append(
            dict(
                double=i,
                vacancy=j,
                rank=rank,
                measured_change=delta,
                small=sorted(side),
                inferred_f=f,
                minimum=threshold(f),
                variants=variants,
            )
        )
    return dict(
        level=level,
        initial_sum=sum(initial),
        component=len(component),
        component_sum=sum(initial[i] for i in component),
        strict=len(strict),
        bridges=len(bridges),
        strict_bridges=rows,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    args = parser.parse_args()
    for level in PINS:
        print(json.dumps(run(level, args.mounted)))
