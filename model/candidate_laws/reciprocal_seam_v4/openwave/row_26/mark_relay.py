"""First confirmed colour returns on two isolated trees of paired sightings."""

from itertools import combinations
import json
from pathlib import Path

import networkx as nx
import numpy as np

from . import screen_inputs as source
from . import screen_patch

OUT = Path(__file__).with_suffix(".json")
IDS = dict(A=2388, B=3677, C=3673, D=4008, E=2372, F=2383)


def patch():
    names, links, _ = screen_patch.read()
    graph = nx.Graph()
    for i, k in zip(*np.where(links >= 0), strict=True):
        j = links[i, k]
        if i < j:
            graph.add_edge(int(names[i]), int(names[j]), port=int(k))
    return graph


def load():
    data = source.read()
    rows = {s: data["ids"].index(k) for s, k in IDS.items()}
    sites = {s: data["pairs"][i] for s, i in rows.items()}
    ref = data["refs"].index(IDS["A"])
    # Use only noncoincident ratios against A. The two displacements
    # agree by signed port counts, without using a distance scale.
    routes = {name: np.array(z) for name, *z in data["routes"]}
    responses = {}
    for s in "BCDE":
        a, b = [
            routes[j] - routes[i] for i, j in zip(sites["A"], sites[s], strict=True)
        ]
        assert np.array_equal(a, b)
        code = data["columns"][rows[s]][ref]
        responses[s] = complex(*data["ratios"][code][:2]) / data["digits"]
    return data, sites, responses


def optics(ratios):
    """One common positive gain and unknown lag. Calibrate only B and C."""
    inv = {s: 1 / z for s, z in ratios.items()}
    diff = inv["B"] - inv["C"]
    h = -2 * diff.real / diff.imag
    scale = inv["B"].real + h * inv["B"].imag / 2
    assert h > 0 and scale > 0
    u = 2 * h * scale / inv["B"].imag - 1
    assert u > 0

    def expected(square):
        return (1 + u * square) / (scale * (complex(1, h) ** 2 + u * square))

    return dict(
        lag_per_width=h,
        gain=1 / scale,
        first_square=u,
        phase_D_minus_C=float(np.angle(ratios["D"] / ratios["C"])),
        inferred_relative_squares={
            s: (2 * h * scale / z.imag - 1) / u for s, z in inv.items()
        },
        held_D_at_3=abs(expected(3) - ratios["D"]),
        held_D_at_4=abs(expected(4) - ratios["D"]),
        held_E_at_4=abs(expected(4) - ratios["E"]),
    )


def tree(g, names, targets):
    paths = {s: min(nx.all_shortest_paths(g, names["A"], names[s])) for s in targets}
    live = g.subgraph(set(sum(paths.values(), []))).copy()
    assert nx.is_tree(live) and max(dict(live.degree()).values()) == 3
    return live, paths


def receipt(live, x, y):
    path = nx.shortest_path(live, x, y)
    steps = len(path) - 1
    holds = sum(live.degree(z) - 2 for z in path[1:-1]) + live.degree(y) - 1
    return dict(periods=steps, stays=holds, probability=2.0 ** (-2 * steps - holds))


def bank(g, sites, k):
    names = {s: v[k] for s, v in sites.items()}
    core, paths = tree(g, names, "BCD")
    bigger, long = tree(g, names, "BCDE")
    assert all(long[s] == paths[s] for s in paths)
    assert len(core) == 6 and len(bigger) == 10
    six = {}
    for a, b in combinations("ABCD", 2):
        obs = receipt(core, names[a], names[b])
        assert obs["periods"] == nx.shortest_path_length(g, names[a], names[b])
        six[a + b] = obs
    return dict(
        paths=long,
        core=six,
        extended={s: receipt(bigger, names["A"], names[s]) for s in "BCDE"},
        alternate={
            s: min(nx.all_shortest_paths(g, names["F"], names[s])) for s in "CE"
        },
    )


def report():
    d, sites, ratios = load()
    g = patch()
    return dict(
        manifest=d["manifest_sha256"],
        patch=screen_patch.PIN,
        source=d["input_sha256"],
        reports=IDS,
        sites=sites,
        banks=[bank(g, sites, k) for k in (0, 1)],
        optics=optics(ratios),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
