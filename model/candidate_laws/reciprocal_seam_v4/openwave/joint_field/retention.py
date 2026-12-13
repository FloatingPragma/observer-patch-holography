"""Two-count retention from cut readings, with transverse field backreaction."""

from fractions import Fraction as F
from math import isqrt
import json
from pathlib import Path

import networkx as nx

from ...research.free_records.box import cli
from ...research.observer_clock.groups import placements
from ...research.repair_geometry.geometry import charts


def upper_root(x):
    x = F(x)
    k = isqrt(x.numerator * 10**8 // x.denominator) + 1
    assert (k - 1) ** 2 <= 10**8 * x < k**2
    return F(k, 10**4)


def bound(edges, peer, q):
    charges = [-3 - peer, 1, 1, -3 - q, 1, 1, q, 1, 1, peer]
    assert sum(charges) == 0
    graph = nx.Graph(edges)
    assert nx.is_tree(graph)
    initial = {}
    for i, j in edges:
        sub = graph.copy()
        sub.remove_edge(i, j)
        initial[i, j] = sum(charges[v] for v in nx.node_connected_component(sub, i))
    assert [
        sum(val * ((i == v) - (j == v)) for (i, j), val in initial.items())
        for v in range(10)
    ] == charges
    square = sum(x * x for x in initial.values())
    a, b, c = (0, 9), (6, 8), (3, 6)
    assert [initial[x] for x in (a, b, c)] == [-peer, -1, -q - 2]
    da, db, dc = peer - charges[0], 1 - q, 1 - charges[3]
    # All three estimates are rounded outwards. pi^2 < 10, pi/8 < 2/5.
    diag = F(4, 15)
    variance = 18 * upper_root(3 * diag)

    def deficit(delta, moment):
        return F(10, 48) * F(delta, 108) ** 2 * moment

    def direct(edge, delta):
        return deficit(delta, variance + (initial[edge] + F(delta, 2)) ** 2)

    shift = abs(initial[c] + F(dc, 2)) + upper_root(diag * square)
    kick = diag * F(2, 5) * (abs(da) + abs(db))
    rms = upper_root(variance + shift**2) + kick
    costs = [direct(a, da), direct(b, db), deficit(dc, rms**2)]
    top = F(3, 8) + costs[0] + costs[1] / 4 + costs[2]
    return dict(
        peer=peer,
        at6=q,
        flux=list(initial.values()),
        square=square,
        gaps=[da, db, dc],
        rms_limit=str(rms),
        deficits=list(map(str, costs)),
        upper=str(top),
        decimal=float(top),
    )


def read(mounted=False):
    _, _, panel = charts(mounted)
    echo = json.loads(
        (
            Path(__file__).parents[2] / "research" / "observer_clock/echo.json"
        ).read_bytes()
    )
    assert echo["camera_manifest"] == panel["manifest_sha256"]
    results = []
    for layout, survey in zip(panel["layouts"], echo["layouts"], strict=True):
        assert layout["keys"] == survey["owners"]
        edges = list(map(tuple, layout["edges"]))
        assert layout["edges"] == survey["ordered_edges"]
        one, two = [{edges[j] for j in layer} for layer in layout["layers"][:2]]
        assert one in ({(6, 8), (0, 9)}, {(6, 8), (0, 9), (4, 5)})
        assert two == {(0, 1), (3, 6)}
        groups = placements(survey)
        assert any(g["peer"] == 9 for g in groups)
        for group in groups:
            if group["peer"] == 9:
                assert group["triples"] == [[0, 1, 2], [3, 4, 5], [6, 7, 8]]
            else:
                assert [0, 1, 9] in group["triples"]
        results.append(
            dict(
                owners=layout["keys"],
                edges=layout["edges"],
                alternatives=[g["peer"] for g in groups],
                rows=[bound(edges, peer, q) for peer in (-3, 0) for q in (-3, 0)],
            )
        )
    worst = max(F(r["upper"]) for panel_row in results for r in panel_row["rows"])
    return dict(
        manifest=panel["manifest_sha256"],
        layouts=results,
        worst=str(worst),
        maximum=float(worst),
    )


if __name__ == "__main__":
    cli(read, __file__)
