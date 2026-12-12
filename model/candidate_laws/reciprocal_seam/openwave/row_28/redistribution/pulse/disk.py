"""A second instrument for the circles required by the geometric implication."""

from fractions import Fraction as F
import json
import networkx as nx

from .read import pilot


def solve(a, b, x, y):
    """X_i = length_i^2 / a_i. Return 4πU and k U²."""
    if not 0 < a < b or min(x, y) <= 0:
        raise ValueError("two increasing weights and two positive readings")
    t = (x - y) / (b - a)
    g = x + t * a
    if g <= 0:
        raise ValueError("no positive calibration")
    return g, t


def record(root=None):
    source, cols, n, _, _, _, graph, _, _ = pilot.geometry(root)
    sides = pilot.signs(cols)
    rings = []
    for j in (1, 5, 9):
        col = cols[j]
        assert nx.is_connected(nx.Graph(col.keys())) and all(
            t == 2 for _, t in nx.Graph(col.keys()).degree()
        )
        parts = []
        for e in sorted(col):
            path, held, delta = pilot.book(graph, e)
            local = nx.ego_graph(graph, path[0], radius=3)
            _, write, read = pilot.act.gate.reference(local, path, 1)
            assert (
                delta == write
                and read.phase == -F(1, 108)
                and read.visibility_ppm_lower > 0
            )
            parts.append(
                dict(
                    path=path,
                    held=held,
                    phase=read.phase,
                    visibility_ppm=read.visibility_ppm_lower,
                )
            )
        edge = min(col)
        _, _, kick = pilot.book(graph, edge)
        response = next(pilot.direct(cols, n, kick, 1))
        pair = sorted(sides[edge])
        values = pilot.infer(pair, edge, kick[edge], response, sides, cols)
        _, at, k = next(item for item in values if item[0] == j)
        weight = F(1, 9) / k
        assert weight == F(n[j], 6)
        length = -108 * sum(p["phase"] for p in parts)
        rings.append(
            dict(
                face=j,
                parts=parts,
                pickup=at,
                first=response[at],
                weight=weight,
                length=length,
                X=length**2 / weight,
            )
        )
    a, b, w = [r["weight"] for r in rings]
    x, y, z = [r["X"] for r in rings]
    g, t = solve(a, b, x, y)
    predicted = g - t * w
    assert [a, b, w] == [1, 5, 2] and [x, y, z] == [36, F(324, 5), 50]
    assert t / g == -F(1, 4) and predicted == F(216, 5)
    sharp = (z - predicted) / 2
    assert g + sharp - w * t == z - sharp and sharp == F(17, 5)
    assert solve(a, b, x + sharp, y + sharp) == (g + sharp, t)
    # Setting-independent gain. A positive curvature control.
    u, v = solve(a, b, F(39), F(35))
    assert u == 40 and v == 1 and u - w * v == 38
    return dict(
        release=source["release"],
        manifests=source["manifests_sha256"],
        survey=source["ports_sha256"],
        home=pilot.HOME,
        rings=rings,
        intercept=g,
        k_times_U_squared=t,
        predicted_X=predicted,
        sharp_error=sharp,
        positive_control=dict(total=40, X=[39, 35, 38]),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(record(), default=str, indent=2))
