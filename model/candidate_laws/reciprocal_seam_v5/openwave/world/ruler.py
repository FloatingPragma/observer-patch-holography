"""Certify ten radial contact counts and test each with a centred charged reply."""

import json
from itertools import combinations

from ... import dynamics
from ..baryons.guide import PATH, registration
from ..echo import pilot
from .frames import admit


def certificate(versions, links):
    """Every edge costs one. Equality requires a realizing route as well as a lower bound."""
    columns = list(zip(*versions, strict=True))
    centres = [col.index(min(col)) for col in columns if col.count(min(col)) == 1]
    if len(centres) != 7 or len(set(centres)) != 1:
        raise ValueError("No common unique minimum")
    m = centres[0]
    per_reader = [[x - col[m] for x in col] for col in columns]
    n = len(versions)
    d = [[0 if i == j else n for i in range(n)] for j in range(n)]
    for i, j in links:
        d[i][j] = d[j][i] = 1
    for k in range(n):
        for i in range(n):
            for j in range(n):
                d[i][j] = min(d[i][j], d[i][k] + d[k][j])
    forced = []
    for i, j in combinations(range(n), 2):
        gap = max(abs(col[i] - col[j]) for col in columns)
        if gap > d[i][j]:
            raise ValueError("Route faster than the receipt bound")
        if gap == d[i][j] < n:
            forced.append([i, j])
    if n in d[m] or any(row != d[m] for row in per_reader):
        raise ValueError("Radial bounds do not meet on every reader")
    return m, d[m], forced


def launch(path, links, sender):
    """Prepare one 5 among 1s, orienting each link in the path direction."""
    order = sorted(
        range(len(path) - 1), key=lambda i: links[tuple(sorted(path[i : i + 2]))]
    )
    edges = [(i, i + 1) for i in order]
    names = [PATH[i] for i in path]
    run = pilot.study(names, path.index(sender), 5, ordered_edges=edges)
    sector = dynamics.Sector(
        [(names[a], names[b]) for a, b in edges],
        {s: 5 if s == PATH[sender] else 1 for s in names},
        [0] * len(edges),
    )
    run["contacts"] = {
        path[b if path[a] == sender else a]: t
        for t, layer in enumerate(sector.layers, 1)
        for i in layer
        for a, b in [edges[i]]
        if sender in (path[a], path[b])
    }
    return run


def report():
    versions = admit(PATH)
    links, _, _ = registration()
    m, radius, forced = certificate(versions, links)
    ten = launch(list(range(len(PATH))), links, m)
    # Time each return on the very same contact used to send toward that mirror.
    taps = {}
    for j in (m - 1, m + 1):
        taps[j] = launch([m, j], links, m)["results"][0]["joint_first"] - 1
    rows = []
    for hit in ten["results"]:
        j = PATH.index(hit["mirror"])
        side = m - 1 if j < m else m + 1
        first = ten["contacts"][side]
        count, extra = divmod(hit["joint_first"] - first, ten["period"])
        assert extra == 0 and count == radius[j] * taps[side]
        assert hit["response_first"] == hit["joint_first"]
        rows.append(
            [
                j,
                first,
                hit["mark"],
                hit["joint_first"],
                count,
                round(hit["joint_probability"], 10),
                round(hit["contrast_at_joint"], 10),
            ]
        )
    paths = [[4, 5, 6, 1, 0], [4, 3, 2, 1, 6, 7, 8, 9], [1, 6], list(range(1, 7))]
    checks = []
    for path in paths:
        hit = launch(path, links, path[0])["results"][-1]
        assert hit["response_first"] == hit["joint_first"]
        checks.append([path, hit["visits"]])
    return {
        "centre": PATH[m],
        "opening": [*versions[m]],
        "radius": radius,
        "saturated_pairs": forced,
        "period": ten["period"],
        "one_link_calibrations": taps,
        "columns": [
            "mirror",
            "first_contact",
            "out",
            "home",
            "additional_visits",
            "joint",
            "contrast",
        ],
        "readings": rows,
        "other_routes": checks,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
