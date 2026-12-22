"""Small clock witness. Verify six comparisons without fitting any chart."""

import json
from .. import certify
from .packet import load, HERE


def report():
    _, d = load()
    rev = certify.mates(d["labels"], d["words"], d["sign"])
    a, b = 0, 1279
    links = [
        ((6, a), (15, b)),
        ((8, a), (16, b)),
        ((109, b), (119, a)),
        ((110, b), (121, a)),
    ]
    negative = [((15, b), (25, a)), ((101, a), (110, b))]
    points = sorted(set(e for pair in links + negative for e in pair))
    graph = certify.successors(rev, points)
    rows = []
    for x, y in links + negative:
        v = bool(graph[x][1] & graph[y][0])
        w = bool(graph[y][1] & graph[x][0])
        signs = [int(d["sign"][t - 1, h]) for t, h in (x, y)]
        if v != ((x, y) in links) or w or (not v and 0 in signs):
            raise ValueError("wrong witness")
        rows.append(dict(first=x, second=y, signs=signs, forward=v, reverse=w))
    # With uniform A, F>=1 and unit B segments, at least one of the
    # two originally incomparable pairs must be comparable in the chart.
    fit = json.loads((HERE / "unit-six.json").read_bytes())

    def coord(event):
        t, h = event
        return [t * fit["grid"], 0, 0, 0] if h == a else fit["traveller"][t - 1]

    for row in rows:
        dt, *dx = [
            v - u
            for u, v in zip(coord(row["first"]), coord(row["second"]), strict=True)
        ]
        row["flat_interval_grid_squared"] = dt * dt - sum(x * x for x in dx)
        row["flat_forward"] = dt > 0 and row["flat_interval_grid_squared"] > 0
    if not all(r["flat_forward"] for r in rows[:4]) or not any(
        r["flat_forward"] for r in rows[4:]
    ):
        raise ValueError("inconsistent chart")
    return dict(
        source=certify.digest(HERE / "view" / "order.npz"),
        reference=certify.digest(HERE / "unit-six.json"),
        events="write, home",
        pairs=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
