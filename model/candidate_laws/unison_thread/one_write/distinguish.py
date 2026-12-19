"""Read the first distinguishing version at 397 and bound two-meter accuracy."""

import json
from math import hypot, sqrt, erf
from . import settle as s


def flatten(x):
    for v in x:
        if isinstance(v, list):
            yield from flatten(v)
        else:
            yield v


def report():
    data = json.loads((s.HERE / "past.json").read_bytes())
    a, b, c = (data[k] for k in ("meter", "short", "shortfar"))
    for k in ("root54", "root55", "incoming55", "private55"):
        if a[k] != b[k] or b[k] != c[k]:
            raise ValueError("a route was already distinguishable")
    if a["root56"] == b["root56"] or c["root56"] != b["root56"]:
        raise ValueError("different discrimination time")
    for row in (a, b, c):
        if row["origin_394_55"] not in row["incoming56"]:
            raise ValueError("missing prior record")
    if a["next_394"] == b["next_394"] or b["next_394"] != c["next_394"]:
        raise ValueError("unexpected word evidence")
    u, v = a["next_397"], b["next_397"]
    columns = ("rates", "close")
    if {k for k in u if u[k] != v[k]} != set(columns) or v != c["next_397"]:
        raise ValueError("unexpected meter comparison")
    gap = {
        k: [x - y for x, y in zip(flatten(u[k]), flatten(v[k]), strict=True)]
        for k in columns
    }
    distances = {k: hypot(*row) / sqrt(3) for k, row in gap.items()}
    d = hypot(*distances.values())
    return dict(
        source=s.digest(s.HERE / "past.json"),
        delta=gap,
        individual=distances,
        combined=d,
        best_equal_prior=(1 + erf(d / (2 * sqrt(2)))) / 2,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
