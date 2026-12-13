"""Do a sharp charge transfer and a field step commute on the full enrolled chart?"""

from collections import Counter
from fractions import Fraction as F
from itertools import pairwise
import networkx as nx

from ..free_records.box import cli
from ..repair_geometry import spheres
from .action import source


def compare(row):
    n = row["level"]
    chart = source.sphere_chart(
        f"level{n}-seed{source.SEED}", "registered", *source.archive(n)
    )
    bridge = {tuple(sorted(e)) for e in nx.bridges(nx.Graph(chart.seams))}
    assert bridge == {e for i, e in enumerate(chart.seams) if chart.bridge(i)}
    law = source.face_step(chart)

    def pulse(i):
        u = [0] * len(chart.seams)
        u[i] = 1
        # Subtract the intervention after the step, starting from zero.
        e, b = source.advance(law, u, [F(0)] * chart.faces)
        assert (not any(b)) == (chart.seams[i] in bridge)
        assert (e == u) == (not any(b))
        return [x - y for x, y in zip(u, e, strict=True)]

    samples = []
    counts = Counter()
    for c in row["cases"]:
        indices = [
            chart.index.get(tuple(sorted(pair))) for pair in pairwise(c["owners"])
        ]
        if None in indices:
            counts["outside"] += 1
            samples.append(dict(owners=c["owners"], rank=None))
            continue
        i, j = indices
        x, y = pulse(i), pulse(j)
        a, b, d = x[i], x[j], y[j]
        assert b == y[i] and a * d >= b * b
        rank = int(a + d > 0) + int(a * d > b * b)
        key = ("strict" if a else "") + ("quiet" if d else "")
        counts[key or "neither"] += 1
        counts["rank" + str(rank)] += 1
        samples.append(
            dict(owners=c["owners"], rank=rank, gram=[str(z) for z in (a, b, d)])
        )
    return dict(
        level=n,
        manifest=row["manifest_sha256"],
        edges=len(chart.seams),
        bridges=len(bridge),
        paths=len(samples),
        counts=dict(counts),
        samples=samples,
    )


def read(mounted=False):
    r = spheres.read(mounted)
    rows = [compare(row) for row in r["levels"]]
    total = sum((Counter(x["counts"]) for x in rows), Counter())
    return dict(release=r["release"], levels=rows, counts=dict(total))


if __name__ == "__main__":
    cli(read, __file__)
