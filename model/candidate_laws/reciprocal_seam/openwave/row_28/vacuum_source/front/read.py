"""One free circulation. Compare whole-chart and first-arrival area readings."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import networkx as nx

from model.candidate_laws.reciprocal_seam.openwave.row_28.operational_endpoint import (
    read as loop,
)

HERE = Path(__file__).resolve().parent
SOURCE = 3
TIMES = (1, 2, 3, 4)


def chart():
    raw = (loop.RUNS / "manifest.json").read_bytes()
    assert sha256(raw).hexdigest() == loop.MANIFEST
    release = json.loads(raw)
    run, = [r for r in release["runs"] if r["level"] == 2]
    archive = sha256((loop.RUNS / run["archive"]).read_bytes()).hexdigest()
    assert archive == run["archive_sha256"]
    g, r, e = loop.charts.archive(2)
    c = loop.charts.sphere_chart("observer 0", "registered", g, r, e)
    assert c.closed and len(c.owners) - len(c.seams) + c.faces == 2
    assert len(c.curl[SOURCE]) == 6 and c.areas[SOURCE] == 1
    return c, release["release"], archive


def inverse(trace, p):
    """Use the polynomial certified at the source, never a cross norm."""
    assert len(trace) == len(p) - 1
    return -sum(v*x for v, x in zip(p[1:], loop.moments(trace), strict=True))/(9*p[0])


def digest(signal):
    return sha256(str(list(map(str, signal))).encode()).hexdigest()


def response(c, source=SOURCE):
    """All first arrivals are determined before pooling the long records."""
    p = loop.polynomial(c.curl, c.areas, len(c.seams))
    d = len(p)-1
    data = loop.readbacks(c.curl, c.areas, {source: 1}, range(c.faces), 2*d)
    home = [row[source] for row in data]
    J = loop.check(home, p)
    assert J == inverse(home[:d], p)
    W = 1/(1-J)
    assert W == sum(c.areas) and c.areas[source] == 1
    dual = nx.Graph()
    for (u, a), (v, b) in c.sides:
        assert a == -b
        if u != v:
            dual.add_edge(u, v)
    dist = nx.single_source_shortest_path_length(dual, source)
    assert len(dist) == c.faces
    arrival = {}
    for j in range(c.faces):
        if j == source:
            continue
        t = next(t for t, row in enumerate(data) if row[j])
        assert t+1 == dist[j] and data[t][j] < 0
        arrival[j] = t
    rows = []
    for t in TIMES:
        ids = sorted(j for j, stamp in arrival.items() if stamp == t)
        assert nx.is_connected(dual.subgraph(ids))
        probe = next(j for j in ids if c.areas[j] == 1)
        local = [r[probe] for r in data[:d]]
        aggregate = [sum(r[j] for j in ids) for r in data[:d]]
        single, group = inverse(local, p), inverse(aggregate, p)
        assert -1/single == W
        weight = group/single
        assert weight == sum(c.areas[j] for j in ids)
        rows.append(dict(
            comparison=t,
            faces=ids,
            marked_unit_face=probe,
            marked_seams=[list(c.seams[e]) for e in c.curl[probe]],
            first_reading=str(local[t]),
            marked_digest=digest(local),
            marked_inverse=str(single),
            inferred_total=str(-1/single),
            pooled_digest=digest(aggregate),
            pooled_inverse=str(group),
            first_arrival_weight=str(weight),
            smallest_absolute_first=str(min(abs(data[t][j]) for j in ids)),
        ))
    return rows, dict(
        source_seams=[list(c.seams[e]) for e in c.curl[source]],
        source_readings=len(home),
        source_digest=digest(home),
        source_inverse=str(J),
        cross_readings=d,
    )


def record():
    c, release, archive = chart()
    rows, src = response(c)
    front = [Q(r["first_arrival_weight"]) for r in rows]
    a, b, z, w = front
    assert a < b < z and w < z
    predicted = a-3*b+3*z
    assert predicted-w == Q(32, 3)
    return dict(
        release=release,
        manifest_sha256=loop.MANIFEST,
        archive_sha256=archive,
        source=SOURCE,
        chart=[len(c.owners), len(c.seams), c.faces],
        **src,
        samples=rows,
        fourth_if_equal_affine=str(predicted),
        fourth_actual_minus_predicted=str(w-predicted),
        common_chart_to_initial_front_ratio=str(Q(rows[0]["inferred_total"])/a),
        physical_null_front_established=False,
    )


if __name__ == "__main__":
    result = record()
    print(json.dumps(result, indent=2))
