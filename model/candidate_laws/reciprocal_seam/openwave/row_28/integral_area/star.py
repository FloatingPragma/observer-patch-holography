"""Identify the entire boundary of a face in any ordinary weighted incidence realization."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from model.candidate_laws.reciprocal_seam.openwave.row_28.light_area.collective import (
    pilot,
)
from .read import loop


def read(e, initial, first, second):
    """Only the release sign, first differences and second return enter here."""
    assert abs(initial) == 1
    initial = Q(initial)
    k = {j: 9 * ((j == e) - v / initial) for j, v in first.items()}
    # X_2=(I - 3 K/9 + (K/9)^2) X_0
    moment = 81 * (second / initial - 1) + 27 * k[e]
    if moment != sum(v * v for v in k.values()):
        raise ValueError("unaccounted coupling")
    d = k[e]
    alpha, beta = sorted(
        {abs(v) for j, v in k.items() if j != e and 0 < abs(v) < d}, reverse=True
    )
    assert alpha + beta == d
    if sum(abs(v) != beta for v in k.values()) != 6:
        alpha, beta = beta, alpha
    assert sum(abs(v) != beta for v in k.values()) == 6
    assert sum(abs(v) != alpha for v in k.values()) != 6
    assert all(abs(v) in {alpha, beta, d} for v in k.values())
    rim = {j: (1 if v > 0 else -1) for j, v in k.items() if abs(v) != beta}
    return (
        1 / alpha,
        1 / beta,
        rim,
        dict(
            first_on_source=str(first[e] / initial),
            second_on_source=str(second / initial),
            diagonal=str(d),
            second_moment=str(moment),
            counts={
                str(a): b for a, b in sorted(Counter(map(abs, k.values())).items())
            },
            signed_rim=[[list(j), v] for j, v in sorted(rim.items())],
            weights=[str(1 / alpha), str(1 / beta)],
            first=[[list(j), str(v / initial)] for j, v in sorted(first.items())],
        ),
    )


def inspect(e, cols, n, graph, target):
    path, held, x = pilot.book(graph, e)
    a, b = pilot.direct(cols, n, x, 2)
    left, right, rim, data = read(e, x[e], a, b[e])
    assert left == 1 and rim == {
        j: v * cols[target][e] for j, v in cols[target].items()
    }
    assert right != left
    return dict(launch=path, spectators=held, sign=x[e], **data)


def record(root=None):
    assert (
        sha256((loop.RUNS / "manifest.json").read_bytes()).hexdigest() == loop.MANIFEST
    )
    g, r, t = loop.charts.archive(2)
    c = loop.charts.sphere_chart("observer 0", "registered", g, r, t)
    cols = [{c.seams[j]: v for j, v in col.items()} for col in c.curl]
    small = inspect(
        (0, 64), cols, [int(6 * a) for a in c.areas], pilot.nx.Graph(c.seams), 1
    )
    s, cols, n, depth, _, _, graph, _, _ = pilot.geometry(root)
    e = (pilot.HOME, 1597151119)
    assert all(depth[i] <= 1 for i, col in enumerate(cols) if e in col)
    return dict(
        release=s["release"],
        complete_manifest_sha256=loop.MANIFEST,
        manifests=s["manifests_sha256"],
        ports_sha256=s["ports_sha256"],
        level2=small,
        level202=inspect(e, cols, n, graph, 2),
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", type=Path)
    print(json.dumps(record(parser.parse_args().mounted), indent=2))
