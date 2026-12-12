"""Same-loop comparison with an all-completion bound for the unobserved exterior."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import lcm
from pathlib import Path

from model.candidate_laws.reciprocal_seam.openwave.row_28.light_area import paired
from model.candidate_laws.reciprocal_seam.openwave.row_28.moving_surface import (
    read as mv,
)

from . import read

HERE = Path(__file__).resolve().parent
LIMIT = 43
SCALE = 10**9


def block(g, n, source, limit=LIMIT):
    """T and U for X=I−2 A⁻¹ G/9, with face-weight scalar product."""
    size = len(g)
    assert n[source] == 6
    leak = [sum(row.values()) for row in g]
    assert all(0 <= m <= n[i] for i, m in enumerate(leak))
    assert all(
        g[j][i] == c and (i == j or c <= 0)
        for i, row in enumerate(g)
        for j, c in row.items()
    )
    scale = lcm(*(3 * x for x in n))
    steps = [
        [
            (j, 2 * scale * (i == j) - 8 * c * (scale // (3 * n[i])))
            for j, c in row.items()
        ]
        for i, row in enumerate(g)
    ]
    # Steps represent 2 scale X. Signed turns on these faces have nonzero self response.
    assert all(i in row for i, row in enumerate(g))
    u = [0] * size
    u[source] = 1
    prev = [0] * size
    moments = [Q(1)]
    beta = []
    factor = 1
    for k in range(limit + 1):
        cost = sum(m * x * x for m, x in zip(leak, u, strict=True) if m)
        beta.append(paired.ceil_sqrt(Q(8 * cost, 27 * factor**2)))
        nxt = [
            sum(v * u[j] for j, v in row) - scale**2 * prev[i]
            for i, row in enumerate(steps)
        ]
        # 2 T_{k+1}=U_{k+1}−U_{k−1} with U_{−1}=0.
        if k < limit:
            moments.append(Q(nxt[source] - scale**2 * prev[source], 2 * factor * scale))
        prev, u = u, nxt
        factor *= scale
    assert max(map(abs, moments)) <= 1
    bounds = [Q(0), Q(0)]
    accumulated = Q(0)
    for k in range(limit - 1):
        conv = sum(beta[j] * beta[k - j] for j in range(k + 1))
        bounds.append(min(Q(2), 4 * accumulated + 2 * conv))
        accumulated += conv
    return moments, bounds, beta


def enclose(moments, bounds, m):
    coeff = paired.paired(m, Q(1))
    value = sum(c * x for c, x in zip(coeff, moments))
    extra = sum(abs(c) * r for c, r in zip(coeff, bounds)) + sum(
        map(abs, coeff[len(bounds) :])
    )
    # The unknown tail uses |T_j| ≤ 1 on the full chart.
    products = [
        v * p
        for v in (value - extra, value + extra)
        for p in (Q(3141592, 10**6), Q(3141593, 10**6))
    ]
    return [(min(products) * SCALE).__floor__(), (max(products) * SCALE).__ceil__()]


def cut(g, n, depth, source):
    # Hide a layer then predict its first influence, including its sign.
    ids = [i for i, x in enumerate(depth) if x <= 11]
    renumber = {i: k for k, i in enumerate(ids)}
    smaller = [{renumber[j]: v for j, v in g[i].items() if j in renumber} for i in ids]
    return block(smaller, [n[i] for i in ids], renumber[source], 30)[:2]


def three(graph, cols, counts, upper):
    """Across a three-owner tree, the first two tracks double as magnetic probes."""
    paths = [[395, 392, 344, 347, 346], [372, 392, 344, 1108], [345, 347, 344, 1108]]
    paths = [[1597150000 + x for x in p] for p in paths]
    stations = paths[0][1:-1]
    data = [read.trial(graph, p) for p in paths]
    mag = []
    for j, p in enumerate(paths[:2]):
        _, t = read.act.trial(p, graph, cols, counts)
        assert t["face"] == 15 + j and t["phase"] == data[j]["phases"][0]
        assert t["impulse"] == data[j]["flux"]
        mag.append(t)
    magnetic = sum(Q(x["magnetic_hessian"]) for x in mag)
    cov, cost, floor = read.bound(graph, stations, data, [1] * 3, magnetic)
    assert [x["det"] for x in cov] == [1, 3, 1]
    assert cost == Q(10, 54) and magnetic == 12
    assert floor * Q(99, 100) / Q(101, 100) ** 2 > upper
    return dict(
        transfers=data,
        magnetic=mag,
        station_matrices=cov,
        electric_cost=str(cost),
        magnetic_cost=str(magnetic),
        area_floor=str(floor),
    )


def harmonic(lo, hi):
    assert lo > 0 and hi > 0
    return Q(2 * lo * hi, (lo + hi) * SCALE)


def record(mounted=None):
    src, cols, n, depth, _, _, _, g = mv.geometry(mounted)
    graph, rows, small, counts, manifests = read.act.geometry(None)
    assert manifests == src["manifests_sha256"]
    large = dict(json.loads(mv.r.PORTS.read_bytes()))
    assert all(large[u] == r for u, r in rows.items())
    prior = json.loads((HERE / "record.json").read_bytes())
    assert sum(sum(row.values()) for row in g) == 490
    assert {d for d, row in zip(depth, g, strict=True) if sum(row.values())} == {12}
    panels = []
    for i in (0, 2, 15, 16):
        assert small[i] == cols[i] and counts[i] == n[i] == 6
        assert mv.r.corners(rows, small[i]) == mv.r.corners(large, cols[i])
        path = read.ring(cols[i])
        if i >= 15:
            turn = read.trial(graph, path)
            assert turn == prior["paths"][i - 15]
        flux, magnetic = read.act.trial(
            [path[-2], path[0], path[1]], graph, small, counts
        )
        assert magnetic["face"] == i and Q(magnetic["magnetic_hessian"]) == 6
        assert read.act.first(cols, n, flux)[tuple(magnetic["reader"])] == Q(
            magnetic["mean_change"]
        )
        moments, bounds, beta = block(g, n, i)
        start = next(k for k, x in enumerate(bounds) if x)
        old, errors = cut(g, n, depth, i)
        reveal = next(k for k, (x, y) in enumerate(zip(moments, old)) if x != y)
        assert 0 < moments[reveal] - old[reveal] <= errors[reveal]
        assert all(abs(x - y) <= r for x, y, r in zip(moments, old, errors))
        if i in (0, 2):
            frozen = next(p for p in src["panels"] if p["face"] == i)
            signal = list(map(Q, frozen["electric"]))
        else:
            signal = [
                v
                for (v,) in mv.r.pulse.readbacks(
                    cols, [Q(x, 6) for x in n], {i: 1}, [i], 19
                )
            ]
        exact = mv.r.chebyshev(mv.r.electric_moments(signal, Q(1)))
        assert moments[: len(exact)] == exact and start >= len(exact)
        panels.append(
            dict(
                face=i,
                magnetic_turn_at=path[0],
                electric_receiver={0: 1597151106, 2: read.act.HOME}.get(i, path[0]),
                magnetic=magnetic,
                electric=list(map(str, signal)),
                first_possible_exterior_moment=start,
                revealed_moment=reveal,
                increment=str(moments[reveal] - old[reveal]),
                limit=str(errors[reveal]),
                window_billionths={
                    str(m): enclose(moments, bounds, m) for m in paired.WINDOWS
                },
            )
        )
    estimates = {}
    for h, k in [(0, 1), (2, 3)]:
        pair = [p["window_billionths"]["64"] for p in (panels[h], panels[k])]
        estimates[str(panels[h]["face"])] = [
            str(harmonic(a, b)) for a, b in zip(*pair, strict=True)
        ]
    upper = Q(estimates["15"][1])
    assert Q(prior["reweight"]["area_floor"]) > Q("1.30") * upper
    assert Q(prior["area_floor"]) > Q(estimates["0"][1])
    return dict(
        widest_harmonic_by_first_face=estimates,
        three=three(graph, small, counts, upper),
        release=src["release"],
        manifests=manifests,
        ports_sha256=src["ports_sha256"],
        paired_sha256=sha256(paired.INPUT.read_bytes()).hexdigest(),
        retained_degree=LIMIT,
        panels=panels,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mounted", type=Path)
    print(json.dumps(record(ap.parse_args().mounted), indent=2))
