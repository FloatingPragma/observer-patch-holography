"""Replay the unequal pair, including every charged exchange and spectator."""

from collections import defaultdict
from fractions import Fraction as Q
import json
from math import acos, cos, exp, sqrt
from pathlib import Path

from model.candidate_laws.reciprocal_seam.electric import swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source import (
    measure as source,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.route import (
    paths,
)

HERE = Path(__file__).resolve().parent
FACES = [16875240, 16875241]
SEED = 2026120202


def circuit(edges, start, incidence):
    graph = defaultdict(set)
    for a, b in edges:
        graph[a].add(b)
        graph[b].add(a)
    approaches = paths(graph, start)
    words = []
    for face, repeat in [(0, 2), (1, 1)]:
        rim = []
        for edge, (left, right) in zip(edges, incidence[: len(edges)], strict=True):
            if face in (left, right):
                rim.append(edge if (face == left) != (face == 1) else edge[::-1])
        assert len(rim) == (6, 10)[face]
        nxt = dict(rim)
        assert len(nxt) == len(rim) and set(nxt) == set(nxt.values())
        route, u, v = min(
            ((approaches[v, u], u, v) for u, v in rim), key=lambda r: (len(r[0]), r[1])
        )
        walk = [v]
        for _ in range(len(rim) - 1):
            walk.append(nxt[walk[-1]])
        assert walk[-1] == u and set(walk) == set(nxt)
        along = list(zip(walk, walk[1:]))
        tour = [(u, v)] + along + along[-2::-1]
        words += route + tour * repeat + route[::-1]
    return words


def verify(edges, start, word, weights):
    locations = {(a, b): (i, 1) for i, (a, b) in enumerate(edges)}
    locations.update({(b, a): (i, -1) for i, (a, b) in enumerate(edges)})
    owners = sorted({x for e in edges for x in e})
    for first, sign in [(4, 1), (5, -1)]:
        labels = {k: k for k in owners}
        coeff = {k: [0] * len(edges) for k in owners}
        stocks = {k: k % 7 for k in owners}
        stocks[start[0]], stocks[start[1]] = first, 9 - first
        before = stocks.copy()
        net = [0] * len(edges)
        for a, b in word:
            i, d = locations[a, b]
            moved = swap_term(stocks[a], stocks[b], d * net[i])
            net[i] = d * moved.flux
            stocks[a], stocks[b] = moved.left, moved.right
            coeff[labels[b]][i] += d
            coeff[labels[a]][i] -= d
            labels[a], labels[b] = labels[b], labels[a]
        assert stocks == before and all(labels[k] == k for k in owners)
        assert all(not any(coeff[k]) for k in owners if k not in start)
        assert coeff[start[0]] == weights and coeff[start[1]] == [-x for x in weights]
        assert net == [sign * 3 * w for w in weights]
    return len(owners) - 2


def record():
    pairs, patches, runs = source.source_data()
    (idx,) = [i for i, p in enumerate(pairs) if p[:2] == FACES]
    pair, p, run = pairs[idx], patches[idx], runs[idx]
    assert pair[2:7] == [7, 2, 6, 12, -3] and p["complete"] and p["ids"][:2] == FACES
    assert source.sharp_copy(p, SEED, 0) == p["e"]
    edges = [(r[0], r[3]) for r in pair[8]]
    (i,) = [i for i, row in enumerate(p["taps"][: len(edges)]) if row[-1]]
    assert p["before"][i] == -3 and p["e"][i] == 3
    start = edges[i]
    u = [2, -1] + [0] * (len(p["corners"]) - 2)
    N = sum(Q(k * z * z, 6) for k, z in zip(p["corners"], u, strict=True))
    incidence = list(zip(p["left"], p["right"], strict=True))
    weights = [u[a] - (u[b] if b >= 0 else 0) for a, b in incidence]
    assert weights == [r[7] for r in pair[8]] + [0] * (len(incidence) - len(edges))
    sums = [0] * len(u)
    for (a, b), z in zip(incidence, weights, strict=True):
        sums[a] += z
        if b >= 0:
            sums[b] -= z
        else:
            assert not z
    lam = pair[2]
    assert N == 6 and all(
        6 * s == lam * z * k for s, z, k in zip(sums, u, p["corners"], strict=True)
    )
    w = weights[: len(edges)]
    assert sum(x * x for x in weights) == lam * N
    assert edges == [(t[0], t[3]) for t in p["taps"][: len(edges)]]
    word = circuit(edges, start, incidence)
    spectators = verify(edges, start, word, w)
    kappa = source.KAPPA
    omega = sqrt(lam * (1 - lam / 36))
    vis = exp(-9 * lam * int(N) / (kappa * omega))
    x, y = Q(sum(z * e for z, e in zip(weights, p["e"], strict=True))), Q(0)

    def work(sign):
        diff = sum(
            (e + sign * 3 * z) ** 2 - e**2 for z, e in zip(weights, p["e"], strict=True)
        )
        return str(Q(diff, 2 * kappa))

    lines = []
    for value in dict(run["shots"])[0][:5]:
        assert x == Q(value)
        lines.append(
            dict(
                X=str(x),
                Y=str(y),
                lower_transfer=round((1 - vis * cos(6 * float(y) / kappa)) / 2, 12),
            )
        )
        y -= x / 3
        x += lam * y / 3
    metadata = json.loads((source.CAT / "rest_term/readings.json").read_bytes())
    return dict(
        release=source.RELEASE,
        run=source.RUN,
        manifest_sha256=source.PIN,
        seed=SEED,
        hashes={k: v for k, v in metadata.items() if k.endswith("_sha256")},
        faces=FACES,
        shot=0,
        formed=list(start),
        edges=[list(e) for e in edges],
        drive=[3 * z for z in w],
        restored_spectators=spectators,
        bookings=[list(e) for e in word],
        u=u[:2],
        lam=lam,
        N=int(N),
        kappa=kappa,
        energy=str(source.energy(Q(lines[0]["X"]), 0, lam, N)),
        opening_work=[work(1), work(-1)],
        radians_per_record=round(acos(1 - lam / 18), 12),
        visibility=round(vis, 12),
        direct=lines,
    )


if __name__ == "__main__":
    print(json.dumps(record(), indent=2))
