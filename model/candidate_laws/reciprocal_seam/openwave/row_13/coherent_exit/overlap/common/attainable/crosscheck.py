"""Numerical cross-check of the positive split on signed native source words.

Run the crosscheck module from the research root as described in README.md.
The adjacent Collider supplies the pinned local exchange and repair columns.
The 63 routes, weights, chosen probe, loop impulses and common calendar are inputs.
No use of attainable.arms, attainable.score or the residual estimate to compute
the signal. This numerical check is independent of the interval bound.

This calculates pointer lengths on fresh copies. At each final colour-resolved
word the two quadratures recover a modulus. This needs repeatable scalar phases,
including those of the apparatus. No equality of those phases is assumed. The
controller is assumed coherent, uncomputes its scratch records, and is supplied.
The field follows c2 with the c4/c5 vacuum and action unit 18. Loop compilation
and the cost of the supplied detector are separate from the two movement costs.
"""

import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise

import networkx as nx
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_13.coherent_exit import support
from model.candidate_laws.reciprocal_seam.openwave.row_13.coherent_exit.overlap.pairs import (
    chart,
)
from model.candidate_laws.reciprocal_seam.openwave.row_13.uniform_release import (
    measure as release,
)
from model.candidate_laws.reciprocal_seam.openwave.row_13.uniform_source import (
    measure as source,
)
from model.candidate_laws.reciprocal_seam.openwave.row_13.weak_partner_binding.measure import (
    HOST,
    Q,
    Direct,
)

HERE = support.HERE / "overlap/common/attainable"


def launch(graph, words, C, area):
    """Keep the full signed 48-word source, the original delivery and its kicks."""
    station = Direct(
        graph, release.Meter(graph), release.native_columns(None), HOST, (0, 9)
    )
    state = source.build(station)
    arrival = source.move(station, state, source.CHARGED, source.spanning(station))
    arms = [{} for _ in words]
    kicks = {}
    for (material, shift, _), (x, y) in arrival.items():
        if material[9] != 5:
            continue
        colour = tuple(material[t] for t in source.CHARGED)
        j = words.index(tuple(Q[t] for t in colour))
        assert colour not in arms[j] and x * x - x * y + y * y == 3
        arms[j][colour] = x + y * np.exp(2j * np.pi / 3)
        assert kicks.setdefault(j, shift) == shift
    assert len(kicks) == 81 and all(len(entry) == 48 for entry in arms)
    pre_file = release.HERE.parent / "gradient_release/impulses.json"
    pre = np.asarray(json.loads(pre_file.read_bytes())["impulses"]) @ C.T
    post = (
        np.asarray(json.loads((release.HERE / "word.json").read_bytes())["post"]) @ C.T
    )
    E = np.tile(np.asarray(station.base, dtype=float), (81, 1))
    B = np.zeros((81, len(area)))
    for t in range(-10, 11):
        if t <= 0:
            E -= station.q[list(release.OLD)].astype(float) @ pre[-t]
        if t == 0:
            E += np.asarray([kicks[i] for i in range(81)])
        if t >= 0:
            E += np.asarray(words) @ post[t]
        if t < 10:
            step(E, B, C, area)
    return arms, E, B


def step(E, B, C, area):
    B -= E @ C / (3 * area)
    E += B @ C.T / 3


def work(E, B, C, area):
    return ((E**2).sum(1) + (B**2) @ area - ((E @ C) * B).sum(1) / 3) / 18


def swap(tags, charge, edges, a, b):
    u, v = sorted((a, b))
    q_u, q_v = (0 if tags[x] < 0 else charge[tags[x]] for x in (u, v))
    tags[a], tags[b] = tags[b], tags[a]
    return edges.index((u, v)), q_v - q_u


def movement(graph, words, routes, end, arms, E0, B0, C, area):
    edges = sorted(graph.edges)
    index = [j for i, j, *_ in routes]
    E, B = E0[index], B0[index]
    start = work(E, B, C, area)
    tags = [dict.fromkeys(graph, -1) for _ in routes]
    for row in tags:
        row.update(zip(source.CHARGED, range(10), strict=True))
    for group in (2, 3):
        for m, route in enumerate(routes):
            for a, b in route[group]:
                e, kick = swap(tags[m], words[index[m]], edges, a, b)
                E[m, e] += kick
        rise = work(E, B, C, area) - start
        assert np.max(rise) < 1e-6
        print("work rise range", group - 1, float(min(rise)), float(max(rise)))
        if group == 2:
            for _ in range(2108):
                step(E, B, C, area)
    signed = []
    for row, (i, j, *_) in zip(tags, routes, strict=True):
        order = [row[k] for k in end]
        assert sorted(order) == list(range(10))
        assert tuple(words[j][k] for k in order) == words[i]
        signed.append(
            {tuple(colour[k] for k in order): z for colour, z in arms[j].items()}
        )
    return signed, E, B


def detector(graph, words, routes, end, signed, E, B, C, area, loops, weights):
    """Transposition on the actual tree, then ten intervals and eleven kicks."""
    tree = nx.bfs_tree(graph, 13, sort_neighbors=sorted).to_undirected()
    edges = sorted(graph.edges)
    phases = Counter()
    terms = []
    total = sum(v * v for v in weights.values())
    for m, (i, j, *_) in enumerate(routes):
        for n, (h, k, *_) in enumerate(routes):
            changes = [u for u in range(10) if words[i][u] != words[h][u]]
            if len(changes) != 2:
                continue
            p, q = changes
            seq = list(pairwise(nx.shortest_path(tree, end[p], end[q])))
            tags = dict.fromkeys(graph, -1)
            tags.update(zip(end, range(10), strict=True))
            shift = np.zeros(len(edges))
            for a, b in seq + seq[:-1][::-1]:
                e, kick = swap(tags, words[i], edges, a, b)
                shift[e] += kick
            order = [tags[t] for t in end]
            assert sorted(order) == list(range(10))
            term = 0.0
            for colour, z in signed[m].items():
                other = signed[n][tuple(colour[t] for t in order)]
                phases[round(np.angle(other / z) * 3 / np.pi) % 6] += 1
                term += abs(z * other) / (3 * 48)
            terms.append((m, n, shift, j == k, term * weights[i] * weights[h] / total))
    assert len(phases) == 6 and sum(phases.values()) == 20736
    print("launch phase multiples of pi/3", dict(sorted(phases.items())))
    m, n, shifts, same_input, factors = map(np.asarray, zip(*terms))
    cur = loops @ C[:, :26].T
    K = C / np.sqrt(area)
    values, V = np.linalg.eigh(K.T @ K)
    lam, V = values[1:], V[:, 1:]
    omega = np.sqrt(lam * (1 - lam / 36))
    assert abs(values[0]) < 1e-10 and 1 < min(omega) <= max(omega) < 3
    U = K @ V / np.sqrt(lam)

    def score(sign):
        electric, magnetic = E[m] - E[n] + shifts, B[m] - B[n]
        for t in range(11):
            electric += sign * (cur[n, t] - cur[m, t])
            if t < 10:
                step(electric, magnetic, C, area)
        e = electric @ U
        b = (magnetic * np.sqrt(area)) @ V
        assert np.max(abs(electric - e @ U.T)) < 1e-9
        assert np.max(abs(magnetic @ area)) < 1e-9
        gain = np.exp(
            -np.sum((e**2 + b**2 - e * b * np.sqrt(lam) / 3) / (72 * omega), axis=1)
        )
        return gain * factors

    signal = score(1)
    return signal.sum(), signal[same_input].sum(), score(0).sum(), score(-1).sum()


def main():
    record = json.loads((HERE / "receipt.json").read_bytes())
    data, graph = support.source()
    assert record["level1_manifest_sha256"] == data["level1_manifest_sha256"]
    assert record["release"] == data["release"] == "20261203-electric-seams-v1"
    raw = (HERE.parent / "receipt.json").read_bytes()
    programme = (HERE / "loops.json").read_bytes()
    assert sha256(raw).hexdigest() == record["sharp_sha256"]
    assert sha256(programme).hexdigest() == record["loops_sha256"]
    block = json.loads(raw)["positive"]
    routes = block["assignments"]
    end = record["occupied"]
    order = list(support.partitions(tuple(range(9))))[block["partition"]]
    assert end == [block["placement"][j] for j in order] + [9]
    assert not nx.is_connected(graph.subgraph(end[:9]))
    assert block["wait"] == record["delay"] == 2108
    weights = dict(record["weights"])
    assert len(routes) == len(weights) == len({r[0] for r in routes}) == 63
    loads = Counter()
    for i, j, *_ in routes:
        loads[j] += weights[i] ** 2
    M = max(loads.values())
    p = Fraction(sum(loads.values()), 81 * M)
    assert len(loads) == 15 and M == record["controller_M"]
    assert p == Fraction(record["given_herald"])
    assert p / 108 == Fraction(record["including_herald"])
    words = list(support.sharp_words(1))
    C, corners = chart(graph)
    C, area = C.astype(float), np.array(corners) / 6
    arms, E0, B0 = launch(graph, words, C, area)
    print("mean release work", float(work(E0, B0, C, area).mean()))
    signed, E, B = movement(graph, words, routes, end, arms, E0, B0, C, area)
    signal, tape, bare, wrong = detector(
        graph,
        words,
        routes,
        end,
        signed,
        E,
        B,
        C,
        area,
        np.array(json.loads(programme)),
        weights,
    )
    assert (
        float(Fraction(record["score_lower"]))
        < signal
        < float(Fraction(record["score_upper"]))
    )
    assert 0 <= tape < float(Fraction(record["input_tape_upper"])) < 7
    assert bare < record["no_loops_upper_millionths"] / 1e6 < 7
    assert wrong < 7
    print(
        "conditional, input copy, omitted loops, reversed loops",
        *map(float, (signal, tape, bare, wrong)),
    )
    print(
        "split per herald, split per prepared attempt, score per herald",
        float(p),
        float(p / 108),
        float(p) * signal,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run the numerical controls without Python optimization")
    main()
