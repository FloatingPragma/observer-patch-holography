"""Exact one-edge identities and the enrolled size of the Level 202 camera."""

from argparse import ArgumentParser
from collections import deque
from fractions import Fraction as Q
from hashlib import sha256
from itertools import permutations, product
import json
from math import ceil, floor
from pathlib import Path


A = [(0, 2), (0, 3), (1, 2), (1, 3)]
B = [(0, 1), (2, 3), (0, 4), (1, 4), (2, 4), (3, 4)]
RIGHT = (5, 6, 7, 8, 4)
TAGS = [
    [x + tuple(RIGHT[i] for i in y) for x, y in product(left, right)]
    for left, right in ((A, A), (B, A), (A, B))
]
CAMERA = "c0860409023144b2658b6594d4cee3328e08152ef3b2e1e2a25bf0213066e9be"
MANIFEST = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"


def moments(words, side):
    changes = [3 * sum(side[i] for i in w) for w in words]
    m = Q(sum(changes), len(words))
    return m, Q(sum(v * v for v in changes), len(words)) - m * m


def single_arm():
    splits = set()
    for side in product((0, 1), repeat=5):
        i, j, k, m, t = side
        x, y, z = (i - m) * (j - k), (i - k) * (j - m), (i - m) * (t - k)
        splits.add((x, y))
        # Check constant, linear and quadratic coefficients in an unknown
        # common field. Three evaluations determine each quadratic.
        for f in (-1, 0, 1):
            def w(r, s):
                return (f + 3 * (r + s)) ** 2

            assert w(i, j) + w(k, m) - w(i, k) - w(j, m) == 18 * x
            assert w(i, j) + w(k, m) - w(i, m) - w(j, k) == 18 * y
            assert w(i, t) + w(k, m) - w(i, k) - w(t, m) == 18 * z
        if 0 < sum(side) < 5:
            assert moments(B, side)[1] >= 2
    assert splits == {(0, 0), (1, 1), (0, -1), (-1, 0)}


def both_arms():
    assert [len(t) for t in TAGS] == [16, 24, 24]
    assert len({frozenset(w) for t in TAGS for w in t}) == 64
    for tag in TAGS:
        # Mean lower charge magnitudes at the nine positions.
        charges = [Q(3 * sum(i not in w for w in tag), len(tag)) for i in range(9)]
        if tag is TAGS[0]:
            assert charges[4] == 3 and charges.count(Q(3, 2)) == 8
        else:
            assert charges[4] == 1 and charges.count(Q(3, 2)) == charges.count(2) == 4
            assert sum(q * q for q in charges) / 3 == Q(26, 3)
    best = {}
    integer_best = 0
    for side in product((0, 1), repeat=9):
        stats = [moments(tag, side) for tag in TAGS]
        for i, j in permutations(range(3), 2):
            u, v = stats[i]
            U, V = stats[j]
            # Vertex of the concave quadratic in the common reference.
            m = V - 49 * v + Q(49, 48) * (U - u) ** 2
            assert m <= Q(73, 12)
            best[i, j] = max(m, best.get((i, j), m))
            # On an integral field with multiplier 5 the vertex moves.
            k = floor((U - 5 * u) / 4)
            for f in (k, k + 1):
                m5 = (f + U) ** 2 + V - 5 * ((f + u) ** 2 + v)
                assert m5 <= 6
                integer_best = max(integer_best, m5)
    assert max(best.values()) == Q(73, 12) and integer_best == 6
    # This one edge attains the bound. It need not be a whole circuit.
    f = -Q(289, 24)
    assert (f + 10) ** 2 + 2 - 49 * (f + 12) ** 2 == Q(73, 12)
    print("32 five-site cuts and 3072 ordered tag comparisons pass")
    print("Largest one-seam excess", max(best.values()))


def camera(path, manifest):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == CAMERA
    shot = json.loads(raw)
    assert shot["release"] == "20261203-electric-seams-v1"
    run = shot["run"]
    assert run == "level202-r3000"
    if manifest:
        data = manifest.read_bytes()
        assert sha256(data).hexdigest() == MANIFEST
        files = json.loads(data)["files"]
        assert files[f"{run}/material/rows.u8"]["sha256"] == shot["material_sha256"]
        assert files[f"{run}/level202-central-journal.npz"]["sha256"] == shot["journal_sha256"]
    nodes = {r[0]: r for r in shot["nodes"]}
    assert len(nodes) == len(shot["nodes"]) == 10210
    graph = {x: set() for x in nodes}
    for x, r in nodes.items():
        assert len(r[4]) == 3
        for i, (y, j, rank) in enumerate(zip(r[4], r[5], r[7], strict=True)):
            if y is not None and rank:
                assert (nodes[y][4][j], nodes[y][5][j], nodes[y][7][j]) == (x, i, rank)
                graph[x].add(y)
    root = shot["center"]
    assert root == 1569394661
    dist, queue = {root: 0}, deque([root])
    while queue:
        x = queue.popleft()
        for y in graph[x]:
            if y not in dist:
                dist[y] = dist[x] + 1
                queue.append(y)
    assert (len(dist), max(dist.values())) == (10153, 94)
    print("Connected owners", len(dist), "and maximum shortest distance", max(dist.values()))
    return len(dist) - 1, max(dist.values())


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("camera", type=Path)
    parser.add_argument("--manifest", type=Path)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run with Python assertions enabled")
    single_arm()
    both_arms()
    edges, radius = camera(args.camera, args.manifest)
    assert Q(1, 17) < Q(411, 6953) < Q(6, 101) < Q(413, 6951) < Q(5, 84)
    assert 17 * 5 - 84 == 1 and Q(206, 3476) == Q(103, 1738)
    assert Q(413, 2) < 1 + 3476 * Q(6, 101) < Q(415, 2)
    assert 2 * radius < 202 and 4 * radius < 3476
    needed = ceil((Q(6953, 2) - 49) * 21 / Q(73, 12))
    ceiling = 49 + Q(73, 12) * edges / 21
    assert edges < needed == 11832 and ceiling == Q(20929, 7)
    print("Sharp path lower limits 202 rounded and 3476 literal")
    print("Absolute work requires at least", needed, "links, camera allows", edges)
    print("Absolute heavy-to-light upper bound", ceiling)
    integral = [ceil((Q(6953, 2) - 5) * x / 6) for x in (23, 31)]
    assert integral == [13308, 17937]
    print("Integer work link bounds for means and sharp readings", *integral)


if __name__ == "__main__":
    main()
