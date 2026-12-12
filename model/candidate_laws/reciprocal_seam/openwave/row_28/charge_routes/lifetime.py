"""Check the serial charge budget, two complete journal depths and a detour test."""

from collections import deque
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[2] / "runs"
N = 20 * 4**202
LIMIT = 4400


def distances(links, origin):
    graph = {}
    for a, b in links:
        graph.setdefault(a, set()).add(b)
        graph.setdefault(b, set()).add(a)
    queue = deque([origin])
    levels = {origin: 0}
    while queue:
        u = queue.popleft()
        for v in graph.get(u, ()):
            if v not in levels:
                levels[v] = levels[u] + 1
                queue.append(v)
    return levels


def detours():
    """Test every missing-edge set of the regular octahedron, including trees."""
    faces = list(product((0, 1), (2, 3), (4, 5)))
    edges = sorted({e for f in faces for e in combinations(f, 2)})
    dual = {
        e: tuple(i for i, f in enumerate(faces) if set(e).issubset(f)) for e in edges
    }
    assert len(edges) == 12 and all(len(v) == 2 for v in dual.values())
    cases = 0
    for mask in range(2 ** len(edges)):
        absent = {e for i, e in enumerate(edges) if mask & (1 << i)}
        remaining = absent.copy()
        while remaining:
            vertices = set(distances(remaining, min(remaining)[0]))
            cluster = {e for e in remaining if e[0] in vertices}
            remaining -= cluster
            through = [dual[e] for e in edges if e not in cluster]
            bypass = [
                dual[e] for e in edges if e not in absent and vertices.intersection(e)
            ]
            near = {i for e in cluster for i in dual[e]}
            for a in near:
                region = distances(through, a)
                via = distances(bypass, a)
                for b in near.intersection(region):
                    if a < b:
                        assert via[b] <= 10 * len(cluster)
                        cases += 1
    return cases


def archived(readings, access):
    index = json.loads((RUNS / "manifest.json").read_text())
    assert index["release"] == readings["release"] == "20261203-electric-seams-v1"
    for row in index["runs"][:2]:
        name = "level" + str(row["level"])
        archive = RUNS / row["archive"]
        assert sha256(archive.read_bytes()).hexdigest() == row["archive_sha256"]
        with np.load(archive) as data:
            nb, primary = data["neighbors"], data["primary_rows"]
        links = {
            (a, int(b))
            for a, peers in enumerate(nb)
            for i, b in enumerate(peers)
            if int(primary[a, 4 + i]) >> 4 != 3
        }
        assert {(b, a) for a, b in links} == links
        assert len(links) == 2 * row["enrolled_seams"]
        comparison = readings["comparison"][name]
        receiver = comparison["readers"][0]
        d = distances(links, receiver)
        assert len(d) == comparison["component"]
        singles = [i for i in sorted(d) if primary[i, 0] == 1]
        assert receiver not in singles and singles == comparison["original_singles"]
        scan = comparison["scans"]["original"][str(receiver)]
        assert 2 * sum(d[i] for i in singles) == scan["exchanges"]
        depth = max(d.values())
        threshold = access["regions"][name]["first_crossing"]
        assert depth + 3 < threshold
        print(
            name,
            "productive, seal, generous, threshold",
            depth,
            depth + 1,
            depth + 3,
            threshold,
        )
    home = json.loads((RUNS / "level202-r7904/level202-central.json").read_text())
    assert home["last_exact_version"] == readings["observed_version"] == 7904
    assert home["origin_count"] == readings["observed_origins"] == 91149110


def large(access):
    v = N // 2 + 2
    p = 1 - Q(15, 16) ** 2
    bound = v * (1 + p) ** (5 * LIMIT + 1) / 2**LIMIT
    assert bound < Q(181, 10**112)
    base = 20 * (3 * (2**202 - 1)) + 19
    diameter = base * 10 * (LIMIT - 1)
    q = diameter + 3
    assert q < 17 * 10**66
    # Positive atanh series for log 3. Upper bound the remaining terms
    # by replacing their divisors by the first omitted divisor.
    x, terms = Q(1, 2), 230
    low = 2 * sum(x**j / j for j in range(1, 2 * terms, 2))
    high = low + 2 * x ** (2 * terms + 1) / ((2 * terms + 1) * (1 - x * x))
    target = Q("1.6309682414") * N / 4
    r = int(access["full"]["first_crossing"])
    assert (r - 1) * high < target < r * low
    assert 10**55 * q < r
    assert (q + 1) * high * 10**55 < target
    print("failure bound", float(bound), "diameter", diameter)
    print("minimum windows", (r + q - 1) // q)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    access = json.loads((HERE / "access.json").read_text())
    archived(json.loads((HERE / "readings.json").read_text()), access)
    large(access)
    print("octahedron ordered-by-index detour pairs", detours())
