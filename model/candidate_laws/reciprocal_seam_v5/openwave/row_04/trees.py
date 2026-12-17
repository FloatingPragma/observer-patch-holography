"""All induced trees of the central v5 panel. Exact one-colour contrasts."""

import json
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import numpy as np

from ...research.holography.receivers import stream

OUT = Path(__file__).with_suffix(".json")


def panel():
    run = stream.read_verified("manifest.json", stream.PIN, stream.ROOT)
    name = "catalogue/central.json"
    sha = run["files"][stream.SLICE + "/" + name]["sha256"]
    pairs = stream.read_verified(name, sha, stream.ROOT)
    depth = {
        tuple(sorted(x["owners"])): x["depth"] for x in pairs if x["kind"] != "abstain"
    }
    sites = {stream.PANEL[0]}
    while True:
        size = len(sites)
        for i, j in depth:
            if i in sites or j in sites:
                sites.update((i, j))
        if size == len(sites):
            break
    edges = sorted((e for e in depth if e[0] in sites), key=lambda e: (depth[e], e))
    for a, b in combinations(edges, 2):
        assert depth[a] != depth[b] or set(a).isdisjoint(b)
    return sha, sorted(sites), edges


def trees(sites, edges):
    """Select by mutual enrollment alone, with all internal chords retained."""
    for n in range(2, len(sites) + 1):
        for group in combinations(sites, n):
            idx = {v: i for i, v in enumerate(group)}
            links = [(idx[i], idx[j]) for i, j in edges if i in idx and j in idx]
            if len(links) != n - 1:
                continue
            comp = list(range(n))
            for a, b in links:
                x, y = comp[a], comp[b]
                if x == y:
                    break
                comp = [x if k == y else k for k in comp]
            else:
                yield group, links


def period(edges):
    """Columns are launches. Two integers per amplitude over 2^layers."""
    n = len(edges) + 1
    ends = [0] * n
    for i, j in edges:
        ends[i] = ends[j] = max(ends[i], ends[j]) + 1
    depth = max(ends)
    assert depth <= 6 and n <= 15
    x = np.eye(n, dtype=np.int64) * (1 << depth)
    y = np.zeros_like(x)
    for i, j in edges:
        r = x[i] - x[j]
        s = y[i] - y[j]
        assert not ((r + s) % 2).any()
        a, b = (r + s) // 2, (s - r) // 2
        x[i], x[j] = x[j] + a, x[i] - a
        y[i], y[j] = y[j] + b, y[i] - b
    return depth, x, y


def contrasts(edges):
    """Scale all probability columns to the same denominator at period four."""
    depth, x, y = period(edges)
    den = 1 << (8 * depth)
    p = x * x + y * y
    assert 2 * p.max() <= 1 << (2 * depth)
    a, b = x, y
    gaps = []
    for t in range(2, 5):
        copied = (a * a + b * b) @ p
        a, b = x @ a - y @ b, y @ a + x @ b
        free = a * a + b * b
        assert (free.sum(axis=0) == 1 << (2 * t * depth)).all()
        gaps.append((free - copied) << (2 * (4 - t) * depth))
    return np.stack(gaps), den


def report():
    sha, sites, edges = panel()
    sizes = Counter()
    first = Counter()
    branched = 0
    home = anywhere = Fraction(1)
    witness = None
    for group, links in trees(sites, edges):
        sizes[len(group)] += 1
        branched += max(Counter(k for e in links for k in e).values()) == 3
        delta, den = contrasts(links)
        diag = delta.diagonal(axis1=1, axis2=2)
        scores = abs(diag).max(axis=0)
        assert scores.min() > 0
        first.update((2 + (diag != 0).argmax(axis=0)).tolist())
        j = int(scores.argmin())
        value = Fraction(int(scores[j]), den)
        if value < home:
            home = value
            witness = {
                "panel": list(group),
                "launch": group[j],
                "period_writes": period(links)[0],
                "home_difference": [str(Fraction(int(x), den)) for x in diag[:, j]],
            }
        anywhere = min(
            anywhere, Fraction(int(abs(delta[:2]).max(axis=(0, 1)).min()), den)
        )
    return {
        "manifest_sha256": stream.PIN,
        "central_sha256": sha,
        "homes": sites,
        "induced_by_size": {str(n): k for n, k in sorted(sizes.items())},
        "branched": branched,
        "launches": sum(first.values()),
        "first_home_difference": {str(n): k for n, k in sorted(first.items())},
        "least_best_home": str(home),
        "least_best_over_receivers_by_three": str(anywhere),
        "worst_case": witness,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
