"""Recover each comparison geometry from home stock counts and one echo record.

Use no chart, schedule, calibration of the mirrors, private label key,
charge trajectory or other receiver's readings in this inversion.
"""

import json
from collections import deque
from itertools import combinations
from math import sqrt

import numpy as np

from .compass_map import GRAM, stock
from .registration import HERE, digest

RAW = HERE / "echo_atlas.json"
PLAN = HERE / "echo_map.json"
SIZE = 27
SITES = 9
CUT = 1e-4
EPS = 1e-12


def read_returns(data):
    rows = np.array(data["responses"]) * EPS
    assert rows.shape == (1 + SIZE * 2 + SIZE * (SIZE - 1) * 2, 7)
    plus, minus = rows[1 : 1 + SIZE * 2].reshape(SIZE, 2, 7).transpose(1, 0, 2)
    odd = (plus - minus) / 2
    even = (plus + minus) / 2 - rows[0]

    def first(z):
        (where,) = np.nonzero(abs(z) > 2 * EPS)
        if not len(where) or abs(z[where[0]]) < 1e-8:
            raise ValueError("Unresolved mirror")
        return int(where[0] + 1)

    delay = []
    flight = []
    for a, b in zip(odd, even, strict=True):
        o, e = first(a), first(b)
        w = e - o - 1
        r = (o - w) // 2
        if w < 0 or o - w != 2 * r or r not in (1, 2):
            raise ValueError("Incompatible echo times")
        delay.append(w)
        flight.append(r)
    diag = np.array([b[first(b) - 1] for b in even])
    if min(diag) <= 2 * EPS:
        raise ValueError("A mirror lacks a positive self return")
    blocks = rows[1 + 2 * SIZE :].reshape(-1, 4, 7)
    corr = np.eye(SIZE)
    uncert = []
    mixed = []
    for (i, j), block in zip(combinations(range(SIZE), 2), blocks, strict=True):
        k = flight[i] + flight[j] + delay[i] + delay[j]
        signal = np.array([1, -1, -1, 1]) @ block / 4
        if max(abs(signal[:k])) > EPS:
            raise ValueError("Early mixed reply")
        v = abs(signal[k])
        x, y = diag[i], diag[j]
        c = v / (2 * sqrt(x * y))
        lo = max(v - EPS, 0) / (2 * sqrt((x + 2 * EPS) * (y + 2 * EPS)))
        hi = (v + EPS) / (2 * sqrt((x - 2 * EPS) * (y - 2 * EPS)))
        if lo <= CUT <= hi or lo > 1:
            raise ValueError("Indeterminate comparison")
        uncert.append(hi - lo)
        if lo > CUT:
            mixed.append(v)
        corr[i, j] = corr[j, i] = c
    return {
        "lags": delay,
        "arrival": flight,
        "self_min": min(diag),
        "mixed_min": min(mixed),
        "error": max(uncert),
        "largest_blank": np.max(corr[corr < CUT]),
        "weakest": np.min(corr[corr > CUT]),
    }, corr


def contacts(corr):
    links = {}
    quality = {}
    for i, j in combinations(range(SITES), 2):
        x, y = 3 * i, 3 * j
        block = corr[x : x + 3, y : y + 3]
        u, v = np.where(block < CUT)
        if len(u) != 2:
            assert len(u) in (5, 9)
            continue
        if len(set(u)) != 2 or len(set(v)) != 2:
            raise ValueError("Ambiguous side port")
        (a,) = set(range(3)) - set(u)
        (b,) = set(range(3)) - set(v)
        perm = [b] * 3
        for k, l in zip(u, v, strict=True):
            perm[k] = int(l)
        assert abs(block[a, b] - 1) < CUT
        links[i, j] = (a, perm)
        quality[i, j] = min(corr[x + a, x : x + 3].min(), corr[y + b, y : y + 3].min())
    return links, quality


def develop(edges, links):
    # Flat transitions, one negative permutation per shared passage.
    shifts = {i: [] for i in range(SITES)}
    for i, j in edges:
        q, perm = links[i, j]
        shifts[i].append((j, q, perm))
        shifts[j].append((i, perm[q], np.argsort(perm)))
    coords = {0: np.zeros(3, dtype=int)}
    frame = {0: np.eye(3, dtype=int)}
    todo = deque([0])
    while todo:
        i = todo.popleft()
        for j, k, perm in shifts[i]:
            u = coords[i] + frame[i][k]
            v = np.empty((3, 3), dtype=int)
            v[perm] = -frame[i]
            if j not in coords:
                coords[j] = u
                frame[j] = v
                todo.append(j)
            elif tuple(coords[j]) != tuple(u) or not np.array_equal(frame[j], v):
                return None
    if len(coords) != SITES:
        return None
    return tuple(tuple(int(a) for a in coords[i]) for i in range(SITES))


def candidates(links):
    maps = {}
    for total in range(SITES - 1, len(links) + 1):
        for subset in combinations(links, total):
            words = develop(subset, links)
            if words is not None:
                maps.setdefault(words, []).append(subset)
    return maps


def crossing(edge, links):
    i, j = edge
    a, perm = links[edge]
    return [3 * i + a, 3 * j + perm[a]]


def forecast(data):
    cell = stock(data["stock"], data["arms"])
    meter, corr = read_returns(data)
    links, quality = contacts(corr)
    maps = candidates(links)

    # Best worst-case split on distinct placements. Prefer the crossing
    # with the faintest independent side response on a tie.
    def score(edge):
        no = sum(any(edge not in f for f in branch) for branch in maps.values())
        yes = sum(any(edge in f for f in branch) for branch in maps.values())
        return max(no, yes), quality[edge]

    query = min(links, key=score)
    control = max(links, key=quality.get)
    choices = [u for u, b in maps.items() if any(query not in f for f in b)]
    if len(choices) != 1:
        raise ValueError("A negative exchange would not determine placement")
    words = np.array(choices[0])
    gram = np.array(cell["gram"])
    sites = words @ np.linalg.cholesky(gram)
    ds = np.linalg.norm(sites[None] - sites[:, None], axis=2)
    steps = np.abs(words[None] - words[:, None]).sum(axis=2)
    bound = GRAM * steps**2
    assert np.linalg.matrix_rank(words) == 3
    return {
        "stock": cell,
        "meter": meter,
        "contacts": len(links),
        "graphs": sum(map(len, maps.values())),
        "maps": len(maps),
        "test": crossing(query, links),
        "control": crossing(control, links),
        "worst": score(query)[0],
        "priority": quality[query],
        "absence": {
            "words": words.tolist(),
            "sites": sites.tolist(),
            "distances": ds.tolist(),
            "squared_error": bound.tolist(),
        },
    }


def make():
    raw = json.loads(RAW.read_bytes())
    assert raw["bins"] == 10**12 and raw["trials"] == 2**48
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "record": digest(RAW),
        "surveys": {k: forecast(d) for k, d in raw["surveys"].items()},
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
