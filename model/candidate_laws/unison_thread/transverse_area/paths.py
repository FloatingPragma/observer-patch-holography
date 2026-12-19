"""Read one complete, isolated, signed crossing from either end."""

from collections import Counter
import json
from pathlib import Path

import numpy as np

from ..compass import archive
from ..ranging import packet
from ..radial import project

HERE = Path(__file__).parent
UNIT = 10**6


def launch(words, peers, t, a):
    """Follow a non-single load at close t, allowing no other deviation."""
    q = int(words[a, 0]) // 27
    if q == 1:
        raise ValueError("empty launch")
    path = [a]
    k = 0
    while k < 3:
        c = int(words[a, k])
        if c // 27 != q:
            raise ValueError("lost departure")
        if c // 9 % 3 != 1:
            return "like" if c // 9 % 3 == q else "cancel"
        if c // 3 % 3 == 1:
            m = int(peers[a, k])
            k = peers[m].tolist().index(a)
            a = m
            path.append(a)
        k += 1
    if words[a, -1] // 3 % 3 != q:
        raise ValueError("lost arrival")
    return (t, q - 1, tuple(path)) if len(path) > 1 else "wait"


def arrive(words, peers, t, b):
    """Read incoming transfer words backwards from each non-single ending."""
    j = b
    slot = 2
    amount = int(words[j, slot]) % 9 // 3
    path = [j]
    while slot >= 0:
        before, after = divmod(int(words[j, slot]), 9)
        if after != 3 * amount + 1:
            return None
        if before == 3 + amount:
            p = int(peers[j, slot])
            slot = int(np.flatnonzero(peers[p] == j).item())
            path.append(p)
            j = p
        elif before != after:
            raise ValueError("invalid predecessor")
        slot -= 1
    if len(path) > 1:
        return (t, amount - 1, tuple(reversed(path)))


def trace(words, peers):
    kept = []
    skipped = Counter()
    for t in range(22, len(words)):
        w, p = words[t], peers[t]
        f, b = [], []
        for i in np.flatnonzero(w[:, 0] // 27 != 1).tolist():
            x = launch(w, p, t, i)
            if isinstance(x, str):
                skipped[x] += 1
            else:
                f.append(x)
        for i in np.flatnonzero(w[:, -1] // 3 % 3 != 1).tolist():
            x = arrive(w, p, t, i)
            if x:
                b.append(x)
        if sorted(f) != sorted(b):
            raise ValueError("different traces")
        for row in f:
            if set(row[2]).isdisjoint((0, 1279)):
                kept.append(row)
            else:
                skipped["centre"] += 1
    return kept, dict(skipped)


def directions(info, check):
    v, _, _, _, _, dims, _, _ = project.frame(info, check)
    if dims[0] != 3:
        raise ValueError("different dipole")
    rows = v[:, :3]
    return rows / np.linalg.norm(rows, axis=1)[:, None]


def scores(first, second, routes):
    """Declared integer angular bounds with independent numerical comparisons."""
    chord = {}
    arc = {}
    for _, _, path in routes:
        for i, j in [(path[0], path[-1]), *zip(path, path[1:])]:
            if (i, j) in chord:
                continue
            if i == j:
                chord[i, j] = arc[i, j] = 0
                continue
            d = np.linalg.norm(first[i] - first[j])
            x, y = second[i], second[j]
            a = np.arctan2(np.linalg.norm(np.cross(x, y)), x @ y)
            if (
                abs(2 * np.sin(a / 2) - d) > 1e-10
                or abs(2 * np.arcsin(d / 2) - a) > 1e-10
            ):
                raise ValueError("unstable angular reading")
            chord[i, j] = int(np.floor(d * UNIT)) - 1
            arc[i, j] = int(np.ceil(a * UNIT)) + 1
    records = []
    for t, q, p in routes:
        edges = list(zip(p, p[1:]))
        direct = chord[p[0], p[-1]]
        bent = sum(chord[k] for k in edges)
        along = sum(arc[k] for k in edges)
        if direct > bent or not 0 < bent <= along:
            raise ValueError("invalid positive route")
        records.append((t, q, p, direct, bent, along))
    return records


def extract():
    groups = json.loads((archive.HERE / "late.json").read_bytes())["starts"]
    for k, key in enumerate(packet.keys()):
        words, peers, *_ = packet.read(key)
        info, _ = archive.inputs(key)
        if k == 0:
            first, second = directions(info, False), directions(info, True)
            head = info
        if any(info[j] != head[j] for j in ("neighbors", "faces")):
            raise ValueError("different geometry")
        routes, skipped = trace(words, peers)
        yield key, skipped, scores(first, second, routes), groups[key]
