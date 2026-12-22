"""Rebuild relay sensitivities from the higher endpoint at receiver 1279.

From the repository root, supply an output directory and the five survey roots.

    python -m model.candidate_laws.unison_shuttle.relays.audit \\
        ../temp/shuttle-20261219/energy/relays-audit \\
        ../runs/shuttle-L3-{717002,818010,919006,1020040,1130007}

Only Y and Ynext are opening means. The terminal Ynext is a zero placeholder.
The close column gives the actual unadjusted closing meter, including at stop.
The two integer columns in sensitivity() bound a dependence within one write.
They are never treated as measurements or carried into a later write.
"""

from collections import deque
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np

from ...chime import sphere
from ..transit import surveys

HERE = Path(__file__).parent
PINS = (
    *surveys.ARCHIVES,
    ("shuttle/L3-1130007/quiet", HERE.parent / "beacon" / "fresh_l3"),
)
TYPES = dict(
    t="<i4",
    src="<i4",
    e="<i4",
    delta="i1",
    s="i1",
    d="i1",
    f="i1",
    Y="<f8",
    Ynext="<f8",
    close="<f8",
)


def topology(faces):
    owners = {}
    neighbours = {}
    for h, (x, y, z) in enumerate(faces):
        for i, j in ((x, y), (y, z), (z, x)):
            owners.setdefault(tuple(sorted((i, j))), []).append(h)
            neighbours.setdefault(i, set()).add(j)
            neighbours.setdefault(j, set()).add(i)
    links = sorted(owners)
    ends = [tuple(owners[p]) for p in links]
    by_home = [{} for _ in faces]
    for edge, (i, j) in enumerate(ends):
        assert i < j
        by_home[i][j] = by_home[j][i] = edge
    assert all(len(d) == 3 for d in by_home)
    # Distances on corner graph, independent of the home adjacency graph.
    n = len(neighbours)
    dist = np.full((n, n), -1, dtype=int)
    for start in range(n):
        queue = deque([start])
        row = dist[start]
        row[start] = 0
        while queue:
            a = queue.popleft()
            for b in neighbours[a]:
                if row[b] < 0:
                    row[b] = row[a] + 1
                    queue.append(b)
    assert dist.min() == 0 and dist.max() < 127
    u, v = np.asarray(links).T
    nearest = np.minimum(dist[u], dist[v])
    return ends, by_home, np.minimum(nearest[:, u], nearest[:, v]).astype(np.int8)


def ancestry(sources, order, ends, by_home):
    """Flood forward along both appointments. A second origin stays mixed."""
    owner = {}
    stack = [(e, e) for e in sources]
    while stack:
        e, src = stack.pop()
        if e in owner:
            if owner[e] == src or owner[e] == -1:
                continue
            src = -1
        owner[e] = src
        a, b = ends[e]
        for i, j in ((a, b), (b, a)):
            visits = order[i]
            pos = visits.index(j)
            if pos < 2:
                stack.append((by_home[i][visits[pos + 1]], src))
    return owner


def sensitivity(sources, order, words, lo, hi, ends, by_home, *, with_ancestry=False):
    owner = ancestry(sources, order, ends, by_home)

    def incoming(i, j, old, src):
        pos = order[i].index(j)
        if pos:
            prev = by_home[i][order[i][pos - 1]]
            if prev in owner:
                assert owner[prev] == src
                return evaluate(prev)[int(i == ends[prev][1])]
        return old, old

    @lru_cache(maxsize=None)
    def evaluate(e):
        src = owner[e]
        assert src >= 0
        i, j = ends[e]
        # Higher endpoint records its own incoming and outgoing loads first.
        code = int(words[j, order[j].index(i)])
        b, a, y, x = (code // k % 3 for k in (27, 9, 3, 1))
        f = b - y
        assert x - a == f
        left = incoming(i, j, a, src)
        right = incoming(j, i, b, src)
        if src == e:
            assert (a + b) % 2 == 1 and order[i][0] == j and order[j][0] == i
            wins = (1, 0)
        else:
            wins = (int(lo[e] > hi[e]),) * 2
        total = (left[0] + right[0], left[1] + right[1])
        lower = tuple((n + k) // 2 for n, k in zip(total, wins, strict=True))
        higher = (total[0] - lower[0], total[1] - lower[1])
        branch = int(hi[src] > lo[src])
        assert lo[src] != hi[src]
        assert (left[branch], right[branch], lower[branch], higher[branch]) == (
            a,
            b,
            x,
            y,
        )
        delta = (lower[0] - left[0]) - (lower[1] - left[1])
        return lower, higher, delta, f

    out = []
    for e, src in owner.items():
        if src >= 0:
            _, _, delta, f = evaluate(e)
            if delta:
                out.append((src, e, delta, 1 if lo[src] > hi[src] else -1, f))
    evaluate.cache_clear()
    assert sum(src == e for src, e, *_ in out) == len(sources)
    return (sorted(out), owner) if with_ancestry else sorted(out)


def extract(info, tape):
    ends, by_home, dist = topology(info["faces"])
    T = info["passes"]
    words = sphere._codes(info).reshape(len(by_home), T, 3)
    lo, hi, lab = (tape[k] for k in ("lo", "hi", "lab"))
    # Only inspect the higher member of a first-slot odd comparison.
    first = words[:, :, 0].T
    odd = (first // 27 + first // 9 % 3) % 2 == 1
    high = np.arange(len(by_home))
    result = []
    for k in range(1, T):
        earlier = lab[k, :, 0]
        cand = np.flatnonzero(odd[k] & (high > earlier) & (earlier[earlier] == high))
        if not cand.size:
            continue
        sources = [by_home[j][earlier[j]] for j in cand]
        pairs = sensitivity(
            sources, lab[k].tolist(), words[:, k], lo[k], hi[k], ends, by_home
        )
        radius = dist[sources].min(axis=0)
        for src, e, delta, sign, f in pairs:
            y = (lo[k, e] + hi[k, e]) / 2
            next_y = (lo[k + 1, e] + hi[k + 1, e]) / 2 if k + 1 < T else 0.0
            result.append(
                (
                    k + 1,
                    src,
                    e,
                    delta,
                    sign,
                    radius[e],
                    f,
                    y,
                    next_y,
                    tape["close"][k, e],
                )
            )
    return {
        name: np.fromiter((r[i] for r in result), dtype=dtype, count=len(result))
        for i, (name, dtype) in enumerate(TYPES.items())
    }


def run(target, *roots):
    target.mkdir(exist_ok=True, parents=True)
    for root, (key, pin) in zip(roots, PINS, strict=True):
        info, tape, digest = surveys.open_survey(root, 1279)
        assert digest == sha256((pin / "manifest.json").read_bytes()).hexdigest()
        seed = key.split("-")[1].split("/")[0]
        data = extract(info, tape)
        np.savez_compressed(target / (seed + ".npz"), **data)
        print(seed, len(data["t"]), "rows at 1279", digest, flush=True)
        del info, tape, data


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
