"""Integer enclosures for individual receivers on complete ordinary screens."""

from collections import deque
from functools import cache
from pathlib import Path
from runpy import run_path
import json
import sys

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

HERE = Path(__file__).resolve().parent
DURATION = HERE.parents[3] / "duration"
FORECAST = run_path(str(DURATION / "forecast.py"))
GRID = run_path(str(DURATION.parent / "levels.py"))

K = 300_000
RADII = (16, 32, 64, 96)
SCALE = 10**12
RADIUS = 192


def screen(level):
    if level == 5:
        a = FORECAST["prepare"](5, seed=87491)
        assert a.names == list(range(20480))

        def contacts(u):
            return tuple(-1 if v == a.sink else int(v) for v in a.near[u])

        return contacts

    assert level == 202
    assert all(h % 257 != 139 for h in FORECAST["physical"]()["PROTECTED"])
    assert GRID["protected"](level) == set(FORECAST["physical"]()["PROTECTED"])

    @cache
    def contacts(u):
        workers = (GRID["door"](level, u, k)[0] for k in range(3))
        return tuple(-1 if GRID["drains"](level, v) else v for v in workers)

    return contacts


def nearest_rim(contacts):
    seen = set()
    layer = {0}
    for r in range(31):
        candidates = [u for u in layer if -1 in contacts(u)]
        if candidates:
            return r, min(candidates)
        seen.update(layer)
        layer = {v for u in layer for v in contacts(u)} - seen
    raise AssertionError("No collector within the predicted working radius")


def receivers(contacts):
    layers = [{0}]
    seen = {0, -1}
    for _ in range(max(RADII)):
        following = {v for u in layers[-1] for v in contacts(u)} - seen
        layers.append(following)
        seen.update(following)
    return {r: min(layers[r]) for r in RADII}


def drain_distance(contacts, u):
    seen = {u}
    queue = deque([(u, 0)])
    while queue:
        v, d = queue.popleft()
        for w in contacts(v):
            if w == -1:
                return d + 1
            if w not in seen:
                seen.add(w)
                queue.append((w, d + 1))
    raise AssertionError("Missing collector")


def integer_weights(links):
    n = len(links)
    i, j = np.where(links < n)
    graph = sparse.csc_matrix((np.ones(len(i)), (i, links[i, j])), shape=(n, n))
    assert (graph != graph.T).nnz == 0
    solver = splu(3 * sparse.eye(n, format="csc") - graph)
    target = np.zeros(n, dtype=np.int64)
    target[0] = SCALE
    green = solver.solve(target.astype(float))
    guard = solver.solve(np.ones(n))
    for sign in (-1, 1):
        raw = np.maximum(0, green + sign * 6 * guard)
        assert np.isfinite(raw).all() and raw.max() < 10**16
        p = np.rint(raw).astype(np.int64)
        z = np.append(p, 0)[links]
        totals = z.sum(axis=1)
        assert (sign * (3 * p - totals - target) >= 0).all()
        residual = np.abs(3 * z - totals[:, None]).max(axis=1)
        yield sign, p, sum(map(int, residual))


def enclose(level, contacts, u):
    radius = None if level == 5 else RADIUS
    links, exterior, labels = FORECAST["collar"](contacts, u, radius)
    if level == 202:
        # The physical address check includes the source and all six first
        # neighbours in the two contact stars.
        for centre in (0, u):
            for v in (centre, *contacts(centre)):
                if v >= 0:
                    assert contacts(v) == FORECAST["neighbours"](v)
    else:
        assert not exterior.any()
    source = labels.index(0)
    d = drain_distance(contacts, u)
    limits = []
    for sign, p, error in integer_weights(links):
        # Each incremental issue to a particular door occurs <=31 times
        # per added unit on Level 202, by the 31-contact excursion bound.
        rim = sum(map(int, p * exterior))
        coefficient = int(p[source]) + (31 * rim if sign > 0 else 0)
        bound = 3 * K * coefficient + sign * error
        limits.append(
            dict(
                green=coefficient,
                error=error,
                rim=rim,
                receipts=sign * ((sign * bound) // SCALE),
            )
        )
    lo = max(limits[0]["receipts"], 0)
    hi = limits[1]["receipts"]
    assert 0 <= lo <= hi
    low = limits[0]
    assert low["green"] > 0

    # Uniform in the ready doors. Any such block has >=1 (or >=3) receipts.
    def window(n):
        return (low["error"] + (n - 1) * SCALE) // (3 * low["green"]) + 1

    return dict(
        window=window(1),
        turn=window(3),
        receiver=u,
        nearest=d,
        workers=len(labels),
        limits=limits,
        receipts=[lo, hi],
        visits=[(lo + 3 * d - 1) // (3 * d), min(K, hi)],
    )


def main():
    result = {}
    # Repeat using freshly rounded integer barriers, allowing for variation
    # in candidate weights if the certified receiver intervals agree.
    for level in (5, 202):
        contacts = screen(level)
        depth, near = nearest_rim(contacts)
        rim = enclose(level, contacts, near)
        assert rim["nearest"] == 1 and contacts(near).count(-1) == 1
        assert depth == {5: 17, 202: 21}[level]
        assert near == {5: 4385, 202: 4 * 4**202 + 211}[level]
        print("Rim", level, depth, near, rim["turn"], rim["receipts"], flush=True)
        result["rim" + str(level)] = rim
        result[level] = {}
        for r, u in receivers(contacts).items():
            result[level][r] = row = enclose(level, contacts, u)
            print(level, r, u, row["receipts"], row["visits"], flush=True)
    data = json.dumps(result, indent=2) + "\n"
    archive = HERE / "bounds.json"
    if "--record" in sys.argv:
        archive.write_text(data)
        return

    def conclusions(entries):
        if "limits" in entries:
            return {k: v for k, v in entries.items() if k != "limits"}
        return {k: conclusions(v) for k, v in entries.items()}

    assert conclusions(json.loads(data)) == conclusions(json.loads(archive.read_text()))


if __name__ == "__main__":
    assert __debug__
    main()
