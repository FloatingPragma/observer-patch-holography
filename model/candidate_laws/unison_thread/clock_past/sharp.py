"""Four actual sign events testing reflection of a candidate close order.

No field estimates or sign values enter selection. A second calculation
checks each selected directed comparison in both directions of traversal
and bounds the whole spherical triangles with outward integer arithmetic.
"""

from collections import defaultdict, deque
from functools import cache
import json
from math import asin, isqrt

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

from . import order

HERE = order.HERE
S = 10**12


def ranges(info):
    """All anchors, using the previous fixed-anchor chord bounds for selection."""
    faces = np.array(info["faces"])
    tri = order.travel.geometry.chart(info["faces"]).xyz[faces]
    unit = tri.sum(1)
    unit /= np.linalg.norm(unit, axis=1, keepdims=True)
    cap = np.arccos(np.clip((unit[:, None] * tri).sum(2).min(1), -1, 1))
    if cap.max() >= np.pi / 2:
        raise ValueError("wide patch")
    lo, hi = (np.empty((len(unit), len(unit))) for _ in range(2))
    for h in range(len(unit)):
        axis = unit[h] - unit
        axis /= np.maximum(1.0e-10, np.linalg.norm(axis, axis=1, keepdims=True))
        x = np.min(axis @ tri[h].T, axis=1)
        y = -np.max(np.einsum("ij,ikj->ik", axis, tri), axis=1)
        lo[h] = np.maximum(np.where((x > 0) & (y > 0), x + y, 0) - 1.0e-8, 0)
        theta = np.arccos(np.clip(unit @ unit[h], -1, 1))
        top = 2 * np.sin(np.minimum(np.pi, theta + cap[h] + cap) / 2)
        least = np.min(tri @ tri[h].T, axis=(1, 2))
        top = np.where(
            least > 0, np.minimum(top, np.sqrt(np.maximum(0, 2 - 2 * least))), top
        )
        hi[h] = np.minimum(2.0, top + 1.0e-8)
    for result, original in zip((lo, hi), order.distances(info), strict=True):
        np.testing.assert_allclose(result[order.A], original, rtol=0, atol=1e-12)
    return lo, hi


def versions(near, mask, lo, hi):
    """Filter out triples that cannot have both strict inequalities."""
    n = near.shape[0]
    g = csr_matrix(
        (np.ones(near.size), (np.repeat(np.arange(n), 3), near.ravel())), shape=(n, n)
    )
    dist = shortest_path(g, directed=False, unweighted=True).astype(int)
    table = defaultdict(list)
    for h, d in enumerate(dist):
        best = np.array([hi[h, d >= k].min() for k in range(d.max() + 1)] + [np.inf])
        candidates = np.flatnonzero(lo[h] > best[d + 1])
        i, j = np.where((lo[h, candidates, None] > hi[h]) & (d[candidates, None] < d))
        for b, c in zip(candidates[i], j, strict=True):
            table[int(b), int(c)].append(h)
    wins = []
    for (b, c), homes in table.items():
        for t in np.flatnonzero(mask[:, b] & mask[:, c]):
            past = []
            future = []
            for h in homes:
                margin = float(lo[h, b] - hi[h, c])
                for gap in range(dist[h, b], dist[h, c]):
                    if t >= gap and mask[t - gap, h]:
                        past.append((margin, int(t - gap), h))
                    if t + gap < len(mask) and mask[t + gap, h]:
                        future.append((margin, int(t + gap), h))
            for lower, p, i in past:
                for r, q, j in future:
                    if i != j:
                        wins.append((min(lower, r), int(t), b, c, p, i, q, j))
    return max(wins)


def reach(mode, near, indices, t, schedule, forward):
    """First available label distance to each signed midpoint event."""
    pair, levels = schedule
    active = np.zeros((len(near), len(indices)), bool)
    active[indices, np.arange(len(indices))] = True
    when = np.where(active, 0, len(levels) + 1)
    for gap in range(1, (len(levels) - t if forward else t + 1)):
        label = t + gap if forward else t + 1 - gap
        if mode == "opening" and forward:
            active |= np.any(active[near], axis=1)
        for ids in levels[label] if forward else reversed(levels[label]):
            i, j = pair[ids].T
            active[i] = active[j] = active[i] | active[j]
        if mode == "opening" and not forward:
            active |= np.any(active[near], axis=1)
        when[active & (when > gap)] = gap
        if active.all():
            break
    return when


def contacts(mode, near, mask, lo, hi, schedule):
    # Retrospective single midpoint label. The two outside events are free.
    t = 9
    idx = np.flatnonzero(mask[t])
    back = reach(mode, near, idx, t, schedule, False)
    forward = reach(mode, near, idx, t, schedule, True)
    size, n = mask.shape
    ticks = np.arange(size)[:, None]
    past = np.maximum.accumulate(np.where(mask, ticks, -1), axis=0)
    future = np.minimum.accumulate(np.where(mask, ticks, size)[::-1], axis=0)[::-1]
    wins = []
    for k, b in enumerate(idx):
        v = back[:, k]
        w = forward[:, k]
        p = np.where(v > t, -1, past[np.maximum(0, t - v), np.arange(n)])
        q = np.where(
            t + w >= size, size, future[np.minimum(size - 1, t + w), np.arange(n)]
        )
        margin = lo[:, b, None] - hi[:, idx]
        left = np.where((p[:, None] >= 0) & (back > t - p[:, None]), margin, -1)
        right = np.where((q[:, None] < size) & (forward > q[:, None] - t), margin, -1)
        best_p = left.argmax(0)
        best_q = right.argmax(0)
        z = np.arange(len(idx))
        gap = np.minimum(left[best_p, z], right[best_q, z])
        for a in np.flatnonzero((gap > 0) & (best_p != best_q)):
            i, j = best_p[a], best_q[a]
            wins.append(
                (
                    float(gap[a]),
                    t,
                    int(b),
                    int(idx[a]),
                    int(p[i]),
                    int(i),
                    int(q[j]),
                    int(j),
                )
            )
    return max(wins)


def root_up(n):
    j = isqrt(n)
    return j + int(j * j != n)


def up(a, b):
    return -((-a) // b)


def gram(info):
    """Recover the unnormalized barycentric labels from successive midpoints."""
    faces = order.sphere.sphere(0).tolist()
    links = [set() for _ in range(12)]
    for f in faces:
        for a in f:
            links[a].update(set(f) - {a})
    labels = [tuple(int(i == j) * 8 for i in range(12)) for j in range(12)]
    for level in (1, 2, 3):
        s = order.sphere.sphere(level).tolist()
        additions = {}
        for h, (i, j, k) in enumerate(faces):
            (u, a, b), (v, c, d), (w, e, f), inside = s[4 * h : 4 * h + 4]
            if (u, v, w, a, c, e) != (i, j, k, d, f, b) or inside != [a, c, e]:
                raise ValueError("wrong refinements")
            for middle, left, right in ((a, i, j), (c, j, k), (e, k, i)):
                raw = [x + y for x, y in zip(labels[left], labels[right], strict=True)]
                candidate = tuple(x // 2 for x in raw)
                if (
                    sum(candidate) != 8
                    or additions.setdefault(middle, candidate) != candidate
                ):
                    raise ValueError("bad midpoint")
        labels.extend(
            [additions[z] for z in range(len(labels), len(labels) + len(additions))]
        )
        faces = s
    if faces != info["faces"]:
        raise ValueError("wrong subdivision")
    r = isqrt(S * S // 5)

    @cache
    def raw(i, j):
        # Entries are 1, 1/sqrt(5), -1/sqrt(5) or -1.
        a = b = 0
        for u, x in enumerate(labels[i]):
            if x:
                for v, y in enumerate(labels[j]):
                    if not y:
                        continue
                    if u == v:
                        a += x * y
                    elif v in links[u]:
                        b += x * y
                    elif links[u] & links[v]:
                        b -= x * y
                    else:
                        a -= x * y
        low, high = sorted([b * r, b * (r + 1)])
        return a * S + low, a * S + high

    @cache
    def dot(i, j):
        lower, u = raw(i, j)
        d = isqrt(raw(i, i)[0] * raw(j, j)[0])
        e = root_up(raw(i, i)[1] * raw(j, j)[1])
        return (lower * S // (e if lower > 0 else d), up(u * S, d if u > 0 else e))

    return dot


def certificate(faces, dot, h, b, c):
    def radius2(i):
        m = min(dot(x, y)[0] for x in faces[i] for y in faces[i])
        if not 0 < m <= S:
            raise ValueError("nonlocal patch")
        return (S + 2 * m) // 3

    def cap(i):
        return isqrt(radius2(h) * radius2(i))

    # Upper cosine for H-B. Lower cosine for H-C.
    mx = max(dot(i, j)[1] for i in faces[h] for j in faces[b])
    mn = min(dot(i, j)[0] for i in faces[h] for j in faces[c])
    hi = max(mx, up(mx * S, cap(b)))
    lo = min(mn, mn * S // cap(c))
    small = isqrt(2 * S * (S - hi))
    large = root_up(2 * S * (S - lo))
    if small <= large:
        raise ValueError("no angular separation")
    rad = 2 * S * (small - large) // root_up(4 * S * S - large * large)
    return dict(
        upper_cos_B=hi,
        lower_cos_C=lo,
        lower_chord_B=small,
        upper_chord_C=large,
        gap=small - large,
        angle_gap=rad,
    )


def arrivals(lab, start, mode, forward):
    """Independent per-slot queue, seeded at one selected close."""
    t, h = start
    n = lab.shape[1]
    active = {h}
    result = np.full(n, len(lab) + 1 if forward else 0)
    result[h] = t
    for k in range(t, len(lab)) if forward else range(t - 1, 0, -1):
        peers = lab[k]
        old = set(active)
        if mode == "versions" or (mode == "opening" and forward):
            active.update(peers[list(active)].ravel())
        if mode != "versions":
            step = 1 if forward else -1
            pending = deque((i, 0 if forward else 2) for i in active)
            seen = set()
            while pending:
                i, s = pending.popleft()
                if (i, s) in seen:
                    continue
                seen.add((i, s))
                if s < 0 or s > 2:
                    active.add(i)
                else:
                    j = peers[i, s]
                    r = int(np.flatnonzero(peers[j] == i).item())
                    pending.extend(((i, s + step), (j, r + step)))
        if mode == "opening" and not forward:
            active.update(peers[list(active)].ravel())
        result[list(active - old)] = k + int(forward)
        if len(active) == n:
            break
    return result


def check(info, data, mode, events):
    lab = data["labels"]
    faces = info["faces"]
    if mode not in order.MODES or len({v[1] for v in events.values()}) != 4:
        raise ValueError("wrong witness")
    for t, h, s in events.values():
        if not 1 <= t <= len(lab) or not 0 <= h < len(faces) or s not in (-1, 1):
            raise ValueError("wrong event")
        words = data["words"][t - 1, h]
        if data["sign"][t - 1, h] != s or not order.trigger(words):
            raise ValueError("not an actual reading")
    if not events["P"][0] < events["B"][0] == events["C"][0] < events["Q"][0]:
        raise ValueError("not a bracket")
    bounds = {}
    for a, b in ("PB", "BQ", "PC", "CQ"):
        i, u, _ = events[a]
        j, v, _ = events[b]
        f = arrivals(lab, (i, u), mode, True)
        r = arrivals(lab, (j, v), mode, False)
        required = "C" not in (a, b)
        if (f[v] <= j) != required or (r[u] >= i) != required:
            raise ValueError("wrong reach")
        bounds[a + b] = [int(f[v]), int(r[u])]
    dot = gram(info)
    geom = {}
    for end in ("P", "Q"):
        geom[end] = certificate(
            faces, dot, events[end][1], events["B"][1], events["C"][1]
        )
    return dict(reach=bounds, integer_bounds=geom)


def report():
    info, data, meta = order.packet()
    if meta["seals"] != json.loads((HERE / "source.json").read_bytes())["receivers"]:
        raise ValueError("wrong deliveries")
    near = np.array(info["neighbors"])
    mask = data["sign"] != 0
    lo, hi = ranges(info)
    schedule = order.earliest(info, data["labels"])
    witnesses = {}
    for mode in order.MODES:
        best = (
            versions(near, mask, lo, hi)
            if mode == "versions"
            else contacts(mode, near, mask, lo, hi, schedule)
        )
        gap, t, b, c, p, i, q, j = best
        events = {
            name: [s + 1, h, int(data["sign"][s, h])]
            for name, (s, h) in zip(
                "PBQC", ((p, i), (t, b), (q, j), (t, c)), strict=True
            )
        }

        def bounds(h):
            lower, u = lo[h, b], hi[h, c]
            return [
                float(lower),
                float(u),
                float(lower - u),
                2 * (asin(lower / 2) - asin(u / 2)),
            ]

        witnesses[mode] = dict(
            events=events,
            screening_gap=gap,
            screening=dict(P=bounds(i), Q=bounds(j)),
            **check(info, data, mode, events),
        )
    return dict(
        packet=meta["file"],
        active=meta["seals"][0]["active_sha256"],
        scale=S,
        witnesses=witnesses,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
