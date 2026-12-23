"""Replay the finite geometry comparisons on both pairs of pinned Rays releases."""

import json
from collections import Counter

import numpy as np
from flint import arb, ctx

from .caps import (
    BITS,
    N,
    calibrate,
    degrees,
    inner,
    mult,
    normal_bound,
    normed,
    pi,
    spread,
    sub,
    sumvec,
    triangle,
    upper_outside,
)
from .records import PINS, SEEDS, clock, distance, prepare, read

FLOORS = [430, 390, 560, 315, 560, 430]
# Per directed contact. Columns are outer to outer, outer to middle,
# middle to outer. Index k of source. Zero weight on the ambiguous class.
WEIGHTS = [(0, 0, 0), (53, 60, 10), (21, 74, 60), (44, 14, 0), (12, 64, 14), (0, 0, 0)]


def coarse(logs, G, F, Q, U, D):
    """Constructive membership and both directions of contact reach."""
    out = {}
    for mode, points, start, length in [("corner", Q, 38, 3), ("home", U, 1, 5)]:
        cuts = {}
        slack = []
        for i in G:
            for k in range(length):
                members = {j for j, d in D[i].items() if d <= k}
                if mode == "corner":
                    members = set.union(*(F[h] for h in members))
                    log = logs[i]
                    assert set.union(*log[: k + 3]) == {
                        e for e in set.union(*log) if e[0] in members
                    }
                radius = start + 42 * k
                threshold = (arb.pi() * radius / 180).cos()
                for t, p in points.items():
                    gap = (inner(U[i], p) - threshold) * (1 if t in members else -1)
                    assert gap > 0
                    slack.append(gap)
                cuts[i, k] = radius
        causal = 0
        for (i, k), r in cuts.items():
            for (j, m), s in cuts.items():
                if (i, k) == (j, m):
                    continue
                order = k + D[i][j] <= m
                if i == j:
                    assert order == (s > r)
                elif s <= r:
                    assert not order
                    if s == r:
                        assert inner(U[i], U[j]) < 1
                else:
                    gap = inner(U[i], U[j]) - (arb.pi() * (s - r) / 180).cos()
                    assert gap > 0 if order else gap < 0
                causal += int(order)
        out[mode] = dict(
            cuts=len(cuts),
            radii=[start + 42 * k for k in range(length)],
            off_diagonal_pairs=len(cuts) * (len(cuts) - 1),
            ordered=causal,
            minimum_projection_slack=str(min(slack)),
        )
    return out


def relay(logs, G, F, distances, mid, wt):
    """Require at least one uniquely attributable fresh word on each used transfer."""
    counts, forced, ambiguous = [], None, None
    total = 0
    for k in range(1, 6):
        hist = Counter()
        used_without_unique_start = 0
        for j in sorted(G):
            for i in sorted(G[j]):
                hits = logs[i][k + 2] & logs[j][k + 3]
                assert hits
                alone = hits - set.union(*(logs[h][k + 2] for h in G[j] if h != i))
                hist[len(alone)] += 1
                assert bool(alone) == (i not in mid or k not in (3, 5))
                w = wt(i, j, k)
                assert not w or alone
                total += w
                if w:
                    # A necessary immediate relay need not have a unique
                    # outward source. Compare distances to incident homes.
                    starts = [
                        sum(a in F[h] and distances[j][h] == k + 1 for h in G)
                        for a in {a for a, _ in alone}
                    ]
                    assert min(starts) > 0
                    used_without_unique_start += int(min(starts) > 1)
                if forced is None and w:
                    forced = dict(
                        source=i, target=j, source_write=k + 3, target_write=k + 4, key=min(alone)
                    )
                if ambiguous is None and not alone:
                    q = min(hits)
                    parents = sorted(h for h in G[j] if q in logs[h][k + 2])
                    assert i in parents and len(parents) > 1
                    ambiguous = dict(
                        source=i,
                        target=j,
                        source_write=k + 3,
                        target_write=k + 4,
                        key=q,
                        possible_senders=parents,
                    )
        counts.append(
            dict(
                k=k,
                unique_key_count_histogram=dict(sorted(hist.items())),
                used_without_unique_start=used_without_unique_start,
                unique_links=240 - hist[0],
                weighted_links=(240 - hist[0] if k < 5 else 0),
            )
        )
    assert sum(row["weighted_links"] for row in counts) == 900
    assert sum(row["used_without_unique_start"] for row in counts) == 120
    assert total == 33360

    return dict(by_depth=counts, forced=forced, ambiguous=ambiguous)


def cone_bounds(G, U, P, masks, floors):
    V = np.array([[float(t) for t in P[i]] for i in range(len(P))])
    bounds = {}
    for (i, k), inside in masks.items():
        if k == 0:
            continue
        outside = set(P) - inside
        assert min(inner(U[i], P[j]) for j in inside) > max(inner(U[i], P[j]) for j in outside)
        bounds[i, k] = normal_bound(U, G, i, inside, P, V, arb(floors[k - 1]) / 100)
    return bounds


def obstruction(G, U, P, masks, mid, wt, bounds, stop, home=False):
    """A positive weighted sum of necessary containment inequalities."""
    total = sum(wt(i, j, k) for i in G for j in G[i] for k in range(1, stop))
    links = sum(wt(i, j, k) > 0 for i in G for j in G[i] for k in range(1, stop))
    growth = arb(0)
    capacity = arb(0)
    endpoint_counts = Counter()
    for i in sorted(G):
        u = U[i]
        for k in range(1, stop + 1):
            inside = masks[i, k]
            outside = set(P) - inside
            cosine = bounds[i, k]
            flux = sum(wt(i, j, k) - wt(j, i, k - 1) for j in G[i])
            b = sumvec([mult(wt(i, j, k) + wt(j, i, k - 1), normed(sub(u, U[j]))) for j in G[i]])
            radial = inner(b, u)
            assert radial > 0
            perp = sub(b, mult(radial, u))
            error = sum(abs(x) for x in perp) if i in mid else inner(perp, perp).sqrt()
            growth += radial * cosine - error
            if not flux:
                continue
            endpoint_counts[k, i in mid, flux] += 1

            if k == 3:
                assert i in mid and flux < 0 and stop == 5 and not home
                limit = upper_outside(u, outside, P, cosine)
            else:
                assert k == (1 if flux > 0 else stop)
                group = inside if flux > 0 else outside
                angle = spread(P, group).asin() if home else triangle(P, group)
                limit = angle if flux > 0 else pi - angle
            capacity -= flux * limit
    assert growth > capacity
    assert sum(f * count for (_, _, f), count in endpoint_counts.items()) == 0
    return dict(
        comparisons=links,
        total_weight=total,
        required_mean_degrees=degrees(growth / total),
        allowed_mean_degrees=degrees(capacity / total),
        gap_degrees=degrees((growth - capacity) / total),
    )


def fine(logs, G, F, P, U, distances, old):
    mid = {i for i in G if not F[i].intersection(old)}
    assert len(mid) == 20
    assert all(len(G[i] & mid) == int(i not in mid) for i in G)

    def all_contacts(i, j, k):
        if not 1 <= k <= 5:
            return 0
        return 8 if i in mid or j in mid else 7

    def unique(i, j, k):
        a, b, c = WEIGHTS[k]
        return c if i in mid else b if j in mid else a

    words = set.union(*logs[0])
    masks = {}
    balls = {}
    for i, D in distances.items():
        for k in range(7):
            balls[i, k] = {j for j in G if D[j] <= k}
            inside = set.union(*(F[j] for j in balls[i, k]))
            assert set.union(*logs[i][: k + 3]) == {e for e in words if e[0] in inside}
            assert k == 0 or inside > masks[i, k - 1]
            masks[i, k] = inside
    senders = relay(logs, G, F, distances, mid, unique)
    corners = cone_bounds(G, U, P, masks, FLOORS)
    homes = cone_bounds(G, U, U, balls, [500] * 6)
    return dict(
        relays=senders,
        individual_corner_masks=len(corners),
        individual_home_balls=len(homes),
        unique_weights=WEIGHTS[1:5],
        unique_corners=obstruction(G, U, P, masks, mid, unique, corners, 5),
        all_corners=obstruction(G, U, P, masks, mid, all_contacts, corners, 6),
        all_homes=obstruction(G, U, U, balls, mid, all_contacts, homes, 6, home=True),
    )


def run():
    if not __debug__:
        raise RuntimeError("Replay requires assertions. Run Python without -O.")
    with ctx.workprec(BITS):
        return _check()


def _check():
    runs = {n: [read(n, s) for s in SEEDS] for n in (20, 80)}
    results = dict(bits=ctx.prec, sectors=N, uncompressed_sha256=PINS)
    for n in (20, 80):
        logs, G, F, edges, ids = prepare(runs[n])
        P, old = calibrate(edges, ids)
        U = {i: normed(sumvec([P[t] for t in F[i]])) for i in G}
        D = {i: distance(G, i) for i in G}
        results[str(n)] = coarse(logs, G, F, P, U, D) if n == 20 else fine(logs, G, F, P, U, D, old)
    results["clocks"] = [clock(runs[20][i], runs[80][i], s) for i, s in enumerate(SEEDS)]
    return results


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
