"""First-contact group weights from link means recorded to four decimal places."""

from fractions import Fraction as Q
from hashlib import sha256
import json

import networkx as nx

from . import pilot
from ...action_area.patch import read as patch

PLAN = pilot.HERE / "cover_pairs.json"
DIGITS = 10000


def intervals(cols, graph, n):
    pairs = json.loads(PLAN.read_bytes())
    assert len(pairs) == 530 and {i for a in pairs for i in a} == set(range(1059))
    sides = pilot.signs(cols)
    digits = {}
    for i, j in pairs:
        e = min(cols[i].keys() & cols[j].keys())
        _, _, d = pilot.book(graph, e)
        means = pilot.act.first(cols, n, d)
        rounded = {a: Q(round(w * DIGITS), DIGITS) for a, w in means.items()}
        for f, detector, obs in pilot.infer((i, j), e, d[e], rounded, sides, cols):
            # Only faces i,j were kicked. The other face at this detector
            # is silent, even when the exterior is unsurveyed.
            assert detector not in d
            assert digits.setdefault(f, obs) == obs
    # Budget a full division per change, covering two half-division errors.
    return digits


def first_coefficients(gram, branch, k, eps):
    """All shortest paths of the single signed impulse including cancellations."""
    d = nx.multi_source_dijkstra_path_length(branch, {1, 5}, weight=None)
    intervals = {1: (Q(1), Q(1)), 5: (Q(-1), Q(-1))}
    groups = []
    for t in range(13):
        first = [i for i, x in sorted(d.items()) if x == t]
        for i in first:
            if t == 0:
                continue
            low = high = Q(0)
            for j, w in gram[i].items():
                if d[j] != t - 1:
                    continue
                inc = [
                    -w * v * c for v in intervals[j] for c in (k[j] - eps, k[j] + eps)
                ]
                low += min(inc)
                high += max(inc)
            assert low * high > 0
            intervals[i] = (low, high)
        lo = sum(1 / (k[i] + eps) for i in first) / 9
        hi = sum(1 / (k[i] - eps) for i in first) / 9
        groups.append([t, len(first), int(lo * 1000), (hi * 1000).__ceil__()])
    assert len(intervals) == 1059
    least = min(abs(y) for bounds in intervals.values() for y in bounds)
    assert least > Q("1.59e-16")
    assert groups[10][2] > max(groups[9][3], groups[11][3])
    return dict(first_intervals=groups, min_magnitude=str(least))


def record(data):
    src, cols, n, depth, gram, _, graph, _, _ = data
    k = intervals(cols, graph, n)
    eps = Q(1, DIGITS)
    assert min(k.values()) > eps
    assert all(abs(k[i] - Q(2, 3 * n[i])) <= eps for i in k)
    branch = nx.Graph(
        (i, j) for i, row in enumerate(gram) for j, v in row.items() if v < 0
    )
    distances = nx.single_source_shortest_path_length(branch, 0)
    assert all(depth[i] <= distances[i] for i in distances)
    # A complete signed winding and independent free propagation.
    launch = patch.trial(graph, patch.ring(cols[0]))
    d = {(u, v): x for u, v, x in launch["flux"]}
    assert d == {e: -w for e, w in cols[0].items()}
    seen = {0}
    arrivals = []
    bound = []
    for s, x in enumerate([d, *pilot.direct(cols, n, d, 11)], 1):
        y = {
            i: val
            for i, c in enumerate(cols)
            if (val := sum(a * x.get(e, 0) for e, a in c.items()))
        }
        new = set(y) - seen
        assert new == {i for i, q in distances.items() if q == s}
        assert all(y[i] > 0 for i in new)
        seen.update(new)
        # In face units under h=1/3. The relative comparison needs no h.
        lo = sum(1 / (w + eps) for i, w in k.items() if i in new) / 9
        hi = sum(1 / (w - eps) for i, w in k.items() if i in new) / 9
        exact = Q(sum(n[i] for i in new), 6)
        assert lo <= exact <= hi
        bound.append((lo, hi))
        arrivals.append(
            [
                s,
                len(new),
                str(min(y[i] for i in new)),
                str(exact),
                (1000 * lo).__floor__(),
                (1000 * hi).__ceil__(),
            ]
        )
    assert bound[10][0] > max(bound[0][1], bound[9][1], bound[11][1])
    # A common gain cancels. Compare against all twelve disjoint groups.
    ratio = 1 + sum(a for a, _ in bound[1:]) / bound[0][1]
    assert ratio > 162
    return dict(
        release=src["release"],
        manifests=src["manifests_sha256"],
        ports_sha256=src["ports_sha256"],
        signed_transfer=first_coefficients(gram, branch, k, eps),
        pairs_sha256=sha256(PLAN.read_bytes()).hexdigest(),
        coefficient_divisions=[int(k[i] * DIGITS) for i in range(len(k))],
        divisions=DIGITS,
        error_divisions=1,
        launch=launch,
        arrivals=arrivals,
        ratio_milli=(ratio * 1000).__floor__(),
    )


if __name__ == "__main__":
    print(json.dumps(record(pilot.geometry()), indent=2))
