"""Area from two broad electric variations and the measured first-step scale."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
import json
from math import isqrt
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import spsolve

from . import pilot, compare

TEMPLATE = np.array([[1, 0], [0, 1], [-1, -1]])
H = TEMPLATE.T @ TEMPLATE
RES = 10**6
OUT = 10**9


def frame(rows, graph, root=pilot.HOME):
    """Give each slot its transported sign and one of three labels."""
    order = {root: (1, 0)}
    for u, v in nx.bfs_edges(graph, root, sort_neighbors=sorted):
        s, t = next((s, k) for s, (a, k, _) in enumerate(rows[u]) if a == v)
        sign, r = order[u]
        order[v] = (-sign, (s + r - t) % 3)
    assert len(order) == len(graph)
    for u, (sign, r) in order.items():
        for s, (v, t, _) in enumerate(rows[u]):
            if v in order:
                assert order[v] == (-sign, (s + r - t) % 3)
    return order


def det(a):
    return a[0, 0] * a[1, 1] - a[0, 1] * a[1, 0]


def positive(a):
    return a[0, 0] > 0 and a[1, 0] == a[0, 1] and det(a) > 0


def square(a):
    a = a.astype(object)
    return a.T @ a


def outward(lo, hi):
    assert hi >= lo > 0
    low = isqrt(int(lo * OUT**2))
    high = isqrt(int(hi * OUT**2)) + 1
    return [low, high]


def trace(a):
    return [str(x) for x in (a[0, 0], a[0, 1], a[1, 1])]


def slots(rows, sites, order, parts, cols):
    edges = {}
    ij = []
    b = []
    lr = []
    for i, u in enumerate(sites):
        sign, r = order[u]
        for s, (v, _, status) in enumerate(rows[u]):
            a = parts[u][s]
            d = parts[u][(s + 1) % 3]
            lr.append((a, d))
            b.append(sign * TEMPLATE[(r + s) % 3])
            if status == 3:
                assert a == d
                continue
            e = min(u, v), max(u, v)
            w = 1 if u < v else -1
            assert cols[a].get(e, 0) == w * (a != d) and cols[d].get(e, 0) == -w * (
                a != d
            )
            ij.append((i, edges.setdefault(e, len(edges)), w, len(b) - 1))
    i, j, w, z = np.array(ij).T
    count = len(sites)
    D = csr_matrix((w, (i, j)), shape=(count, len(edges)))
    R = csr_matrix(
        (
            np.tile([1, -1], len(lr)),
            (np.repeat(np.arange(len(lr)), 2), np.array(lr).ravel()),
        ),
        shape=(len(lr), len(cols)),
    )
    R.eliminate_zeros()
    B = np.array(b)
    assert np.array_equal(B.T @ B, count * H)
    # One representative per reciprocal link. Include border links once.
    m = np.bincount(j)
    assert set(m) <= {1, 2}
    W = np.zeros((len(m), 2), int)
    W[j] = B[z] * w[:, None]
    assert np.array_equal(W[j], B[z] * w[:, None])
    return D, m, W, R, B


def certificates(mats, step):
    D, m, W, R, B = mats
    N = D.shape[0]
    # Upper bound by any two owner multipliers. A numerical solve proposes them.
    mu = D @ W
    q = D.multiply(2 // m) @ D.T
    guess = spsolve(q, 2 * mu)
    p = np.rint(RES * guess).astype(np.int64)
    assert np.max(np.abs(p)) < 100 * RES
    # Twice the rounded residual scaled by RES, integer even at the border.
    res = 2 * RES * W - (2 // m[:, None]) * (D.T @ p)
    hi = square(np.repeat(res, m, axis=0)) * Q(1, 4 * N * RES**2)
    # Lower bound from two face potentials. The corner gradients obey both
    # the reciprocal sign and the zero-divergence condition exactly.
    lap = R.T @ R
    used = np.flatnonzero(lap.diagonal())
    ids = used[1:]
    rhs = R.T @ B
    v = np.zeros_like(rhs, float)
    v[ids] = spsolve(lap[ids][:, ids], rhs[ids])
    Y = np.rint(RES * v).astype(np.int64)
    assert np.max(np.abs(Y)) < 100 * RES
    test = R @ Y
    assert not np.any(test.reshape(N, 3, 2).sum(axis=1))
    lo = H.astype(object) - square(RES * B - test) * Q(1, N * RES**2)
    assert positive(lo) and positive(hi)
    diff = hi - lo
    assert diff[0, 0] >= 0 and diff[1, 1] >= 0 and det(diff) >= 0
    # det H=3. step is h^2 as read by the pilots.
    a, b = outward(det(lo) / (6 * step) ** 2, det(hi) / (6 * step) ** 2)
    # The smaller windows can admit border modes that do not extend.
    assert b >= a
    normal = np.linalg.solve(np.array(lo, float), H)
    X = np.rint(RES * v @ normal).astype(np.int64)
    # How accurately do the actual test probes set the two unit gradients?
    err = int(np.max(np.abs(B.T @ (R @ X) - RES * N * H)))
    assert err <= 10 * N
    return dict(
        owners=N,
        faces=int(len(used)),
        lower=trace(lo),
        upper=trace(hi),
        area_billionths=[a, b],
        normal_error_numerator=err,
    ), X


def action(gamma, counts, k):
    """One allowed balanced magnetic displacement, plus single-face bounds."""
    from ...action_area.patch import read as patch

    data = json.loads((patch.HERE / "filter.json").read_bytes())
    tree = data["three"]
    cost = Q(tree["electric_cost"])
    assert cost == Q(10, 54) and [x["det"] for x in tree["station_matrices"]] == [
        1,
        3,
        1,
    ]
    assert all(54 * w == Q(36, counts[i]) for i, w in k.items())
    whole = sum(counts[i] for i in k)
    left = whole // 2
    group = []
    for i in sorted(k):
        if counts[i] <= left:
            group.append(i)
            left -= counts[i]
    assert left == 0
    # The lower square root is exact up to 10^-9 in the numerator.
    floor = (2 + Q(isqrt(3 * OUT**2), OUT)) / (12 * cost)
    assert floor <= Q(tree["area_floor"])
    small = []
    degenerate = []
    for i in sorted(k):
        p = det(gamma[i])
        assert p >= 0
        if not p:
            degenerate.append(i)
        elif 4 * p * (floor * Q(whole - counts[i], whole)) ** 2 > 1:
            small.append(i)
    return dict(
        corners=whole,
        positive_faces=group,
        area_floor=str(floor),
        locally_below=len(small),
        degenerate=degenerate,
        examples={
            str(i): outward(Q(1, 4) / det(gamma[i]), Q(1, 4) / det(gamma[i]))
            for i in [1, 2, 5, 15, 16]
        },
    )


def response(data, X, k):
    _, cols, n, depth, gram, _, _, _, _ = data
    # Signed difference on every calibrated pair of adjacent faces. Each
    # quadratic response is centred at its own receiving loop.
    drift = 0
    thin = {}
    sums = defaultdict(lambda: np.zeros((2, 2), object))
    counts = defaultdict(int)
    gamma = {}
    for i, w in k.items():
        if len(gram[i]) == 3:
            thin[str(i)] = [[j, -v] for j, v in sorted(gram[i].items()) if j != i]
        y = np.zeros(2, dtype=np.int64)
        box = np.zeros((2, 2), object)
        for j, a in gram[i].items():
            v = X[i] - X[j]
            y += a * v
            box -= a * np.outer(v.astype(object), v.astype(object))
        drift = max(drift, max(abs(int(u)) * w / RES for u in y))
        gamma[i] = box * (w / Q(2 * RES**2))
        sums[depth[i]] += gamma[i] * Q(n[i], 6)
        counts[depth[i]] += n[i]
    assert set(thin) == {"125", "168", "710"}
    assert drift < Q(2, 10**6)
    # For the same linear response check an uncentred squared signal with
    # the two free updates, using no scalar-potential recurrence here.
    sides = pilot.signs(cols)
    inside = sorted(e for e, r in sides.items() if len(r) == 2 and r.keys() <= k.keys())
    checks = 0
    examples = []
    for a, b in ((1, 0), (0, 1), (1, 1)):
        x = X @ np.array([a, b])
        raw = {
            e: sum(s * int(x[i]) ** 2 for i, s in r.items()) for e, r in sides.items()
        }
        out = next(pilot.direct(cols, n, raw, 1))
        local = {}
        for i in k:
            g = gamma[i]
            z = a * a * g[0, 0] + 2 * a * b * g[0, 1] + b * b * g[1, 1]
            driftterm = k[i] * sum(t * int(x[j]) for j, t in gram[i].items())
            local[i] = 2 * (z * RES**2 - int(x[i]) * driftterm)
        for e in inside:
            y = out.get(e, 0) - raw[e]
            assert y == sum(t * local[i] for i, t in sides[e].items())
            checks += 1
            if pilot.HOME in e:
                examples.append([a, b, *e, str(Q(y, RES**2))])
    levels = []
    box = np.zeros((2, 2), object)
    weight = 0
    for d in range(12):
        box += sums[d]
        weight += counts[d]
        avg = box * Q(6, weight)
        assert positive(avg)
        area2 = Q(1, 4) / det(avg)
        levels.append([d, weight, *outward(area2, area2)])
    assert levels[-1][1] == 8916
    return dict(
        two_neighbours=thin,
        magnetic_test=action(gamma, n, k),
        max_drift=str(drift),
        core_windows=levels,
        mean_matrix=trace(avg),
        home_matrices={str(i): trace(gamma[i]) for i in (1, 2, 5)},
        checked=checks,
        home_comparisons=examples,
    )


def record(root=None):
    data = pilot.geometry(root)
    src, cols, _, depth, _, rows, graph, parts, sites = data
    k, p = pilot.observe(data)
    h2 = Q(p["step_squared"])
    order = frame(rows, graph)
    results = []
    for d in range(1, 13):
        keep = [u for u in sites if all(depth[i] <= d for i in parts[u].values())]
        mats = slots(rows, keep, order, parts, cols)
        vector, X = certificates(mats, h2)
        if d == 12:
            _, _, _, r, b = mats
            assert not (r.T @ b)[[125, 168, 710]].any()
            lap = (r.T @ r).tocsr()
            for i in (125, 168, 710):
                assert dict(zip(lap[i].indices, lap[i].data, strict=True)) == {
                    j: 2 * v for j, v in data[4][i].items()
                }
        results.append(vector)
    lo, hi = results[-1]["area_billionths"]
    assert hi - lo <= 2
    waves = response(data, X, k)
    return dict(
        release=src["release"],
        manifests=src["manifests_sha256"],
        ports_sha256=src["ports_sha256"],
        pilots=p,
        resolution=RES,
        windows=results,
        quadratic=waves,
        comparison=compare.check(results[-1], waves, h2),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mounted", type=Path)
    print(json.dumps(record(ap.parse_args().mounted), indent=2))
