"""First receipts on six enrolled holders. Exact order and changing-scale tests."""

import json
from fractions import Fraction as F
from itertools import combinations, pairwise, permutations
from math import isqrt

import numpy as np

from . import aligned, ends
from .registration import HERE

RING = (1597151118, 1597151106, 1597150785, 1597150796, 1597150790, 1597151113)
COUNTS = 19
# Cosine of the angle at the centre between consecutive positions,
# after normalizing the opposite-vertex radius to one.
QLO = F(48644565, 10**8)
QHI = F(48644566, 10**8)
GRID = 10**6


def audit():
    src, data = aligned.read()
    names, p, t, h, adj = aligned.patch(data)
    ix = np.searchsorted(names, RING)
    assert tuple(names[ix]) == RING
    assert int(names[ix[0]]) == src["receiver_offset"]
    assert data["versions"][ix].tolist() == [0, 1, 2, 3, 2, 1]
    # Every possible step changes p and t by at most one. Hence the
    # first 18 layers at all six sites stay inside the extracted box.
    assert max(abs(p[ix]).max(), abs(t[ix]).max()) + COUNTS < 2 * src["patch"]["radius"]
    first = []
    counts = []
    for s in ix:
        seen = {int(s): 0}
        frontier = {int(s)}
        sizes = [1]
        for k in range(1, COUNTS):
            next_sites = {
                int(v) for u in frontier for v in adj[u] if v >= 0 and v not in seen
            }
            assert next_sites
            seen.update(dict.fromkeys(next_sites, k))
            frontier = next_sites
            sizes.append(len(frontier))
        first.append([seen[int(i)] for i in ix])
        counts.append(sizes)
    assert first == [
        [min(abs(j - i), 6 - abs(j - i)) for j in range(6)] for i in range(6)
    ]
    # Cross-check the independent through-version-16 deposit.
    local = {r[0]: r for r in json.loads((HERE / "slice.json").read_bytes())["origins"]}
    for j, owner in enumerate(RING):
        assert {v for _, v in local[owner][-1] if v in RING} == {
            RING[j - 1],
            RING[(j + 1) % 6],
        }
    # Isometric rings of six inside the smaller survey. Walk through
    # the three distinct types twice and count each circuit once.
    rings = 0
    for word in permutations(range(3)):
        start = at = np.arange(len(names))
        witness = [start]
        for k in word * 2:
            at = np.where(at >= 0, adj[at, k], -1)
            witness.append(at)
        ok = at == start
        assert np.all(
            np.diff(np.sort(np.stack(witness[:6], axis=1)[ok], axis=1), axis=1) > 0
        )
        rings += int(ok.sum())
    assert rings % 12 == 0
    # Compare the two colour charts on every deposited site and every link.
    a, b, _, r = ends.calibration()
    code = np.column_stack([data["ab"], h - p])
    x, y = code @ a, code @ b
    np.testing.assert_allclose(x @ r, y, atol=2e-11, rtol=0)
    normal = a.sum(axis=0)
    normal /= np.linalg.norm(normal)
    np.testing.assert_allclose(x @ normal, h * ends.HEIGHT, atol=2e-11, rtol=0)
    for k in range(3):
        i = np.flatnonzero((adj[:, k] >= 0) & (h == 0))
        np.testing.assert_allclose(
            x[adj[i, k]] - x[i], np.tile(a[k], (len(i), 1)), atol=2e-12, rtol=0
        )
    z = x[ix] - x[ix].mean(axis=0)
    gram = z @ z.T
    radius_sq = (3 + 2 * ends.C) / 4
    q = 1 - 1 / (2 * radius_sq)
    np.testing.assert_allclose(
        gram / radius_sq, np.array([1, q, -q, -1])[first], atol=1e-12
    )
    return {
        "manifest_sha256": src["manifest_sha256"],
        "ring": list(RING),
        "first": first,
        "productive_shell_sizes": counts,
        "patch_sites": len(names),
        "patch_rings": rings // 12,
        "height": ends.HEIGHT,
        "radius_squared": radius_sq,
        "cosine": q,
        "max_frame_error": float(np.max(abs(x @ r - y))),
    }


def rational_cosine():
    # q = 1-2/(3+2/sqrt(5)). Check the enclosure by squaring
    # positive quantities, without a floating square root.
    def c(q):
        return (2 / (1 - q) - 3) / 2

    assert 0 < c(QLO) and 5 * c(QLO) ** 2 < 1 < 5 * c(QHI) ** 2


def order_check(first, scales, times, qlo, qhi):
    """All unordered pairs. The index order gives the only possible direction."""
    assert len(scales) == len(times) and min(scales) > 0
    assert all(a < b for a, b in pairwise(times))
    tested = 0
    causal = 0
    # Multiplying by the common denominator gives integer bounds.
    den = 10**8
    assert den % qlo.denominator == den % qhi.denominator == 0
    q = [den, int(den * qlo), -int(den * qhi), -den]
    r = [den, int(den * qhi), -int(den * qlo), -den]
    for (n, i), (m, j) in combinations(
        ((t, s) for t in range(len(times)) for s in range(6)), 2
    ):
        k = first[i][j]
        a, b = scales[n], scales[m]
        t2 = den * (times[m] - times[n]) ** 2
        if m - n >= k:
            assert t2 >= den * (a * a + b * b) - 2 * a * b * q[k]
            causal += 1
        else:
            assert t2 < den * (a * a + b * b) - 2 * a * b * r[k]
        tested += 1
    return {"radii": scales, "times": times, "pairs": tested, "causal": causal}


def witness(first):
    # Same six bearings, common positive scale per count and fixed centre.
    half = [
        592277433,
        11845549,
        4738219,
        2723115,
        1865147,
        1428137,
        1188134,
        1058000,
        1000000,
    ]
    scales = half + half[::-1]
    times = [0]
    for a, b in pairwise(scales):
        upper = a * a + b * b - 2 * a * b * QLO
        times.append(times[-1] + isqrt(int(upper)) + 1)
    return order_check(first, scales, times, QLO, QHI)


def planar(first):
    # A separate control changes the measured angle to that of a
    # regular planar hexagon. Arbitrarily long finite prefixes work.
    m = COUNTS - 1
    scales = [4 * (10 * m * m + i * i) for i in range(m + 1)]
    times = [0]
    for a, b in pairwise(scales):
        times.append(times[-1] + (a + b) // 2 + 1)
    return order_check(first, scales, times, F(1, 2), F(1, 2))


def barriers():
    # For x=s_n/s_(n+1), y=s_(n+1)/s_(n+2) we need
    # f(x)+f(1/y)<0. Use the larger q to relax the constraint.
    # The lower bound on f uses downward rounded exact integer roots.
    def lower(x):
        a = x * x + 1 - 2 * QHI * x
        return F(isqrt(int(a * 10**20)), 10**10) - x

    def bound(prev):
        # Find an upper bound on y. If y is at least k/GRID, then
        # monotonicity would contradict the required strict inequality.
        lo, hi = 0, 3 * GRID
        while hi - lo > 1:
            k = (lo + hi) // 2
            if prev + lower(F(GRID, k)) >= 0:
                hi = k
            else:
                lo = k
        assert prev + lower(F(GRID, hi)) >= 0
        return hi

    prev = -QHI
    result = []
    for _ in range(COUNTS):
        k = bound(prev)
        result.append(k)
        prev = lower(F(k, GRID))
        if prev >= QHI:
            break
    assert prev >= QHI and len(result) == 16
    return {
        "denominator": GRID,
        "strict_ratio_bounds_from_1": result,
        "final_f_lower": str(prev),
    }


def run():
    record = audit()
    rational_cosine()
    record.update(
        moving=witness(record["first"]),
        limits=barriers(),
        planar=planar(record["first"]),
    )
    return record


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
