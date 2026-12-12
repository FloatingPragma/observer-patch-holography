"""Exact tests of positive spatial edge weights on three measured signals."""

from hashlib import sha256
import json
from math import gcd

from sympy import Matrix

from . import read

# Zero-based edges in lexicographic order. A numerical feasibility search
# suggested the columns. Only exact equations and signs enter the proof.
# fmt: off
BASIS = {
    20: (1, 2, 3, 4, 5, 7, 8, 9, 10, 11, 12, 13, 19, 20, 21, 22, 24, 26,
         28, 32, 35, 36, 37, 39, 40, 41, 43, 44, 46, 47, 48, 49, 50, 53, 54, 55,
         57, 58, 59, 64, 65, 69, 73, 75, 76, 77, 79, 80, 82, 83, 89, 90, 95, 101, 102, 103),
    21: (1, 2, 4, 5, 7, 9, 10, 11, 13, 16, 18, 22, 23, 26, 29, 35, 37, 38),
}
# fmt: on


def stars(gram, depth, t):
    """Every complete neighbourhood in the retained d+t<=23 aperture."""
    return {
        i: sorted(set(row) - {i})
        for i, row in enumerate(gram)
        if depth[i] < 12 and depth[i] + t <= 23 and all(depth[j] + t <= 23 for j in row)
    }


def obstruction(y, i, neighbors):
    """All neighbours to one side of a plane through the central signal."""
    for j in neighbors:
        values = [read.det(y[i], y[j], y[k]) for k in neighbors]
        if min(values) == 0 < max(values) or min(values) < 0 == max(values):
            signs = [(x > 0) - (x < 0) for x in values]
            return dict(centre=i, plane=j, neighbors=neighbors, signs=signs)
    return None


def positive_weights(y, sites, basis):
    """Reconstruct primitive integer weights with prescribed free columns."""
    edges = sorted({tuple(sorted((i, j))) for i in sites for j in sites[i]})
    index = {e: k for k, e in enumerate(edges)}
    rows = []
    for i, adjacent in sites.items():
        # The vector equation is orthogonal to y_i. Drop one redundant
        # component here, then check all three in check_laplacian.
        assert any(y[i])
        block = [[0] * len(edges) for _ in range(3)]
        for j in adjacent:
            e = index[tuple(sorted((i, j)))]
            for row, v in zip(block, read.cross(y[i], y[j]), strict=True):
                row[e] = v
        del block[max(range(3), key=lambda k: abs(y[i][k]))]
        rows.extend(block)
    assert len(rows) == len(basis)
    lhs = Matrix(rows)[:, list(basis)].to_DM()
    rhs = Matrix([-sum(row) for row in rows]).to_DM()
    # Solve for the increments from all weights one.
    increments, den = lhs.solve_den(rhs)
    weights = [int(den)] * len(edges)
    for e, delta in zip(basis, increments.to_Matrix(), strict=True):
        weights[e] += int(delta)
    scale = gcd(*weights) * (1 if den > 0 else -1)
    return {edge: w // scale for edge, w in zip(edges, weights, strict=True)}


def check_laplacian(y, sites, weights):
    """Test actual positive-scaled Laplace equations, not just parallelism."""
    assert all(w > 0 for w in weights.values())
    h = [sum(map(abs, u)) for u in y]
    for i, adjacent in sites.items():
        lap = [0] * 3
        for j in adjacent:
            w = weights[tuple(sorted((i, j)))]
            assert h[i] and h[j]
            for k in range(3):
                lap[k] += w * (h[j] * y[i][k] - h[i] * y[j][k])
        rate = sum(v * ((x > 0) - (x < 0)) for x, v in zip(y[i], lap, strict=True))
        assert rate > 0
        assert [rate * x for x in y[i]] == [h[i] * v for v in lap]


def record():
    source, _, counts, depth, launches, _, _, g = read.geometry()
    assert all(v < 0 for i, row in enumerate(g) for j, v in row.items() if j != i)
    assert launches == [1, 2, 5]
    # This test changes only the proposed spatial operator on readings
    # obtained using the original free evolution.
    veto, fits = [], []
    for t, _, y in read.traces(g, counts, launches):
        sites = stars(g, depth, t)
        if t == 23:
            assert not sites
            continue
        if t in BASIS:
            assert read.det(*y[:3]) != 0
            weights = positive_weights(y, sites, BASIS[t])
            check_laplacian(y, sites, weights)
            # Hexadecimal is exact and avoids the decimal string length cap.
            digest = sha256(
                "\n".join(f"{i},{j}:{w:x}" for (i, j), w in weights.items()).encode()
            )
            fits.append(
                dict(
                    t=t,
                    complete_centres=list(sites),
                    edges=len(weights),
                    max_over_min_ceiling=(max(weights.values()) - 1)
                    // min(weights.values())
                    + 1,
                    primitive_weights_sha256=digest.hexdigest(),
                )
            )
        else:
            i = {0: 0, 22: 2}.get(t, 17)
            failure = obstruction(y, i, sites[i])
            assert failure
            veto.append(dict(t=t, **failure))
    return dict(
        release=source["release"],
        manifests=source["manifests_sha256"],
        ports_sha256=read.PORT_HASH,
        launches=launches,
        veto=veto,
        fits=fits,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(record(), indent=2))
