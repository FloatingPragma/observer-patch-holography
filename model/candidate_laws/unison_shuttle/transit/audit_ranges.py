"""Forward-only verification of both past and future lag tables at receiver 1279."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import prod
from pathlib import Path
import sys

import numpy as np

from . import surveys

HERE = Path(__file__).parent
ANCHORS = [0, 654, 572, 1204, 1019]
LABELS = [100, 200, 300, 400]
RADIUS = 21


def advance(known, visits, faces):
    """Use frozen inputs for the corner step and current inputs for meetings."""
    old = known.copy()
    n = len(known)
    cursor = [0] * n
    # A meeting can unlock further meetings at either home immediately.
    todo = list(range(n))
    while todo:
        a = todo.pop()
        if cursor[a] == 3:
            continue
        b = visits[a][cursor[a]]
        if cursor[b] == 3 or visits[b][cursor[b]] != a:
            continue
        known[a] = known[b] = known[a] | known[b]
        cursor[a] += 1
        cursor[b] += 1
        todo.extend((a, b))
    assert cursor == [3] * n
    local = {}
    for bits, face in zip(old, faces, strict=True):
        for v in face:
            local[v] = local.get(v, 0) | bits
    for i, (x, y, z) in enumerate(faces):
        known[i] |= local[x] | local[y] | local[z]


def table(info, tape, label):
    # A separate bit for every (departure label, source) pair.
    members = info["faces"]
    known = [0] * len(members)
    n = len(ANCHORS)
    mask = (1 << n) - 1
    past = np.full((n, n), -1)
    future = np.full((n, n), -1)
    for t in range(label - RADIUS, label + RADIUS + 1):
        if t <= label:
            for i, a in enumerate(ANCHORS):
                known[a] |= 1 << (n * (label - t) + i)
        if t == label:
            for j, b in enumerate(ANCHORS):
                reached = known[b]
                for gap in range(RADIUS, -1, -1):
                    sources = (reached >> (gap * n)) & mask
                    for i in range(n):
                        if sources & (1 << i):
                            past[i, j] = gap
        if t >= label:
            for j, b in enumerate(ANCHORS):
                for i in range(n):
                    if future[i, j] < 0 and known[b] & (1 << i):
                        future[i, j] = t - label
        if t < label + RADIUS:
            advance(known, tape["lab"][t].tolist(), members)
    for matrix in (future, past):
        assert matrix.min() == 0
        assert np.array_equal(matrix == 0, np.eye(n, dtype=bool))
    return future, past


def determinant(matrix):
    """Exact Leibniz determinant on the five Cayley–Menger rows."""
    ans = 0
    for perm in permutations(range(5)):
        parity = sum(x > y for x, y in combinations(perm, 2)) % 2
        ans += (-1) ** parity * prod(
            row[p] for row, p in zip(matrix, perm, strict=True)
        )
    return ans


def vertices(F, triple):
    # Using squared doubled lengths, the 5x5 Cayley–Menger determinant
    # is exactly the determinant of twice the 3x3 Euclidean Gram matrix.
    sites = (0, *triple)
    pairs = list(combinations(range(4), 2))
    for choices in product((0, 2), repeat=6):
        cm = [[1 for _ in range(5)] for _ in range(5)]
        for i in range(5):
            cm[i][i] = 0
        for (i, j), discount in zip(pairs, choices, strict=True):
            a, b = sites[i], sites[j]
            length = int(F[a, b] + F[b, a]) - discount
            assert length > 0
            cm[i][j] = cm[j][i] = length**2
        det = determinant(cm)
        # A positive determinant certifies positive definiteness only
        # together with positive leading minors.
        if det > 0:
            assert 4 * cm[0][1] * cm[0][2] > (cm[0][1] + cm[0][2] - cm[1][2]) ** 2
        yield det


def check_tetra(F, rows):
    for subset, row in zip(combinations((1, 2, 3, 4), 3), rows, strict=True):
        assert row["homes"] == [ANCHORS[i] for i in (0, *subset)]
        vals = list(vertices(F, subset))
        assert len(vals) == 64
        assert min(vals) == row["lower"] and max(vals) == row["upper"]
        assert row["all_positive"] == (min(vals) > 0)


def obstruction(F):
    # For any Euclidean positions, the sum of squared distances within
    # the two pairs minus the sum across them equals the negative squared
    # norm of x0+x1-x2-x4. Minimise over even the closed interval bounds.
    upper = F + F.T
    lower = upper - 2
    gap = int(
        lower[0, 1] ** 2
        + lower[2, 4] ** 2
        - sum(upper[i, j] ** 2 for i in (0, 1) for j in (2, 4))
    )
    assert gap > 0
    return gap


def inequalities(panels, expand, mix):
    # Extreme arrival constraints. Each edge (a,b) of weight q
    # requires elapsed duration per write r_b > q r_a.
    result = np.full((5, 5), Fraction(0), dtype=object)
    for i, j in permutations(range(5), 2):
        lower, upper = [], []
        for row in panels:
            t = row["label"]
            f, p = row["F"][i][j], row["P"][i][j]
            lower.extend(((t, t + f - 1, t), (t - p + 1, t, t)))
            upper.extend(((t, t + f, t), (t - p, t, t)))
        for (early, h, t), (u, q, s) in product(lower, upper):
            if t != s and not mix:
                continue
            if expand:
                a, b, c, d = i, j, u - early, q - h
            else:
                a, b, c, d = j, i, h - q, early - u
            if c > 0:
                assert d > 0
                result[a, b] = max(result[a, b], Fraction(c, d))
    return result


def circuit(weights):
    # Work with all walks. A shortest product >= 1 must include
    # a simple cycle with this property, so five edges suffice.
    reach = weights.copy()
    for length in range(2, 6):
        reach = np.max(reach[:, :, None] * weights[None, :, :], axis=1)
        factor = max(reach.diagonal())
        if factor >= 1:
            return length, factor
    return None


def check_clock(panels, clock, mix=False):
    result = []
    for name in ("expanding", "contracting"):
        edges = inequalities(panels, name == "expanding", mix)
        hit = circuit(edges)
        if clock is not None:
            reported = clock[name]
            if hit is None:
                assert reported is None
            else:
                assert hit == (len(reported["links"]), Fraction(*reported["factor"]))
                if not mix:
                    chain = []
                    for link in reported["links"]:
                        (r,) = [p for p in panels if p["label"] == link["label"]]
                        i, j = (
                            ANCHORS.index(link["source"]),
                            ANCHORS.index(link["receiver"]),
                        )
                        f, p = r["F"][i][j], r["P"][i][j]
                        assert (f, p) == (link["f"], link["p"])
                        if name == "expanding":
                            chain.append((i, j, Fraction(p - 1, f)))
                        else:
                            chain.append((j, i, Fraction(f - 1, p)))
                    assert all(
                        z[1] == w[0]
                        for z, w in zip(chain, chain[1:] + chain[:1], strict=True)
                    )
                    assert prod(z[2] for z in chain) == hit[1]
        result.append(hit)
    return result


def run(*roots):
    saved = json.loads((HERE / "ranges.json").read_bytes())
    assert saved["homes"] == ANCHORS
    assert saved["plan"] == sha256((HERE / "RANGES_PLAN.md").read_bytes()).hexdigest()
    for seed, root in zip(
        ("717002", "818010", "919006", "1020040"), roots, strict=True
    ):
        info, tape, digest = surveys.open_survey(root, 1279)
        claim = saved["histories"][seed]
        assert claim["manifest"] == digest
        gaps = []
        for label, panel in zip(LABELS, claim["panels"], strict=True):
            assert panel["label"] == label
            F, P = table(info, tape, label)
            np.testing.assert_array_equal(panel["F"], F)
            np.testing.assert_array_equal(panel["P"], P)
            assert panel["unequal"] == int(np.count_nonzero(F - P))
            assert panel["worst"] == int(abs(F - P).max())
            check_tetra(F, panel["tetra"])
            gaps.append(obstruction(F))
            assert panel["prediction"] is None
            check_clock([panel], panel["clock"])
        check_clock(claim["panels"], claim["clock"])
        both = check_clock(claim["panels"], None, mix=True)
        assert all(v and v[0] == 2 for v in both)
        print(
            seed, "integer gaps", gaps, "cross-label factors", [str(v[1]) for v in both]
        )
        print(
            seed,
            "receiver 1279 matched 160 directed lags and 16 vertex ranges",
            flush=True,
        )


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
