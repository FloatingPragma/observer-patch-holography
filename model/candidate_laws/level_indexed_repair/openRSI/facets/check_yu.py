"""Check 1,332 answer tables using a local enumeration or the pinned verifier."""

import argparse
import ast
import json
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import product
from math import gcd, prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PIN = "f85503bc6242a04f590db79ee457ac6f772955e3a14dfe4815d73b2643aa04c3"


def proposal(path):
    """Read once and execute only the exact reviewed bytes, without calling main."""
    source = path.read_bytes()
    if sha256(source).hexdigest() != PIN:
        raise ValueError("Unexpected verify_proposal.py SHA-256. See YU_CHECK.md.")
    tree = ast.parse(source)
    (cases,) = (
        ast.literal_eval(node.value)
        for function in tree.body
        if isinstance(function, ast.FunctionDef) and function.name == "main"
        for node in function.body
        if isinstance(node, ast.Assign)
        and any(isinstance(t, ast.Name) and t.id == "cases" for t in node.targets)
    )
    ns = {"__name__": "yu_proposal"}
    exec(compile(source, str(path), "exec"), ns)
    return ns, cases


def rank_at_least(rows, target):
    """A modular lower bound on rational rank. 1009 is prime."""
    p = 1009
    basis = {}
    for v in rows:
        row = list(v)
        for j, a in enumerate(row):
            if not a:
                continue
            if j not in basis:
                inv = pow(a, -1, p)
                basis[j] = [(inv * b) % p for b in row]
                if len(basis) == target:
                    return True
                break
            pivot = basis[j]
            for i in range(j, len(row)):
                row[i] = (row[i] - a * pivot[i]) % p
    return False


def enumerated(yu, A, B, dim, nv, nf, nn):
    """Obtain the rays, checking vertices and each face directly."""
    X, Y = range(len(A)), range(len(B))
    pairs = list(product(X, Y))
    positions = [
        (x, y, a, b)
        for x, y in pairs
        for a, b in product(range(A[x]), range(B[y]))
        if (a, b) != (A[x] - 1, B[y] - 1)
    ]
    assert dim == len(positions)
    vertices = yu["vertices"](A, B)
    free, matrix = yu["coords"](A, B, vertices)
    assert free == positions
    m, n = prod(A), prod(B)
    assert (
        len(vertices)
        == len(set(vertices))
        == nv
        == m * n ** len(A) + n * m ** len(B) - m * n
    )
    for vertex, coords in zip(vertices, matrix, strict=True):
        row = dict(zip(pairs, vertex, strict=True))
        assert all(
            0 <= row[x, y][0] < A[x] and 0 <= row[x, y][1] < B[y] for x, y in pairs
        )
        assert all(row[x, y][0] == row[x, 0][0] for x, y in pairs) or all(
            row[x, y][1] == row[0, y][1] for x, y in pairs
        )
        assert coords == [1] + [int(row[x, y] == (a, b)) for x, y, a, b in positions]
    assert rank_at_least(matrix, dim + 1)
    rays = yu["double_description"](matrix)
    assert len(rays) == len(set(rays)) == nf
    nontrivial = 0
    for ray in sorted(rays):
        assert gcd(*ray) == 1
        coefficients = dict(zip(positions, ray[1:], strict=True))
        # Restore the omitted coordinates with zero coefficient.
        entries = {
            (x, y): tuple(
                tuple(coefficients.get((x, y, a, b), 0) for b in range(B[y]))
                for a in range(A[x])
            )
            for x, y in pairs
        }
        minimum = {j: min(map(min, block)) for j, block in entries.items()}
        S = -ray[0] - sum(minimum.values())
        loss = tuple(
            tuple(
                tuple(tuple(c - minimum[x, y] for c in row) for row in entries[x, y])
                for y in Y
            )
            for x in X
        )
        # Check the bound against every vertex, independently of construct.py.
        face = []
        for vertex, coords in zip(vertices, matrix, strict=True):
            total = sum(
                loss[x][y][a][b] for (x, y), (a, b) in zip(pairs, vertex, strict=True)
            )
            assert total >= S
            if total == S:
                face.append(coords)
        assert rank_at_least(face, dim)
        assert yu["nontrivial"](A, B, positions, ray) == (S > 0)
        if S > 0:
            nontrivial += 1
            yield ray, S, loss
    assert nontrivial == nn


@cache
def counts(m, n, h, k, u, v):
    """Enumerate the fine replies and assign each term to its reported cell."""
    totals = [[[0, 0, 0] for b in range(k)] for a in range(h)]
    for i, j in product(range(m), range(n)):
        terms = totals[i % h][j % k]
        terms[0] += 1
        terms[1] += m * n * int((i, j) == (u, v))
        terms[2] += n * int(j == v) + m * int(i == u)
    return totals


def check_table(make, A, B, ray, S, loss):
    w = make(loss)
    assert w.S == S
    # In these fourteen scenarios q is 2 or 4; there are q^2 fine answers.
    assert max(A + B) <= 3 and max(len(A), len(B)) <= 5
    m, n = (4 if len(side) <= 3 else 16 for side in (A, B))
    assert (w.m, w.n) == (m, n)
    normal = m * n * (1 + w.delta + 2 * w.K)
    weighted = 0
    total = Q(0)
    slack = Q(ray[0])
    coeffs = iter(ray[1:])
    for x, y in product(range(len(A)), range(len(B))):
        block = w.table(x, y)
        assert len(block) == A[x] and all(len(row) == B[y] for row in block)
        assert all(
            isinstance(z, (Q, int)) and 0 <= z <= 1 for row in block for z in row
        )
        assert sum(map(sum, block)) == 1
        u, v = next(
            (i, j)
            for i, j in product(range(A[x]), range(B[y]))
            if loss[x][y][i][j] == 0
        )
        assert w.chosen[x][y] == (u, v)
        terms = counts(m, n, A[x], B[y], u, v)
        for a, b in product(range(A[x]), range(B[y])):
            z = block[a][b]
            noise, hit, one_way = terms[a][b]
            assert normal * z == w.delta * noise + hit + w.K * one_way
            weighted += noise * loss[x][y][a][b]
            total += z * loss[x][y][a][b]
            if (a, b) != (A[x] - 1, B[y] - 1):
                slack += z * next(coeffs)
    assert next(coeffs, None) is None
    assert w.delta == Q(S * m * n, 2 * weighted)
    bound = len(A) * (m - 1) + m * len(B) * (n - 1)
    assert w.K == bound + bound**2 / w.delta
    assert total == w.loss_value()
    assert total - S == slack < 0
    return -slack


def replay(path, make, check=None):
    if path is None:
        yu = run_path(str(HERE / "local_facets.py"))
        cases = list(yu["cases"]())
        print("Local integer enumeration")
    else:
        yu, cases = proposal(path)
        print("Pinned external enumeration")
    if check is not None:
        check()
    digest = sha256()
    count = facets = 0
    minima = []
    for _, A, B, dim, nv, nf, nn in cases:
        gaps = []
        for ray, S, loss in enumerated(yu, A, B, dim, nv, nf, nn):
            digest.update(
                (json.dumps([A, B, ray], separators=(",", ":")) + "\n").encode("ascii")
            )
            gaps.append(check_table(make, A, B, ray, S, loss))
        count += len(gaps)
        facets += nf
        minima.append(min(gaps))
        print(A, B, nn, "minimum improvement", min(gaps))
    assert (len(cases), facets, count) == (14, 1556, 1332)
    assert min(minima) == Q(3, 52_030_205)
    assert (
        digest.hexdigest()
        == "75cd0f6850b7b6e3d7a2dcc4e2c52b7d9e08bc0b060ac4a8e3a4e7c61b86f20b"
    )
    print(
        len(cases),
        "scenarios,",
        facets,
        "facets,",
        count,
        "answer tables with strict violation.",
    )
    print("Nontrivial ray digest", digest.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "verifier",
        nargs="?",
        type=Path,
        help="Optional exact pinned verify_proposal.py",
    )
    args = parser.parse_args()
    tests = run_path(str(HERE / "check.py"))
    replay(args.verifier, tests["make"], tests["check"])
