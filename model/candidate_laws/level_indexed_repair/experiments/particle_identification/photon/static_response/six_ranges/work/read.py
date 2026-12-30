"""Match paid tickets, reconstruct the work ruler, and test static spectral responses."""
from collections import Counter
from fractions import Fraction as F
import gzip
import json
from math import sqrt
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
STATIC = HERE.parents[1]
DOSES = (24, 48, 96, 192)
MOUNTS = ("near", "far", "one")


def bought_issues(row, original):
    sites = original["sites"][:12]
    initial = original["initial"]
    issues, receipts = Counter(), Counter()
    for idx, (u, encoded) in enumerate(zip(sites, row["books"], strict=True)):
        outgoing, incoming = original["chart"][str(u)]
        next_door = initial[idx]
        for word in bytes.fromhex(encoded):
            if word < 3:
                assert word == next_door
                next_door = (word + 1) % 3
                issues[u, outgoing[word]] += 1
            else:
                assert 3 <= word < 6
                receipts[incoming[word - 3], u] += 1
    ring = set(sites[:6])
    for edge in issues.keys() | receipts.keys():
        if edge[0] in ring or edge[1] in ring:
            assert issues[edge] == receipts[edge]
    return [sum(issues[u, v] for v in original["chart"][str(u)][0]) for u in sites[:6]]


def squared_ranges(by_source):
    # Common factor 1/(3N) cancels from every test below.
    return [[by_source[i][i] + by_source[j][j] - by_source[i][j] - by_source[j][i]
             for j in range(6)] for i in range(6)]


def positive_definite(matrix):
    # Exact symmetric elimination. Positive pivots certify all leading minors.
    while matrix:
        pivot = matrix[0][0]
        if pivot <= 0:
            return False
        matrix = [[x - row[0] * y / pivot for x, y in zip(row[1:], matrix[0][1:], strict=True)]
                  for row in matrix[1:]]
    return True


def certify_dimension(distance):
    # Columns e_i-e_j. Their span consists of zero-sum vectors.
    even_odd = ((0, 2), (0, 4), (1, 3), (1, 5))
    all_five = tuple((0, j) for j in range(1, 6))
    maximum = max(map(max, distance))
    for basis, fraction in ((all_five, F(8, 100)), (even_odd, F(1, 10))):
        matrix = []
        for i, j in basis:
            row = []
            for left, right in basis:
                dot = int(i == left) - int(i == right) - int(j == left) + int(j == right)
                form = -distance[i][left] + distance[i][right] + distance[j][left] - distance[j][right]
                row.append(form - 5 * maximum * fraction * dot)
            matrix.append(row)
        assert positive_definite(matrix)


def above_massless(distance, rates):
    # For a positive inverse-range component, the endpoint contrast lies in (0,1).
    p, q, r = distance[0][1:4]
    assert 0 < p < q < r
    g1, g2, g3 = rates
    a = (g2 - g3) / (g1 - g3)
    assert g1 > g2 > g3 and 0 < a < 1
    b = 1 - a
    # Observed g2 above the massless interpolation iff a/sqrt(p)+b/sqrt(r)>1/sqrt(q).
    remainder = F(1, q) - a*a/p - b*b/r
    cross_squared = 4*a*a*b*b/(p*r)
    assert remainder < 0 or remainder**2 != cross_squared
    above = remainder < 0 or remainder**2 < cross_squared
    x, y, z = (1/sqrt(value) for value in (p, q, r))
    massless = float(g3) + (y - z)/(x - z) * float(g1 - g3)
    return above, massless


def main():
    records = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(records) == {"1", "202"}
    static_reader = runpy.run_path(str(STATIC / "read.py"))["read_records"]
    for level, cases in records.items():
        archive = "small" if level == "1" else "books"
        original = json.loads(gzip.decompress((STATIC / f"{archive}.json.gz").read_bytes()))
        _, static, _ = static_reader(original, {"near": (), "far": tuple(range(6)), "one": (0,)})
        assert len(cases) == 75
        for mount in MOUNTS:
            blank = cases[f"{mount}/0/0"]
            assert blank["books"] == [""] * 12 and bought_issues(blank, original) == [0] * 6
            # In a full restored cycle each working door is used equally often,
            # so one third of all issues per launch is the original exterior rate.
            restored = squared_ranges(static[mount])
            rates = [static[mount][j][0] for j in (1, 2, 3)]
            assert above_massless(restored, rates)[0]
            for n in DOSES:
                issues = [bought_issues(cases[f"{mount}/{n}/{j}"], original) for j in range(6)]
                squared = squared_ranges(issues)
                certify_dimension(squared)
                assert any(squared[0][j] * restored[0][1] != squared[0][1] * restored[0][j]
                           for j in (2, 3))
                excluded, upper = above_massless(squared, rates)
                assert excluded == ((level, mount, n) != ("1", "one", 24))
                if n == 96:
                    print(f"Level {level}, {mount}, 96 grants: squared numerators {squared[0][1:4]}, "
                          f"measured middle rate {rates[1]}, spectral upper {upper:.8f}.")
    print("24 range panels verified; every symmetric mount exceeds the positive free-space spectral bound.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
