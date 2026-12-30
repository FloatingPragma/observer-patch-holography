"""Test one reciprocal inverse-distance interpretation of the six paid response books."""

from fractions import Fraction as Q
from itertools import combinations
import json
from math import lcm, prod
from pathlib import Path
import sys

from sympy import Matrix, Poly, QQ, symbols

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from read import read_archive  # noqa: E402

sys.path.insert(0, str(HERE))
from held import held_ranges  # noqa: E402

T = symbols("t")
FIVE = ((0, 1, 2, 3, 4), (0, 1, 2, 3, 5))


def calibration_rank(response):
    """Each receiver may put its own affine scale on its response."""
    equations = []
    for i, j in combinations(range(6), 2):
        if (i, j) in ((0, 5), (3, 5)):
            continue
        row = [0] * 12
        row[2 * i : 2 * i + 2] = [response[i][j], 1]
        row[2 * j : 2 * j + 2] = [-response[j][i], -1]
        equations.append(row)
    return Matrix(equations).rank()


def interpolate_volume(counts, sites):
    """Return the primitive five-point volume numerator away from distance poles."""
    edges = [(i, j, counts[i][j]) for i, j in combinations(sites, 2)]

    def cleared(t):
        # The first row and column contain the affine entries of Cayley–Menger.
        cm = Matrix.zeros(6)
        for k in range(1, 6):
            cm[0, k] = cm[k, 0] = 1
        for i, j, value in edges:
            a, b = sites.index(i) + 1, sites.index(j) + 1
            cm[a, b] = cm[b, a] = Q(1, (value - t) ** 2)
        value = cm.det(method="domain-ge") * prod((v - t) ** 4 for _, _, v in edges)
        assert value.is_Integer
        return int(value)

    # Ten edges, each used at most twice per term. Each nonzero determinant
    # term has four squared ranges. Clearing all ten denominators gives degree <= 32.
    nodes = [-1 - i for i in range(33)]
    diffs = [cleared(t) for t in nodes]
    one = Poly(1, T, domain=QQ)
    basis = one
    result = 0 * one
    for k, node in enumerate(nodes):
        result += diffs[0] * basis
        diffs = [b - a for a, b in zip(diffs, diffs[1:])]
        basis = (basis * Poly(T - node, T, domain=QQ)).mul_ground(Q(-1, k + 1))
    assert result.eval(-34) == cleared(-34)
    for value in {v for _, _, v in edges}:
        while result.eval(value) == 0:
            result = result.exquo(Poly(T - value, T, domain=QQ))
    return result.primitive()[1]


def symmetric_ranges(response):
    adjacent, second, opposite = response[0][1:4]
    assert adjacent > second > opposite
    rates = [response[0][0], adjacent, second, opposite, second, adjacent]
    assert all(response[i][j] == rates[(i - j) % 6] for i in range(6) for j in range(6))
    r = (second - opposite) / (adjacent - opposite)

    def ratios(x):
        return x / (x + 1), x / (x + r)  # d1/d3 and d2/d3

    low, high = Q(0), Q(4)
    assert sum(v * v for v in ratios(high)) > 1
    for _ in range(45):
        mid = (low + high) / 2
        if sum(v * v for v in ratios(mid)) < 1:
            low = mid
        else:
            high = mid
    # Strictly increasing, so the bracket contains the unique positive root.
    first_lo, second_lo = ratios(low)
    first_hi, second_hi = ratios(high)
    assert second_hi**2 < 3 * first_lo**2  # positive squared height
    return (second_lo / first_hi, second_hi / first_lo), (1 / first_hi, 1 / first_lo)


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    paths, response, doses = read_archive("books.json.gz")
    _, small, small_doses = read_archive("small.json.gz")
    assert (small, small_doses) == (response, doses)
    assert all(calibration_rank(g) == 10 for g in response.values())
    fits = {mount: symmetric_ranges(response[mount]) for mount in ("near", "far")}
    one = response["one"]
    training = [
        pair for pair in combinations(range(6), 2) if pair not in ((0, 5), (3, 5))
    ]
    scale = lcm(*(one[i][j].denominator for i, j in training))
    trained = [[None] * 6 for _ in range(6)]
    for i, j in training:
        value = scale * one[i][j]
        assert value.denominator == 1 and one[i][j] == one[j][i]
        trained[i][j] = trained[j][i] = value.numerator
    assert scale == 816
    first_volume = interpolate_volume(trained, FIVE[0])
    predicted = held_ranges(trained, first_volume)
    # Calibrate the forwarder on a separate mount and source. Only the formerly
    # holding door at station 0 changes in the asymmetric trial.
    flow = [edge for path in paths["far/2"] for edge in zip(path, path[1:])]
    returned_fraction = Q(flow.count((6, 0)), flow.count((0, 6)))
    assert returned_fraction == Q(1, 3)
    near = response["near"]
    from_return = returned_fraction * near[0][5] / (1 - returned_fraction * near[0][0])
    boundary_rates = [near[i][5] + near[i][0] * from_return for i in (0, 3)]
    assert boundary_rates == [Q(7, 34), Q(4, 51)]
    assert boundary_rates == [one[i][5] for i in (0, 3)]
    actual = doses["one"][5] * one[0][5]
    reverse = doses["one"][0] * one[5][0]
    assert (actual, reverse) == (168, 7) and (doses["one"][5], doses["one"][0]) == (
        816,
        34,
    )
    assert predicted[0][1] < actual < predicted[1][0]
    assert Q("135.54") < predicted[0][0] <= predicted[0][1] < Q("135.56")
    assert Q("194.79") < predicted[1][0] <= predicted[1][1] < Q("194.81")
    counts = [[scale * x for x in row] for row in one]
    polynomials = [first_volume, interpolate_volume(counts, FIVE[1])]
    assert [p.degree() for p in polynomials] == [24, 24]
    assert polynomials[0].gcd(polynomials[1]).degree() == 0
    for mount, intervals in fits.items():
        print(mount, "d2/d1 and d3/d1", [round(float(lo), 6) for lo, _ in intervals])
    print("One promoted catcher: the two five-station volumes have no common zero.")
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "six-observer-ranges" and deck["rows"] == ["OW-20"]
    displayed = [[v["value"] for v in f["values"]] for f in deck["frames"]]
    assert displayed[0] == [
        f"{float(fits[mount][0][0]):.4f}" for mount in ("near", "far")
    ]
    assert displayed[1] == [f"{float(lo):.2f}" for lo, _ in predicted]
    assert displayed[2] == [
        f"{actual} / {doses['one'][5]}",
        f"{reverse} / {doses['one'][0]}",
    ]
    assert displayed[3] == [str(816 * r) for r in boundary_rates]
    print("Two mirror placements:", displayed[1], "measured:", displayed[2])
    print("Calibrated return predicted both withheld counts:", displayed[3])


if __name__ == "__main__":
    main()
