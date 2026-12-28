"""Exact angular-energy controls and reproduction of the native covered-outlet test."""
import argparse
from fractions import Fraction as F
from itertools import combinations, permutations, product
import json
from math import prod
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PROJECTIONS = ((0, 1), (0, 2), (1, 2))
X = (F(1), F(0), F(0))
Y = (F(0), F(1), F(0))


def negative(n):
    return tuple(-z for z in n)


def moments(hits, plane):
    i, j = plane
    matrix = [[F(0) for _ in range(3)] for _ in range(3)]
    for energy, n in hits:
        assert energy > 0 and sum(z*z for z in n) == 1
        coords = (1, n[i], n[j])
        for a, b in product(range(3), repeat=2):
            matrix[a][b] += energy * coords[a] * coords[b]
    return matrix


def determinant_interval(matrix, error):
    """Enclose the determinant when every calibrated entry has this absolute error."""
    low = high = F(0)
    for perm in permutations(range(3)):
        sign = (-1) ** sum(perm[i] > perm[j] for i, j in combinations(range(3), 2))
        terms = [prod(ends) * sign for ends in product(*[
            (matrix[i][j] - error, matrix[i][j] + error) for i, j in enumerate(perm)
        ])]
        low += min(terms)
        high += max(terms)
    return low, high


def triangle_sum(hits, plane):
    i, j = plane
    ans = F(0)
    for (a, n), (b, m), (c, s) in combinations(hits, 3):
        cross = (m[i]-n[i])*(s[j]-n[j]) - (s[i]-n[i])*(m[j]-n[j])
        ans += a*b*c*cross**2
    return ans


def detect(hits):
    results = []
    for plane in PROJECTIONS:
        det = triangle_sum(hits, plane)
        assert determinant_interval(moments(hits, plane), 0) == (det, det)
        results.append(det)
    assert any(results) == (len({n for _, n in hits}) >= 3)
    return results


def balance(hits):
    return [sum(e for e, _ in hits)] + [sum(e*n[i] for e, n in hits) for i in range(3)]


def check():
    n = (F(-3, 5), F(4, 5), F(0))
    m = (F(-3, 5), F(-4, 5), F(0))
    pair = [(4, X), (4, negative(X))]
    triple = [(3, X), (F(5, 2), n), (F(5, 2), m)]
    split = [(1, X), (3, X), (4, negative(X))]
    four = [(2, X), (2, negative(X)), (2, Y), (2, negative(Y))]
    for case in (pair, triple, split, four):
        assert balance(case) == [8, 0, 0, 0]
    assert detect(pair) == detect(split) == [0, 0, 0]
    assert detect(triple) == [F(3072, 25), 0, 0]
    bearings = [d for _, d in triple]
    # Only the total and directions enter this independent three-ray rest reconstruction.
    areas = [abs(bearings[i][0]*bearings[j][1] - bearings[i][1]*bearings[j][0])
             for i, j in ((1, 2), (2, 0), (0, 1))]
    forecast = [8 * area / sum(areas) for area in areas]
    assert forecast == [e for e, _ in triple]
    assert detect(four)[0] > 0
    for plane in PROJECTIONS:
        assert moments(pair, plane) == moments(split, plane)
    # A third ray can make an arbitrarily small deposit.
    eps = F(1, 100)
    soft = [(4 - eps/2, X), (4 - eps/2, negative(X)), (eps/2, Y), (eps/2, negative(Y))]
    assert balance(soft) == balance(pair) and sum(e for e, _ in soft[2:]) == eps
    assert 0 < detect(soft)[0] < detect(triple)[0]
    # Bound a two-direction impostor even allowing a calibrated amount of background.
    err, beta = F(1, 100), F(1, 5)
    low, high = determinant_interval(moments(triple, PROJECTIONS[0]), err)
    impostor_cap = 8 * beta * (8 + err)**2
    assert low > impostor_cap
    archive = HERE.parents[1] / "experiments/particle_identification/outlets/three_captures/hidden/read.py"
    counts = runpy.run_path(str(archive))["score"]()["comparisons"]
    assert (counts["positiveForecasts"], counts["indistinguishableLatePairs"]) == (72, 84)
    return dict(
        controlFourMomentum=[8, 0, 0, 0],
        projections=["xy", "xz", "yz"],
        threeRayRestEnergyForecast=list(map(str, forecast)),
        angularWitness={k: list(map(str, detect(v))) for k, v in
                        (("two", pair), ("three", triple), ("collinearSplit", split),
                         ("four", four), ("twoPlusSoftOpposite", soft))},
        illustrativeUncertainty=dict(entryHalfWidth=str(err), backgroundEnergyUpper=str(beta),
                                     witnessInterval=list(map(str, (low, high))),
                                     twoRayWithBackgroundUpper=str(impostor_cap)),
        nativeCoveredWorkComparison=counts,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    result = json.dumps(check(), indent=2) + "\n"
    path = HERE / "controls.json"
    if args.record:
        path.write_text(result)
    assert path.read_text() == result
    print("Verified the angular controls and the native 72 positive and 84 ambiguous outlet comparisons.")
