"""Predict a withheld squared distance from thirty named pairwise readings."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from read_modes import GATES, IDENTITY, RING, dsq, mul, response_modes  # noqa: E402


def pair(a, b):
    return tuple(sorted((a, b)))


def stars():
    for i, home in enumerate(RING):
        yield home, (RING[i - 1], RING[(i + 1) % 6], GATES[i])


def enrolled_pairs():
    return sorted(
        {
            pair(a, b)
            for home, neighbours in stars()
            for a, b in combinations((home, *neighbours), 2)
        }
    )


def coefficients():
    rim = [(0, 0), (1, 0), (2, 1), (2, 2), (1, 2), (0, 1)]
    pos = dict(zip(RING, rim, strict=True))
    for i, gate in enumerate(GATES):
        pos[gate] = tuple(
            3 * rim[i][j] - rim[i - 1][j] - rim[(i + 1) % 6][j] for j in range(2)
        )
    return pos


def gram_value(delta, a, b, k):
    x, y = delta
    return x * x * a + y * y * b + 2 * x * y * k


def forecast(ranges):
    """Only the enrolled pairs enter. Coordinates and the held pair are unavailable."""
    assert set(ranges) == set(enrolled_pairs())

    def d(a, b):
        return ranges[pair(a, b)]

    residuals = [
        3 * sum(d(h, v) for v in near) - sum(d(a, b) for a, b in combinations(near, 2))
        for h, near in stars()
    ]
    balance = sum(
        d(h, gate) - d(h, RING[i - 1]) for i, (h, gate) in enumerate(zip(RING, GATES))
    )
    a, b, opposite = d(13, 4), d(13, 26), d(4, 26)
    k = (a + b - opposite) / 2
    coeff = coefficients()
    errors = []
    for (i, j), got in ranges.items():
        delta = tuple(x - y for x, y in zip(coeff[i], coeff[j], strict=True))
        errors.append(abs(got - gram_value(delta, a, b, k)))
    realizable = a >= 0 and b >= 0 and a * b >= k * k and not any(errors)
    held = None
    if realizable:
        assert not any(residuals) and balance == 0
        three_near = 9 * (2 * (a + b) - opposite)
        assert three_near == 9 * d(4, 15)
        held = 2 * (d(13, 47) + d(47, 51)) - opposite
        assert held == three_near
    return dict(
        centreResiduals=list(map(str, residuals)),
        lengthExcess=str(balance),
        largestGramDiscrepancy=str(max(errors)),
        compatible=realizable,
        predictedHeldSquared=str(held) if held is not None else None,
    )


def calibration_error():
    # A perturbation of the two-arm Gram matrix that simultaneously saturates
    # the three signed coefficients in the held prediction. It is admissible
    # at sufficiently small error for a nondegenerate positive starting Gram.
    pos = coefficients()

    def perturbation(i, j):
        delta = tuple(x - y for x, y in zip(pos[i], pos[j], strict=True))
        return gram_value(delta, -Q(1, 9), -Q(1, 9), Q(7, 18))

    directions = {abs(perturbation(i, j)) for i, j in enrolled_pairs()}
    assert max(directions) == 1 and perturbation(13, 51) == 5
    return dict(
        maximumEnrolledChange="1",
        attainedHeldChange="5",
        gramPerturbation=["-1/9", "-1/9", "7/18"],
    )


def paired_areas():
    # Two possible alignments of the same three marginal range histograms.
    # All three pairs are the sides of an acute triangle in every preparation.
    def four_area_squared(a, b, c):
        assert a < b + c and b < a + c and c < a + b
        return a * b - Q(c - a - b, 2) ** 2

    together = [(5, 5, 4), (3, 3, 4)]
    opposite = [(5, 3, 4), (3, 5, 4)]
    for column in range(3):
        assert sorted(row[column] for row in together) == sorted(
            row[column] for row in opposite
        )
    together_gram = [four_area_squared(*row) for row in together]
    opposite_gram = [four_area_squared(*row) for row in opposite]
    assert together_gram == [16, 8] and opposite_gram == [11, 11]
    # 2+sqrt(2) > sqrt(11) since 4*sqrt(2)>5.
    assert 16 * 2 > 25
    return dict(
        together=together,
        opposite=opposite,
        fourSquaredAreasTogether=list(map(str, together_gram)),
        fourSquaredAreasOpposite=list(map(str, opposite_gram)),
    )


def check():
    pairs = enrolled_pairs()
    assert len(pairs) == 30 and pair(13, 51) not in pairs
    counts = json.loads((HERE.parent / "readings.json").read_text())["counts"]
    transfer = [[Q(n, 40) for n in row] for row in counts]
    instruments = {
        str(g): matrix for g, matrix in response_modes(transfer).items() if g != 1
    }
    instruments["all"] = IDENTITY
    result = {}
    for label, projector in instruments.items():
        positions = {
            **dict(zip(RING, mul(transfer, projector), strict=True)),
            **dict(zip(GATES, projector, strict=True)),
        }
        ranges = {(i, j): dsq(positions[i], positions[j]) for i, j in pairs}
        record = forecast(ranges)
        held = dsq(positions[13], positions[51])
        if label == "1/2":
            assert record["compatible"] and Q(
                record["predictedHeldSquared"]
            ) == held == Q(3, 4)
        else:
            assert not record["compatible"] and Q(record["lengthExcess"]) > 0
        assert set(record["centreResiduals"]) == {"0"}
        result[label] = dict(**record, sameInstrumentHeldSquared=str(held))
    return dict(
        pairs=pairs,
        instruments=result,
        conditionalError=calibration_error(),
        pairedAreaControl=paired_areas(),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(check(), indent=2) + "\n"
    path = HERE / "range-readings.json"
    if args.record:
        path.write_text(raw)
    assert raw == path.read_text()
    print(
        "Thirty pairs predict the held squared distance; three distance controls and sharp error bound verified."
    )
