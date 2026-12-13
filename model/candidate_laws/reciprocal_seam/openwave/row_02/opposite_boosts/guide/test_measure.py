"""Check the energy decoder against rational boosts and the booked guide."""

from fractions import Fraction as F
from math import cos, isclose, pi

from .measure import composition, run


def test_boost_control():
    # Initial E=5, px=3. A and B have exp(rapidity) 2 and 5 respectively.
    # A acts along x. B acts along y in the receiving chart, py=1.
    def boost(energy, p, factor):
        return (factor * (energy + p) + (energy - p) / factor) / 2

    def pair(positive, negative, zero):
        return (positive + negative - 2 * zero,) * 3

    for zero in (0, 19):
        def read(a, b):
            return zero + boost(boost(5, 3, F(2)**a), 1, F(5)**b)

        pairs = {
            3: pair(read(1, 0), read(-1, 0), read(0, 0)),
            6: pair(read(2, 0), read(-2, 0), read(0, 0)),
            2: pair(read(0, 1), read(0, -1), read(0, 0)),
            5: pair(read(1, 1), read(-1, -1), read(0, 0)),
            1: pair(read(1, -1), read(-1, 1), read(0, 0)),
        }
        assert pairs[6][1] / pairs[3][1] == F(9, 2)
        for b in (2, 3):
            q = composition(pairs, 3, b)[1]
            assert q > 0 and pairs[3][1] * pairs[b][1] / q == 5


def test_record_and_guide():
    results = run()
    assert [row["receiver"] for row in results] == [1014049, 1014051]
    for row in results:
        low, center, high = row["repeated_ratio"]
        assert 2.917 < low < center < high < 3.065
        for check in row["comparisons"]:
            a, b = check["steps"]

            def energy(j):
                return 17 - cos(2 * pi * j / row["ports"])

            joint = sum(energy(u + v) for u in (-a, a) for v in (-b, b))
            single = sum(energy(u) for u in (-a, a, -b, b))
            predicted = joint - 2 * single + 4 * energy(0)
            assert isclose(predicted, check["guide_Q"], abs_tol=1e-12)
            low, center, high = check["measured_Q"]
            assert low < center < high < -0.398
            assert low < predicted < high
