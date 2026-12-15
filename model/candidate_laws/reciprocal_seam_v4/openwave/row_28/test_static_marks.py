"""Two four-station v4 comparisons, static optical signs and sharpness controls."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import acos, ceil, cos, factorial, pi, sin
from pathlib import Path

RECORD = Path(__file__).parents[1] / "row_27" / "direct_marks.json"
PIN = "fd7c5478f1c2b252cf19f958b63d4365197b8b7bbc6ca7825e31e5de4ec136f9"


def test_launches_and_chord_bound():
    raw = RECORD.read_bytes()
    assert sha256(raw).hexdigest() == PIN
    data = json.loads(raw)
    launches = data["launches_per_sender"]
    assert set(range(0, 30, 3)) | set(range(0, 30, 5)) <= set(launches)
    eps = F(1, 20)
    c = F(3, 5) * (1 + eps) / (1 - eps)
    assert c / (1 - c) == F(63, 32) < 2

    def trig(x, p):  # enclosing partial sums for sin (p=1) and cos (p=0)
        assert 0 < x < F(3, 2)
        terms = [(-1) ** k * x ** (2 * k + p) / factorial(2 * k + p) for k in range(12)]
        return sum(terms), sum(terms[:-1])

    lo, hi = F("1.19828524"), F("1.19828525")
    assert 2 * trig(3 * lo / 5, 1)[1] ** 2 < trig(lo, 1)[0] ** 2
    assert 2 * trig(3 * hi / 5, 1)[0] ** 2 > trig(hi, 1)[1] ** 2
    assert 1 / trig(lo, 0)[1] > F("2.747589")
    assert 1 / trig(hi, 0)[0] < F("2.747590")
    assert 1 / trig(8 * lo / 9, 0)[1] > F("2.06449")
    assert 1 / trig(16 * lo / 9 - F(11, 7), 0)[1] > F("1.179")
    assert F(8, 5) > F(22, 7) / 4


def test_equal_rates_give_all_the_same_bins():
    data = json.loads(RECORD.read_bytes())
    launches = data["launches_per_sender"]
    assert len(launches) == 14 and len(data["groups"]) == 2
    for bank in data["groups"].values():
        faces = bank["faces"]
        assert len(bank["tags"]) == 12
        for tag in bank["tags"]:
            i, j = (faces.index(tag[k]) for k in ("sender", "receiver"))
            diagonal = abs(i - j) == 2
            assert i != j and tag["first"] == (6 if diagonal else 3)
            assert abs(tag["contrast"]) > data["threshold"] + 1e-6
            for z in (1.1983, 1.45):
                # Unit optical 3-sphere at polar angle z, quarter turns.
                side = acos(cos(z) ** 2)
                dt = (side / 3 + 2 * z / 5) / 2
                distance = acos(cos(z) ** 2 + sin(z) ** 2 * cos((i - j) * pi / 2))
                for n in launches:
                    assert ceil(n + distance / dt) == n + tag["first"]
                assert 2.747589 < 1 / cos(z)
                if z == 1.1983:
                    assert 1 / cos(z) < 2.74770
                # The same bins on an ordinary flat square with edge routing.
                hops = min(abs(i - j), 4 - abs(i - j))
                assert ceil(2.7 * hops) == tag["first"]
