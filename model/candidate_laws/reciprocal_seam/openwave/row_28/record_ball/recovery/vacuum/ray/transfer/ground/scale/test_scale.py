from cmath import exp
from fractions import Fraction as Q
from itertools import product
import json

import pytest

from . import read


def saved():
    return json.loads((read.HERE / "record.json").read_bytes())


def test_receipt():
    assert saved() == read.audit()


def rates(z):
    return [(1 - z.real) / 6, (1 + z.imag) / 6]


def test_changed_setting_unknown_background():
    # Hidden common phase and visibility. The decoder never sees either.
    for phi in [0.2, 1.9, -3.11]:
        z = 0.981 * exp(1j * phi)
        for k in [0.0625, 0.079]:
            for f in [-1 / 27, 1 / 243]:
                banks = [rates(z * exp(1j * k * x)) for x in [0, -1, f]]
                gain, motion = read.decode(banks)
                assert abs(gain - k) < 1e-12
                assert abs(motion / gain - f) < 1e-10
    with pytest.raises(ValueError):
        read.decode([rates(0)] * 3)
    with pytest.raises(ValueError):
        read.decode([rates(z)] * 3)


def test_precision_corners():
    for item in saved()["stations"]:
        ideal = read.decode(item["rates"])
        for signs in product([-1, 1], repeat=6):
            perturbed = [
                [Q(str(r)) + signs[2 * i + j] * read.EPS for j, r in enumerate(row)]
                for i, row in enumerate(item["rates"])
            ]
            found = read.decode(perturbed)
            assert all(
                abs(x - y) < read.ANGLE for x, y in zip(ideal, found, strict=True)
            )


def test_false_age_and_held_hand():
    table = read.arrivals()
    for item in saved()["stations"]:
        levels = table[item["edge"]]
        n = item["field_age"]
        other = item["nearest_field_age"]
        k = Q(item["gain"])
        # An unmatched background drift in the live bank can forge a different age.
        base, side, live = item["rates"]
        x, y = read.vector(live)
        fake = rates(complex(x, y) * exp(1j * float(k * (levels[other] - levels[n]))))
        assert max(abs(p - q) for p, q in zip(fake, live, strict=True)) < 1e-6
        assert read.ages(levels, *read.decode([base, side, fake])) == [other]
        assert read.counts(Q(str(item["hand"])), k) == [n]
        assert other != n
