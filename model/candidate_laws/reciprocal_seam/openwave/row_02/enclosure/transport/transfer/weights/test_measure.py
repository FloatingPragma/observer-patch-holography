"""Count strict origins independently and test the weighted electrical contrast."""

from fractions import Fraction as F
import json
from math import exp, isclose, log

from . import measure as m


def test_replay():
    data = json.loads(m.OUTPUT.read_bytes())
    assert m.run(data["chart"]) == data
    assert m.prior() == [F(1, 7)]*7
    assert data["sites"][0:3:2] == [1553777120, 1553777122]


def test_one_split_count():
    # A retained sharp word with one lower has at most one prior split.
    data = json.loads(m.OUTPUT.read_bytes())
    ranks = data["chart"]["ranks"]
    assert all(load == 1 for leaf, _, _, load in data["chart"]["exterior"] if leaf in (6, 8))
    for seat, stages in data["weights_in_units_of_7_to_minus_12"].items():
        for leaves, primary in stages["primary"].items():
            assert stages["home"][leaves] == ["1", "1"]
            for j, pos in enumerate((0, 2)):
                upper_spoke = str(pos) not in leaves
                double_first = ranks[6+pos] < min(ranks[pos], ranks[(pos-1) % 6])
                # D at lower, V at upper yields zero electric write.
                quiet_current = 2 + upper_spoke if seat == "upper" else upper_spoke * double_first
                # V at lower, D at upper always succeeds for an adjacent upper.
                moved = (2 if seat == "upper" else 0) + upper_spoke
                assert F(primary[j]) == 1 + F(quiet_current + moved, 2)
                assert F(stages["zero_writes"][leaves][j]) == 1 + F(quiet_current, 2)


def test_signed_contrasts():
    data = json.loads(m.OUTPUT.read_bytes())
    weights = data["weights_in_units_of_7_to_minus_12"]

    def cross(seat, stage):
        rows = weights[seat][stage]
        a, b = map(F, rows["015"])
        c, d = map(F, rows["123"])
        return a*d/(b*c)

    assert cross("vacancy", "home") == cross("upper", "home") == 1
    assert cross("upper", "primary") / cross("vacancy", "primary") == F(27, 16)
    assert cross("vacancy", "zero_writes") / cross("upper", "zero_writes") == F(25, 24)
    for seat in weights:
        for stage in ("primary", "zero_writes"):
            assert cross(seat, stage) < 1


def test_field_reader():
    # Plant Gibbs weights at positive gain six with a common unknown site price.
    cases = json.loads((m.HERE.parent / "readings.json").read_bytes())["cases"]
    odds = {}
    for key in ("015", "123"):
        p0 = exp(-6 * float(F(cases[key]["opening"])))
        p2 = exp(-6 * float(F(cases[key]["arrival"])) - 0.7)
        odds[key] = log(p0 / p2)
    assert isclose(odds["015"] - odds["123"], 2)
