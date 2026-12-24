"""Agreement, conservation, held probe replies and the independent transfer account."""

import json
from itertools import permutations
from fractions import Fraction
from pathlib import Path
import numpy as np
import pytest
from flint import fmpq as Q

from . import agreement, delay, kernel, reader, trial
from ..hinge import law
from ..hinge.screen import Screen

HERE = Path(__file__).parent


def reference(name, control=False):
    folder = HERE.parent / "hinge_pairs" if control else HERE
    return json.loads((folder / f"{name}.json").read_text())


def test_agreement():
    if agreement.orbit() != reference("agreement"):
        pytest.fail("Changed conditional comparison")
    # Keep the original lane-only rotation mistake detectable at contact 0-1.
    s = Screen(0)
    opening = law.opening(s, 14130311)
    opening[0, 0] *= -1
    opening[1, 2] *= -1
    words, _ = kernel.release(s, opening, 1)
    first, second = words[0, :2]
    assert agreement.report(first, 0)[3] == agreement.report(second, 2)[3] == 0
    assert agreement.report(np.roll(second, -2, axis=1), 0)[3] == 1


@pytest.mark.parametrize("size", [5, 7, 9])
def test_local_involution(size):
    x = [[Q((i + 1) * (j - 1), 3) for j in range(size)] for i in range(3)]

    def total(z):
        return sum(a * a for row in z for a in row)

    y = kernel.scatter(x, 60)
    assert total(x) == total(y)
    assert kernel.scatter(y, 60) == x
    assert kernel.scatter([[v * (-3) for v in row] for row in x], 540) == [
        [v * (-3) for v in row] for row in y
    ]
    for order in permutations(range(3)):

        def reorder(z):
            return [[z[i][k] for k in order] + z[i][3:] for i in order]

        assert kernel.scatter(reorder(x), 60) == reorder(y)
    assert kernel.scatter(x, total(x)) == [
        [2 * sum(row) / size - v for v in row] for row in x
    ]
    with pytest.raises(ValueError):
        kernel.scatter(x, 0)


@pytest.mark.parametrize("control", [False, True])
def test_probe(control):
    rows = trial.survey(control)
    if rows != reference("ratio_probe", control):
        pytest.fail("Changed first probe")
    for row in rows:
        for panel in row["placements"]:
            unmarked, source, other, both = panel["readings"]
            for x, y in ((unmarked, source), (other, both)):
                assert x["probe"] == y["probe"]
                assert x["source"] != y["source"]
                diff = Fraction(x["power"]) - Fraction(y["power"])
                assert abs(diff) in (Fraction(96, 5), Fraction(96, 25))
                delta = Fraction(x["factor"]) - Fraction(y["factor"])
                assert (delta == 0) if control else (diff * delta < 0)
                for z in (x, y):
                    assert z["fixed"] == control and z["ratio"] != control
            assert list(map(Fraction, other["probe"])) == [
                -Fraction(x) for x in unmarked["probe"]
            ]


@pytest.mark.parametrize("control", [False, True])
def test_return(control):
    rows = trial.survey(control, late=True)
    if rows != reference("ratio_return", control):
        pytest.fail("Changed retained signal")
    signs = set()
    for row in rows:
        exposures = row["placements"][0]["readings"]
        for r in exposures:
            visits = r["later"]
            assert len(visits) == 3
            assert [v["contrast"] for v in visits] == [False, True, True]
            assert visits[1]["loss"] and visits[1]["reverse"]
            for v in visits:
                assert v["tracks"] != control and v["unit"] == control
                assert v["ratio"] == (9 if control else 0)
                assert v["fixed"] == (0 if control else 9)
            assert (
                2 * Fraction(r["factor"]) ** 2
                + Fraction(visits[0]["held_fraction"])
                + Fraction(visits[0]["reflected_fraction"])
                == 1
            )
        for a, b in (exposures[:2], exposures[2:]):
            diff = Fraction(a["power"]) - Fraction(b["power"])
            held = Fraction(a["later"][0]["held_fraction"]) - Fraction(
                b["later"][0]["held_fraction"]
            )
            signs.add((diff * held > 0) - (diff * held < 0))
    assert signs == ({0} if control else {-1, 1})


def test_singular_comparisons():
    a = np.array([Q(i) for i in (0, 1, 2)], dtype=object)
    assert delay.solve(a, -a, a) is None
    with pytest.raises(ValueError):
        delay.solve(a, np.roll(a, 1), 2 * a)
    with pytest.raises(ValueError):
        reader.forecast(np.zeros((3, 3, 3)), np.zeros((2, 3, 3)), [0, 1, 2])
