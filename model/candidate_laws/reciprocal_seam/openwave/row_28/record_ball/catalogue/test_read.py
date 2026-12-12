import json
from math import cos, exp, sqrt

import pytest

from .read import HERE, clock, read


def test_discrimination():
    data = read()
    assert data == json.loads((HERE / "record.json").read_bytes())
    a, b = data["pairs"]
    assert a["means"]["cosine"] == "11/18" and b["means"]["cosine"] == "2/3"
    for case in a, b:
        for k in "from_arrivals", "from_noise":
            assert abs(case["means"][k] - 1 / 3) < 1e-9
    assert a["means"]["phase_per_gap"] > 1.02 * b["means"]["phase_per_gap"]


def test_unequal():
    third = json.loads((HERE / "unequal/record.json").read_bytes())
    p = read()["prediction"]
    assert third["faces"] == p["faces"] and third["visibility"] == p["visibility"]
    x = [r["X"] for r in third["direct"]]
    u, w = [r["lower_transfer"] for r in third["direct"][:2]]
    assert (u, w) == (p["opening"], p["next"])
    r = clock(x, third["opening_work"], u, w)
    assert r["later"] == p["later"] == x[3:5]
    assert (
        abs(r["from_arrivals"] - 1 / 3) < 1e-7 and abs(r["from_noise"] - 1 / 3) < 1e-8
    )


@pytest.mark.parametrize("step", [1 / 4, 1 / 3, (1 + 1 / 1000) / 3])
def test_changed_step(step):
    # Vary the two shears together and prepare the corresponding oscillator blank.
    x, y = -3, 0
    xs = []
    for _ in range(5):
        xs.append(x)
        y -= step * x
        x += 7 * step * y
    v = exp(-7 / sqrt(7 - 49 * step**2 / 4))
    r = clock(xs, [3, 4], (1 - v) / 2, (1 - v * cos(step)) / 2)
    for k in "from_arrivals", "from_noise":
        assert abs(r[k] - step) < 1e-12


def test_which_arm_and_zero_work_difference():
    for work, p, q in (([3, 4], 0.5, 0.5), ([3.5, 3.5], 0.46, 0.46)):
        with pytest.raises(ValueError):
            clock([-3, "-2/3", "59/27"], work, p, q)


def test_normalized_gap_circle():
    from fractions import Fraction

    for src in (
        "unequal/record.json",
        "../../../row_26/catalogue_source/readings.json",
    ):
        data = json.loads((HERE / src).read_bytes())
        for case in data.get("examples", [data]):
            seq = case["direct"]
            work = case.get("opening_work", seq[0].get("work"))
            result = clock(
                [r["X"] for r in seq], work, *[r["lower_transfer"] for r in seq[:2]]
            )
            r2 = (1 - Fraction(result["cosine"])) / 2
            assert r2 == Fraction(case["lam"], 36)
            assert abs(r2 + result["gap"] ** 2 / case["lam"] - 1) < 1e-8
