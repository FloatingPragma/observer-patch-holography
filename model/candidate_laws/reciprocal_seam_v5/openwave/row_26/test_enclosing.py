"""Conservation, frozen instruments, held station and simultaneous errors."""

import json
from math import log2, sqrt

import numpy as np

from . import area_reader, background
from . import enclosing as m


def test_estimators_and_control():
    area_reader.test_single_scalar()
    background.test_intervals()
    background.test_kernel_and_controls()
    # The pooled transfer agrees, though the two fixed-sized strata
    # have different variances. Only identical settings share both.
    data = json.loads(m.OUT.read_bytes())
    for row in data["stations"]:

        def pooled(reader, row=row):
            a, b = np.array(row["transfer"][reader]["tickets"]) / m.DEN
            x, y = 0.5 + a * m.H, 0.5 - b * m.H
            return (x + y) / 2, x * (1 - x) + y * (1 - y)

        u, v = pooled("clock")
        a, b = pooled("offset")
        assert abs(u - a) < 1e-13
        assert v == b if row["R"] == m.RIMS[0] else v > b


def test_support_control():
    # Equivalent positive shells for the changed acceptance rule.
    x = m.lapse(m.RIMS[0])
    for i, h in enumerate([1, sqrt(2)]):
        altered = (h + 0.25 / x) / 1.25
        radius = sqrt(1 - 1 / altered**2)
        assert abs(radius - [0.42083944, 0.71660878][i]) < 1e-7
        assert 0 < radius < m.RIMS[0]
        assert (radius > 1 / sqrt(2)) == bool(i)
        for r in m.RIMS:
            y = m.lapse(r)
            assert (
                abs(1.25 * (1 - y / m.lapse(radius)) - (1 - y * h + 0.25 * (1 - y / x)))
                < 1e-13
            )


def test_receipt():
    saved = json.loads(m.OUT.read_bytes())
    assert json.loads(json.dumps(m.run())) == saved
    assert (
        saved["manifest"]
        == "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
    )
    assert saved["errors"]["failure"] < 2.1e-8
    for row in saved["stations"]:
        rim = row["R"]
        cal = row["calibration"]

        def check_tape(tape, mean):
            counts = tape["first_disagreement_or_tie_only"]
            assert sum(a + b for a, b in counts) == m.N
            assert (
                sum(n * (a + b) for n, (a, b) in enumerate(counts, 1)) == tape["pairs"]
            )
            assert (
                abs(sum(a for a, _ in counts) / m.N - sqrt((1 - mean**2) / 2)) < m.ERR
            )

        check_tape(cal["rim"], rim)
        assert abs(cal["ruler"]["observed"] - rim) < 2 * m.ERR
        for index, route in enumerate(cal["routes"]):
            for axis, mean in zip(
                route["axes"], (0.5 * index, 0.5 * index, 0), strict=True
            ):
                check_tape(axis, mean)
            lo, center, hi = route["band"]
            assert lo < (1 - m.lapse(rim) * sqrt(1 + index)) / rim < hi
            assert lo < center < hi
        for trial in ("transfer", "load"):
            for key in ("clock", "offset"):
                reader = row[trial][key]
                assert reader["tickets"] == row["transfer"][key]["tickets"]
                actual = np.array(reader["tickets"]) / m.DEN
                extra = (
                    (1 - m.lapse(rim) / m.lapse(m.RIMS[0])) / (4 * rim)
                    if key == "offset"
                    else 0
                )
                target = np.array([r["band"][1] + extra for r in cal["routes"]])
                assert max(abs(actual - target)) <= 1 / m.DEN
                for j, bank in enumerate(reader["banks"]):
                    total = np.zeros(3)
                    for initial, q in zip(
                        row[trial]["offered"][j], bank["routes"], strict=True
                    ):
                        assert (
                            sum(initial) == m.N
                            and min(np.array(initial) - q["kept"]) >= 0
                        )
                        total += np.array(q["kept"]) + q["reference"]
                    assert sum(total) == 2 * m.N and list(total) == bank["public"]
                    x = (
                        0.5
                        + (2 * j - 1)
                        * m.H
                        * (actual[0] + (1 if trial == "load" else -1) * actual[1])
                        / 2
                    )
                    assert (
                        max(abs(total / (2 * m.N) - [x / 2, x / 2, 1 - x])) < m.PUBLIC
                    )
                    assert (
                        abs(-sum(p * log2(p) for p in total / (2 * m.N)) - bank["bits"])
                        < 1e-13
                    )


def test_inference():
    data = json.loads(m.OUT.read_bytes())
    for key, readers in data["estimates"].items():
        b = data["prices"][key]
        assert abs(b["total"] - int(key == "load")) < b["half_width"]
        for reader, stats in readers.items():
            load = key == "load"
            expected = {
                "intercept": float(load),
                "weighted": (1 + (1 if load else -1) * sqrt(2)) / 2,
                "residual": 0,
            }
            if load and reader == "offset":
                expected["intercept"] += 0.25
                expected["weighted"] += 0.25 / m.lapse(m.RIMS[0])
            for k, value in expected.items():
                fixed = stats["fixed_tickets"][k]
                assert abs(fixed - value) < data["errors"]["calibration"][k]
                for name in ("bits", "active"):
                    assert abs(fixed - stats[name][k]) < data["errors"][name][k]
            margin = (
                sum(data["errors"][q]["intercept"] for q in ("calibration", "bits"))
                + b["half_width"]
            )
            assert margin < 0.052
            assert (abs(stats["bits"]["intercept"] - b["total"]) > margin) == (
                load and reader == "offset"
            )


def test_an_arbitrary_signed_interior_and_unseen_matter():
    # Verify the two-moment reduction without a thin-shell pair assumption.
    source = [(0.04, -0.4), (0.1, 0.5), (0.45, 0.02), (0.67, 0.9), (0.717, -0.02)]

    def infer(points):
        return m.recover(
            [
                sum(w * (1 - m.lapse(r) / m.lapse(t)) / r for t, w in points if t < r)
                for r in m.RIMS
            ]
        )

    v = infer(source)
    assert abs(v["intercept"] - 1) < 1e-13
    assert abs(v["residual"]) < 1e-13
    # A shell between probes can spoil the withheld slope.
    assert abs(infer(source + [(0.85, 0.7)])["residual"]) > 0.05
    # Outside all apertures its signature is invisible to this test.
    assert infer(source + [(0.95, 0.7)]) == v
