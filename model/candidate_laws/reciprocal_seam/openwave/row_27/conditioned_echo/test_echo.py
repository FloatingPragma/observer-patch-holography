"""Reconstruct the predictions and read the deposited hand and ring counts."""

from fractions import Fraction as Q
import json
from hashlib import sha256
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_27.conditioned_echo.bench import (
    check,
    UNIT,
)
from model.candidate_laws.reciprocal_seam.openwave.row_27.conditioned_echo.clocks import (
    hands,
    MAX_BANKS,
)
from model.candidate_laws.reciprocal_seam.openwave.row_27.conditioned_echo.measure import (
    forecasts,
    source_book,
)
from model.candidate_laws.reciprocal_seam.openwave.row_27.conditioned_echo.routes import (
    HERE,
    PEERS,
    CENTER,
    Chart,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.consensus_code import (
    instrument as op,
)

data = json.loads((HERE / "measurements.json").read_bytes())
local = json.loads((HERE / "single.json").read_bytes())


def test_all_fronts_from_fresh_chart():
    w, _ = op.release(1, CENTER)
    assert data["source"] == json.loads(json.dumps(source_book(w)))
    for k, arm in enumerate(data["panels"]):
        c = Chart(op.enroll(w, CENTER, PEERS[k]))
        for name, row in arm["stations"].items():
            a, b = map(int, name.split("-"))
            forecast = c.travel(a, b)
            assert row["prediction"] == forecast
            marks = row["events"]
            check(forecast, marks["call"], 0)
            check(c.travel(b, a), marks["reply"], marks["sent"])
            assert marks["home_checked"] == 2 * forecast["first"] + 2
            assert abs(marks["call"]["degrees"] - forecast["degrees"]) < 1e-4
            for mark in ("call", "reply"):
                record = marks[mark]
                assert abs(record["mark"] - record["check"]) <= 2
                assert (
                    abs(record["magnetic_counts"][1] - record["magnetic_counts"][0])
                    == record["mark"]
                )
                for (off, on), d in zip(
                    record["electric_counts"], record["rim"], strict=True
                ):
                    assert abs(on - off) == abs(d)


def test_signed_predictions_and_null():
    out = forecasts(data["panels"], data["source"])
    assert out == data["comparison"]
    plus = Q(25856, 327743)
    for pair, sign in (("22-16", 1), ("6-24", -1), ("6-16", 0)):
        assert Q(out["high_minus_low"][pair]["predicted"]) == sign * plus
        assert (
            len({arm["stages"][pair]["unselected_radians"] for arm in out["arms"]}) == 1
        )
    expected = [(4, 41, 26), (3, 1, 0), (3, 2, 0)]
    for arm, (n, count, bypass) in zip(data["panels"], expected, strict=True):
        f = arm["stations"]["22-16"]["prediction"]
        assert (f["first"], f["routes"], f["avoiding_aperture"]) == (n, count, bypass)
    fixed = data["panels"][0]["stations"]["6-16"]["prediction"]
    assert all(r["stations"]["6-16"]["prediction"] == fixed for r in data["panels"])


def test_clock_and_held_checks():
    for arm in data["panels"]:
        round_trip = arm["stations"]["22-16"]["clocks"]["round_trip"]
        assert (
            hands.outward(hands.elapsed(round_trip, MAX_BANKS)) == round_trip["radians"]
        )
        report = arm["echo_calibration"]
        for compare, value in (("measured", 1), ("fast_remote", 0.8)):
            low, high = report[compare]["A_phase_per_B_phase"]
            assert low < value < high
        broken = arm["stations"]["22-16"]["events"]["call"] | dict(mark=UNIT)
        with pytest.raises(ValueError):
            check(arm["stations"]["22-16"]["prediction"], broken, 0)


def test_local_detector():
    assert (
        local["sha256_main"]
        == sha256((HERE / "measurements.json").read_bytes()).hexdigest()
    )
    for i, arm in enumerate(local["panels"]):
        d = 4 if i == 0 else 3
        for mode, start, count in (("rings", 0, d - 1), ("transfers", 1, d)):
            for row in arm[mode]:
                assert row["marks"][0]["appointment"] == count
                assert row["marks"][-1]["appointment"] == 2 * count + 2
                lo, hi = hands.elapsed(row["elapsed"], MAX_BANKS)
                assert lo < 2 * count + 2 - start < hi
                for a, series in enumerate(row["first_series"]):
                    assert len(series) == count + 1
                    assert set(series[:-1]) == {"0"}
                    for index in (0, 1):
                        x, y = row["marks"][2 * a + index]["counts"]
                        assert abs(y - x - (-1) ** index * UNIT * Q(series[-1])) <= 1
