"""Clock messages and predictions by W before a later payment at Z."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

PEER = (
    Path(__file__).parent
    / "experiments/particle_identification/joint/field_probe_x/reversible_command"
    "/continuation/lattice/same_clock/peer"
)


def test_identify_changed_receipts():
    detector = run_path(str(PEER / "detection.py"))
    assert detector["proof"]()[-2:] == (25, 0)
    reader = run_path(str(PEER / "read.py"))
    results = reader["check"]()
    assert len(results) == 7
    assert results["records", "changed"] == (1746, 1, 90)
    for arm, changed in (("base", 0), ("one", 1), ("odd", 8), ("even", 8), ("all", 16)):
        assert results["later", arm] == (27948, changed, 1440)


def test_joint_prediction():
    answers = run_path(str(PEER / "answers.py"))
    readings = answers["verify"]()
    assert set(readings) == {"5/1", "6/-1"}
    for report in readings.values():
        assert report == (
            (1, F(7, 16), F(49, 256)),
            2304,
            (1, F(1, 16), F(1, 256)),
            1440,
        )


def test_restoring_lengths():
    proof = run_path(str(PEER / "probe.py"))["proof"]()
    assert [proof[n][2][2] for n in (6, 8, 10)] == [0, 0, 8]


def test_w_alone():
    trials = run_path(str(PEER / "read_probe.py"))["check"]()
    assert trials["records"][0] == 144
    n, (waiting, paid) = trials["later"]
    assert n == 2305
    assert waiting == {0: 1536, 1: 576, 2: 192}
    assert paid == {33358336: 1536, 33358340: 768}


def test_fresh_optical_sources():
    forecasts = run_path(str(PEER / "free_release" / "read.py"))["check"]()
    assert sum(n for (nine, _), n in forecasts.items() if not nine) == 243
    assert sum(n for (nine, _), n in forecasts.items() if nine) == 27


def test_first_credit_controls():
    detector = run_path(str(PEER / "phase" / "read.py"))
    table = detector["check"]()
    assert len(table) == 10
    assert table["NPNPP"] == {"00": 2, "01": 1, "10": 1, "11": 1}


def test_six_job_bills():
    readings = run_path(str(PEER / "bills" / "read.py"))["check"]()
    assert len(readings) == 4
    for (_, order), ((west, second), totals) in readings.items():
        assert totals == (275203, 2306)
        assert west[1][-1] == F(49, 256)
        assert second[1][-1] == (F(1, 256) if order == "PNNWWPNNWP" else F(101, 1280))


def test_job_location_and_echo():
    check = run_path(str(PEER / "bills" / "return" / "read.py"))["check"]
    assert check() == {
        "direct": 1332,
        "unanswered": 136,
        "threshold": 216,
        "eighth": 48,
        "paired": 416,
        "outside": 16,
    }


def test_choice_before_first_payment():
    readings = run_path(str(PEER / "choice" / "read.py"))["check"]()
    assert readings == {mount: [2, 2, 1, 4] for mount in ("4/1", "5/1", "6/-1")}


def test_repeated_drive():
    readings = run_path(str(PEER / "periods" / "read.py"))["check"]()
    assert readings["WWP"][1:] == ((20, 12, 4), (9, 3, 9))
    assert readings["WPW"][1:] == ((20, 12, 4), (9, 9, 9))
    assert readings["ZZP"][1:] == ((4, 12, 20), (9, 3, 9))


def test_exterior_sign_switch():
    result = run_path(str(PEER / "choice" / "trine" / "read.py"))["check"]()
    assert result == (15, 12, F(3, 4))


def test_direct_clock_windows():
    spans = run_path(str(PEER / "periods" / "windows.py"))["check"]()
    assert spans["WWP"][2] == (1, 7, 4)
    assert spans["WPW"][1] == (4, 1, 1)
    assert spans["ZZP"][0] == (7, 4, 1)


def test_sign_delivery_and_calibration():
    trine = PEER / "choice" / "trine"
    assert run_path(str(trine / "share" / "read.py"))["check"]() == 768
    assert run_path(str(trine / "calibrate.py"))["check"]() == (165, 3)


def test_modular_switch_on_two_populations():
    result = run_path(str(PEER / "choice" / "trine" / "share" / "rate.py"))["check"]()
    assert result == {F(1, 4): (1, F(1, 4)), F(1, 10): (F(17, 20), F(11, 20))}


def test_correlated_donors_and_half_interval():
    rates = run_path(str(PEER.parent / "half_step" / "read.py"))["check"]()
    assert rates == (F(7, 16), F(1, 16), F(1, 4), F(1, 4))


def test_three_receipt_quarter_turn():
    quarter = PEER / "choice" / "trine" / "quarter"
    assert run_path(str(quarter / "check.py"))["check"]() == (1, F(5, 8), 1)


def test_public_record_on_balanced_preparations():
    gate = PEER / "choice" / "trine" / "quarter" / "completed"
    assert run_path(str(gate / "public_record.py"))["check"]() == (64, 56, 64, 56, 48) * 2


def test_quiet_gate_and_outlet_jobs():
    quarter = PEER / "choice" / "trine" / "quarter"
    peak, rates = run_path(str(quarter / "completed" / "read.py"))["check"]()
    assert peak == F(33, 40)
    assert tuple(rates) == (1, F(3, 4), 1, F(5, 8), F(3, 4))
    assert run_path(str(quarter / "work" / "read.py"))["check"]() == (3072, 96)


def test_two_returns_after_release():
    rows = run_path(str(PEER / "two_returns" / "read.py"))["check"]()
    assert len(rows) == 6
    for (p, arm), (bills, counts, reports, _) in rows.items():
        assert bills == ((56, 64, 80) if p == 662994 else (56, 63, 81))
        assert counts.index(24) == {"F": 0, "free": 1, "Y": 2}[arm]
        assert [n.total() for _, n in reports] == [8, 16]


def test_fixed_delay_on_seventeen_preparations():
    folder = PEER / "two_returns" / "pause"
    reader = run_path(str(folder / "levels.py"))
    missed = reader["check"]()
    price = reader["lag_price"]
    assert price(5, 8) == 36
    assert (price(17, 32), price(17, 33), price(21, 40)) == (132, 136, 164)
    assert missed == {662994: 36, 1728332: 36}


def test_one_flight_per_grant():
    folder = PEER / "two_returns" / "pause"
    counts = run_path(str(folder / "flight.py"))["check"]()
    assert counts == {
        662994: ((944, 944, 976, 816, 816, 816), 341983),
        1728332: ((944, 944, 976, 816, 816, 816), 322992),
    }


def test_fixed_delay_on_operation_grids():
    folder = PEER / "two_returns" / "pause"
    counts = run_path(str(folder / "grid.py"))["check"]()
    assert counts == {
        662994: ((1088, 1224, 1224), 341983),
        1728332: ((1088, 1224, 1224), 322992),
    }


def test_relative_phase_and_two_clock_readings():
    folder = PEER / "two_returns"
    out, three, four, limits = run_path(str(folder / "pause" / "read.py"))["check"]()
    assert out == {p: [16, 24, 16, 16] * 2 for p in (662994, 1728332)}
    assert three == (F(259, 200), F(23, 16))
    assert four == (F(89, 50), F(31, 16))
    assert limits == (2, F(9, 4))
    readings = run_path(str(folder / "reflection" / "read.py"))["check"]()
    assert readings == {
        (p, k): (F(-1, 64), F(late, 289))
        for p in (662994, 1728332)
        for k, late in (("free", -49), ("F", -15), ("Y", -36))
    }


def test_four_turns_after_writing():
    path = PEER / "choice" / "trine" / "quarter" / "turns" / "read.py"
    total, scores = run_path(str(path))["check"]()
    assert total == 2232
    assert scores == (F(5, 8), 1, F(1, 4), F(5, 8), F(5, 8))


def test_clock_prices_and_flight_ambiguity():
    check = run_path(str(PEER / "two_returns" / "clock_budget.py"))["check"]
    assert check() == ((1056, 144, 115971), (3328, 0, 311063), F(5, 2), F(8, 3))


def test_turn_cost_and_two_door_comparison():
    turn = PEER / "choice" / "trine" / "quarter" / "turns" / "clock" / "read.py"
    assert run_path(str(turn))["check"]() == (F(1, 8), F(3, 8))
    # Includes the separate job-bill and delayed-probe checks.
    reader = PEER / "two_returns" / "orbit" / "read.py"
    assert run_path(str(reader))["check"]() == ((2, 5152, 16), (3, 5152, 16))
    bounds = run_path(str(reader.with_name("intervals.py")))["check"]()
    assert bounds == (F(24, 5), F(36, 5))


def test_seven_price_changes_identify_both_return_phases():
    module = PEER / "two_returns" / "pause" / "work.py"
    changes = run_path(str(module))["check"]()
    assert len(changes) == 8
    assert [changes[662994, k] for k in range(4)] == [2, 1, 1, 1]
    assert [changes[1728332, k] for k in range(4)] == [1, 2, 1, 1]
