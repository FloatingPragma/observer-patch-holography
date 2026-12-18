"""Feedback budget, both delivered crossing lists and a detector control."""

from fractions import Fraction

from . import series_memory as mem


def test_capped_budget():
    value = mem.budget()
    assert value["qubits_per_corner"] == 54
    assert value["schedules_upper"] == 257**5
    assert value["drive_norm_sum_upper"] == 2**18 + 10 * (2**14 + 2**20)
    assert value["gates"] == 1_967_637
    assert value["payload_bits"] == 79_234_582
    assert value["binned_policy_trace_upper"] < 2.11e-39
    assert value["finite_reset_or_tail_upper"] < 1.06e-39
    assert value["analog_policy_record_tv_upper"] < 1.82e-12
    for digits in (mem.DIGITS, mem.FINE):
        count = 2 * mem.RADIUS * 2**digits + 2
        assert 2 ** (mem.bits(digits) - 1) < count <= 2 ** mem.bits(digits)


def test_delivered_active():
    row = mem.replay()
    assert row["passes"] == 195 and row["tails"] == 0
    assert row["pointers"] == 1_498_770 and row["gates"] == 1_133_953
    assert row["payload_bits"] == 59_989_634
    assert row["receive"] == [176, 180, 184, 188, 192]
    assert row["back"] == [179, 183, 187, 191, 195]
    assert row["receive_min_margin"] > 202 and row["back_min_margin"] > 15_371


def test_near_threshold_can_change():
    # Bin each rate before subtraction. Midpoints can turn a near miss into a hit.
    width = Fraction(1, 2**mem.FINE)
    assert mem.center(-width / 4) == -width / 2
    assert mem.center(mem.RADIUS) == mem.RADIUS
    assert mem.center(-mem.RADIUS - width) == -mem.RADIUS
    args = [256], [width / 4], "rx", 256
    assert mem.crossings(*args, binned=False)[0] == []
    assert mem.crossings(*args, binned=True)[0] == [1]
