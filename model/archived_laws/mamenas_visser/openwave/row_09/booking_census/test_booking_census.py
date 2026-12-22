"""Challenge the actual observer banks, denominators, source and resolution proof."""
import copy
import gzip
import json
import math
import sys
from fractions import Fraction

import pytest

from . import census, verify


@pytest.fixture(scope="module")
def records():
    return json.loads(gzip.decompress((census.HERE / "records.json.gz").read_bytes()))


def test_retained_observer_measurements(records):
    verify.verify(records)
    totals = records["archive"]["total_by_k"]
    assert sum(totals) == 30000 and sum(totals[1:4]) == 15529
    for lab in records["labs"].values():
        for k, flight in lab["flights_by_capped_k"].items():
            for lo, hi in flight["ratio_intervals"].values():
                assert lo > 1/19
                assert hi < 1 if k != "4" else lo <= 1 <= hi


def test_portable_mode_checks_the_result_without_requiring_identical_draws(records, monkeypatch):
    from . import __main__ as acquisition

    fresh = copy.deepcopy(records)
    bank = fresh["labs"]["390091"]["source"][7]["retained_source"]["draws"]
    bank[0][2][1] += 1
    bank[1][1][2] -= 1
    monkeypatch.setattr(acquisition, "run", lambda: fresh)
    monkeypatch.setattr(sys, "argv", ["booking_census", "--check-portable"])
    acquisition.main()
    monkeypatch.setattr(sys, "argv", ["booking_census", "--check"])
    with pytest.raises(ValueError, match="Seeded replay differs"):
        acquisition.main()

    fresh["labs"]["390091"]["flights_by_capped_k"]["1"]["ratio_intervals"]["1"][0] += 1e-8
    with pytest.raises(AssertionError):
        verify.compare_portable(records, fresh)


def test_any_bank_limit():
    limit = census.sensitivity()
    assert (limit["last_excluded_bank_size"], limit["first_admitting_bank_size"]) == (256, 257)
    peak = Fraction(257, 2**257)
    assert Fraction(limit["qualifying_probability_for_orthogonal_witnesses"]) == peak
    def below(k, size):
        x = min(2, 4*k/size)
        return 0 < math.tan(verify.gap(x))/math.tan(verify.gap(2)) < 1/19
    for size in range(1, 512):
        assert below(1, size) == (size >= 257)
        if size >= 2:
            assert not below(2, size)
    assert 16 * Fraction(5, 8)**512 < peak
    assert 4 * Fraction(5, 8)**256 < 1


@pytest.mark.parametrize("k,size", [(0, 0), (-1, 8), (9, 8), (True, 8), (1, 8.)])
def test_bad_booking(k, size):
    with pytest.raises(ValueError):
        census.squared_contrast(k, size)


def test_archive_byte_custody(tmp_path):
    source = census.CENTER.read_bytes()
    copy_path = tmp_path / "center.json"
    copy_path.write_bytes(source + b" ")
    with pytest.raises(ValueError, match="archived digest"):
        census.archive_census(copy_path)


@pytest.mark.parametrize("corruption", ["missing_heavy", "promote_zero", "lose_start", "forbidden_click"])
def test_corrupted_sources(records, corruption):
    panels = copy.deepcopy(records["labs"]["390091"]["source"])
    if corruption == "missing_heavy":
        panels.pop()
    elif corruption == "promote_zero":
        panels[0]["degenerate_refusals"] = 0
    elif corruption == "lose_start":
        panels[2]["original_starts"] -= 1
    else:
        draws = panels[1]["retained_source"]["draws"][0]
        draws[1][2] -= 1
        draws[0][0] += 1
    with pytest.raises(ValueError):
        verify.source_panels(panels, 390091)


def test_duplicated_station_and_substituted_receipt(records, tmp_path):
    with pytest.raises(ValueError, match="station seed"):
        verify.source_panels(records["labs"]["390091"]["source"], 390097)
    copy_path = tmp_path / "copy.json.gz"
    changed = {**records, "labs": dict.fromkeys(records["labs"], records["labs"]["390091"])}
    copy_path.write_bytes(gzip.compress(json.dumps(changed).encode()))
    with pytest.raises(ValueError, match="archived acquisition"):
        verify.read_receipt(copy_path)


def test_correct_phase_with_half_visibility(records):
    pilot = copy.deepcopy(records["labs"]["390091"]["fixed_reference"]["windings"]["1"]["spatial"])
    values, errors = [], []
    for arm in pilot["banks"].values():
        n = sum(arm["draws"])
        original = 1 - 32 * arm["draws"][1] / n
        minus = round(n * (1 - original / 2) / 32)
        arm["draws"] = [n - minus, minus]
        values.append(1 - 32 * minus / n)
        errors.append(16 * verify.radius(n))
    pilot["q_interval_99"] = verify.phase_bounds(values, math.hypot(*errors))
    q = math.tau / 32
    assert pilot["q_interval_99"][0] < q < pilot["q_interval_99"][1]
    with pytest.raises(ValueError, match="spatial coherence"):
        verify.spatial(pilot, q)


@pytest.mark.parametrize("corruption", ["one_flip", "mislabel_loss", "missing_rail"])
def test_zero_turn_and_refusals(records, corruption):
    bank = copy.deepcopy(records["labs"]["390097"]["zero_turn"][0])
    if corruption == "one_flip":
        bank["launch_terminal_rail_counts"][0][0] -= 1
        bank["launch_terminal_rail_counts"][0][1] += 1
    elif corruption == "mislabel_loss":
        bank["terminal_stops"][0]["kind"] = "other_loss"
    else:
        bank["terminal_stops"][0]["launch_rail"] = 3
    with pytest.raises(ValueError):
        verify.current(bank, 0, math.tau/32, 1)


def test_other_reader_and_reversed_clock(records):
    panel = copy.deepcopy(records["labs"]["390097"]["fixed_reference"])
    fringe = panel["windings"]["1"]["spatial"]
    fringe["physical_comparison_edge"].reverse()
    with pytest.raises(ValueError, match="fringe port"):
        verify.spatial(fringe, math.tau/32)
    clock = panel["hand"]
    clock["elapsed_hand_angle_interval_99"].reverse()
    with pytest.raises(AssertionError):
        verify.read_hand(clock, verify.gap(2)*(3-math.sqrt(5))/2, "elapsed_hand_angle_interval_99")
