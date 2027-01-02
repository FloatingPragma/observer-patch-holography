"""Replay local reports, duration tests and complete Bell records."""

from pathlib import Path
from runpy import run_path
import sys

import pytest

HERE = Path(__file__).resolve().parent
CLOCKS = HERE / "openwave/anchor_test/full_opening/exits/rhythm/clocks"


@pytest.mark.parametrize(
    "path",
    (
        CLOCKS / "switched/three.py",
        CLOCKS / "switched/crossing.py",
        CLOCKS / "switched/one_bit.py",
        CLOCKS / "rays/read.py",
        CLOCKS / "rays/transfer.py",
        CLOCKS / "rays/long.py",
        CLOCKS / "rays/old_flow.py",
        CLOCKS / "rays/optics.py",
        CLOCKS / "rays/join.py",
        HERE / "openRSI/thermal/shells/triad_cycles.py",
        HERE / "openRSI/thermal/shells/nested_gaps.py",
        HERE / "openRSI/thermal/shells/one_vote.py",
        HERE / "openRSI/thermal/shells/common_rates.py",
        HERE / "openRSI/thermal/shells/relative_gain.py",
        HERE / "openRSI/thermal/shells/priority_tie.py",
        HERE / "openRSI/thermal/shells/sector_races.py",
        HERE / "openRSI/thermal/shells/reciprocal_sectors.py",
        HERE / "openRSI/thermal/shells/five_rings.py",
        HERE / "openRSI/thermal/shells/second_dial.py",
        HERE / "openRSI/thermal/shells/one_more.py",
        HERE / "openRSI/thermal/shells/payer_transfer.py",
        HERE / "openRSI/thermal/shells/twelve.py",
        HERE / "openRSI/thermal/shells/two_pilots.py",
        HERE / "openRSI/thermal/shells/listener.py",
        HERE / "openRSI/thermal/shells/two_postings.py",
        HERE / "openRSI/thermal/shells/phase_guard.py",
        HERE / "openRSI/thermal/shells/issue_gaps.py",
        HERE / "openRSI/thermal/shells/bounded_scan.py",
        HERE / "openRSI/thermal/shells/order_search.py",
        HERE / "openRSI/thermal/shells/two_orders.py",
        HERE / "openRSI/thermal/shells/fixed_suppliers.py",
        HERE / "openRSI/thermal/shells/supplier_dates.py",
        HERE / "openRSI/thermal/shells/supplier_transfer.py",
        HERE / "openRSI/thermal/shells/side_echo.py",
        HERE / "openRSI/thermal/shells/second_pilot.py",
        HERE / "openRSI/thermal/shells/three_stations.py",
        HERE / "openRSI/thermal/shells/equal_stops.py",
        HERE / "openRSI/thermal/shells/sector_pairs.py",
        HERE / "openRSI/thermal/shells/price_limit.py",
        HERE / "openRSI/thermal/shells/split_scan.py",
        HERE / "openRSI/thermal/shells/first_response.py",
        HERE / "openRSI/thermal/shells/digits.py",
        HERE / "openRSI/thermal/shells/repeat_legs.py",
        HERE / "openRSI/thermal/shells/trace_clock.py",
        HERE / "openRSI/thermal/shells/relay_pair.py",
        HERE / "openRSI/thermal/shells/paid_return.py",
        HERE / "openRSI/thermal/shells/missed_turns.py",
        HERE / "openRSI/thermal/shells/reissue_times.py",
        HERE / "openRSI/thermal/shells/credit_balls.py",
        HERE / "openRSI/thermal/shells/laps.py",
        HERE / "openRSI/community/feedback/insertion.py",
        HERE / "openRSI/community/feedback/prior.py",
        HERE / "openRSI/community/feedback/quadratic.py",
        HERE / "openRSI/community/feedback/pending.py",
        HERE / "openRSI/community/feedback/three_test.py",
        HERE / "openRSI/community/three_rates/three_lower.py",
        HERE / "openRSI/community/three_rates/three_paths.py",
        HERE / "openRSI/community/three_rates/compressed.py",
        HERE / "openRSI/community/three_rates/corners.py",
        HERE / "openRSI/community/three_rates/any_indices.py",
        HERE / "openRSI/community/three_rates/deletion.py",
        HERE / "openRSI/community/three_rates/flag_laws.py",
        HERE / "openRSI/community/three_rates/switches.py",
        HERE / "openRSI/community/three_rates/paired_score.py",
        HERE / "openRSI/community/three_rates/word_parity.py",
        HERE / "openRSI/community/three_rates/order_cases.py",
        HERE / "openRSI/community/three_rates/unequal_flags.py",
        HERE / "openRSI/clock/worst_input.py",
        HERE / "openRSI/community/feedback/three_menus.py",
        HERE / "openRSI/community/feedback/second_test.py",
        HERE / "openRSI/community/feedback/cylinders.py",
    ),
)
def test_local_reports_and_measurements(path, monkeypatch):
    monkeypatch.setattr(sys, "argv", [str(path)])
    run_path(str(path), run_name="__main__")
