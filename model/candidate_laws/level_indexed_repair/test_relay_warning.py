"""Verify both priorities of the 1486 command-one warning and threshold."""

from pathlib import Path
from runpy import run_path


def test_relay_warning():
    reader = Path(__file__).parent / "openRSI/thermal/shells/warning.py"
    run_path(str(reader))["check"]()


def test_three_observers():
    root = Path(__file__).parent / "openRSI"
    for reader in (
        "phase_marks/six_readings.py",
        "phase_marks/twelve.py",
        "phase_marks/ten.py",
        "phase_marks/eight.py",
        "thermal/shells/split.py",
        "thermal/shells/two_falls.py",
        "thermal/shells/ingress.py",
        "thermal/shells/reports.py",
        "thermal/shells/next_pair.py",
        "thermal/shells/first_period.py",
        "thermal/shells/tail_clock.py",
        "thermal/shells/single_lags.py",
        "thermal/shells/return_prices.py",
        "thermal/shells/relay_mark.py",
        "thermal/shells/launch_clock.py",
        "thermal/shells/two_gaps.py",
        "thermal/shells/first_gap.py",
        "thermal/shells/two_turns.py",
        "thermal/shells/local_past.py",
        "thermal/shells/local_probe.py",
        "thermal/shells/source_line.py",
        "thermal/shells/four_cycles.py",
        "thermal/shells/delayed_turn.py",
        "thermal/shells/outside.py",
        "thermal/shells/late_pair.py",
        "thermal/shells/interval_action.py",
        "thermal/shells/linear_wait.py",
        "thermal/shells/fourth_wait.py",
        "thermal/shells/extra_ten.py",
        "thermal/shells/ten_delays.py",
        "thermal/shells/common_window.py",
        "thermal/shells/committed.py",
        "thermal/shells/revisit.py",
        "thermal/shells/sharing.py",
        "thermal/shells/eight_dates.py",
        "thermal/shells/external.py",
        "thermal/shells/noisy_pairs.py",
        "thermal/shells/triads.py",
        "thermal/shells/trit.py",
    ):
        run_path(str(root / reader))["check"]()
