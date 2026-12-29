"""Verify the independent return test and the causal reading of marked paths."""

from pathlib import Path
import runpy

HERE = Path(__file__).parent / "experiments/collective_current/flight_clocks/contact_clocks/widths/echo"


def test_first_ticket_detector():
    evidence = runpy.run_path(str(HERE / "read.py"))
    assert evidence["audit"]() == {
        "echo": 324, "reference": 108, "coincidence": 324, "ordered": 180, "three": 60,
    }


def test_three_active_phases_and_alias():
    evidence = runpy.run_path(str(HERE / "read.py"))
    pulse = runpy.run_path(str(HERE / "pulse.py"))
    clock = pulse["clock"]
    for name in evidence["DIGESTS"]:
        for case, books, _ in evidence["records"](name):
            h, k, r, paired, *_ = case
            if paired:
                continue
            group = clock["subset"](books, clock["ZONES"][h])
            duration = k if name == "echo" else r
            actual, _ = pulse["read"](group, h, 1)
            assert actual[:2] == [(1, 0), (1, duration)]
            binary, _ = pulse["read"](group, h, 1, modulus=2)
            assert binary[1] == (1, 1 if duration == 3 else duration)


def test_return_predictions():
    pulse = runpy.run_path(str(HERE / "pulse.py"))
    assert pulse["score"]() == ({2: 10562, 1: 10}, {0: 21108, 1: 26})


def test_steps_in_series():
    series = runpy.run_path(str(HERE / "series.py"))
    assert series["audit"]() == {"ordered": 183, "tie": 33, "muted": 243}
    fit = series["solve"](1, (0,) * 8)
    assert fit == (0,) + ((0, 1, 2),) * 4
