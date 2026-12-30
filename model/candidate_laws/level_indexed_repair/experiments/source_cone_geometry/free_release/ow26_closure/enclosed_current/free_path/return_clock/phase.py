"""Recover the direct count from three equal-length divider exposures."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "divider.py"))
KEY = LAB["KEY"]
load = LAB["load"]


def read(word):
    return LAB["count_at_two"](word[:word.index(4)+1])


def local_dates(word, period, duration):
    """Place every entry at 2 in strict order, with launch as the local zero."""
    n = read(word)
    lo = max(0, duration-n*period)
    hi = min(period, duration-(n-1)*period)
    if lo >= hi:
        raise ValueError("No compatible clock phase")
    launch = word.index(0)
    first = (lo+hi)/2
    tick = first-launch*period
    dates = []
    for op in word:
        if op == 3:
            dates.append(tick)
            tick += period
        elif op == 0:
            dates.append(0)
        elif op == 4:
            dates.append(duration)
        else:
            assert op == 1
            dates.append((duration+tick)/2)
    assert all(a < b for a, b in zip(dates, dates[1:]))
    return dates


def calibration(raw, ratio):
    """Assume repeatable duration per source and uniform periods, free phases."""
    if ratio <= 0:
        raise ValueError("Periods must be positive")
    bounds = {}
    for source in (3, 7):
        trials = [(bytes.fromhex(row["2"]), Q(1) if m == "1" else ratio)
                  for name, row in raw.items()
                  for s, m, trigger, _ in [name.split("/")]
                  if int(s) == source and trigger != "0"]
        assert len(trials) == 21
        low = max(max(0, read(word)-1)*p for word, p in trials)
        high = min((read(word)+1)*p for word, p in trials)
        if low >= high:
            raise ValueError("Incompatible clock periods")
        for word, p in trials:
            local_dates(word, p, (low+high)/2)
        bounds[source] = low, high
    return bounds


def check():
    tickets = LAB["LAB"]["LAB"]["P"]["tickets"]
    raw = load(HERE / "phase.json.gz")
    roster = {int(u): w for u, w in load(HERE.parent / "training.json.gz")[KEY]["roster"].items()}
    sink = load(HERE.parent.parent / "books.json.gz")[KEY]["sink"]
    trials = load(HERE.parent / "held.json.gz")[KEY]
    assert len(raw) == 48
    panel = Counter()
    for source in (3, 7):
        baseline = trials[f"{source}/96/2"]
        assert baseline["2"] == "000401"
        for motor in (1, 4, 6):
            quiet = raw[f"{source}/{motor}/0/0"]
            assert tickets(quiet, roster, sink)[1][motor] == 270
            total = 90 if motor == 1 else 30
            assert quiet["2"] == "03"*total
            if motor != 1:
                word = bytes.fromhex(quiet["1"])
                channel = roster[1][1].index(motor)+3
                assert len(word) == 180 and word[::2] == bytes([channel])*90
                assert all(op < 3 for op in word[1::2])
                assert word[1::2] == word[1:6:2]*30
            for trigger in (2, 7, 13):
                readings = []
                for phase in range(1 if motor == 1 else 3):
                    pages = raw[f"{source}/{motor}/{trigger}/{phase}"]
                    tape = bytes.fromhex(pages["2"])
                    assert tape[:trigger+1] == bytes([3])*trigger + bytes([0])
                    readings.append(read(tape))
                    tickets(pages, roster, sink)
                    assert set(pages) == set(quiet) | set(baseline)
                    assert set(quiet) & set(baseline) == {"2"}
                    for h, book in pages.items():
                        if h != "2":
                            assert book == (quiet[h] if h in quiet else baseline[h])
                    assert tape.count(3) == total
                    assert tape.replace(bytes([3]), b"").hex() == baseline["2"]
                # Total first, then compare phase by phase with the direct clock.
                direct = read(bytes.fromhex(raw[f"{source}/1/{trigger}/0"]["2"]))
                assert sum(readings) == direct == (43 if source == 3 else 1)
                if motor != 1:
                    assert readings == [(direct+j)//3 for j in range(3)]
                    panel[tuple(readings)] += 1
    print("Three slow counts per direct comparison", panel)
    assert panel == {(14, 14, 15): 6, (0, 0, 1): 6}
    assert calibration(raw, Q(3)) == {3: (42, 44), 7: (0, 2)}
    for ratio in (Q(29, 10), Q(31, 10)):
        calibration(raw, ratio)
    return panel


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    check()
