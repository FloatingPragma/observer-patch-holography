"""Bound relative motion and test a stationary clock account of both peer-stamp tapes."""

from bisect import bisect_left
from fractions import Fraction as F
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
radar = run_path(str(HERE / "read.py"))


def bounds(source, target):
    """Missing positive stamps leave one side of that target event unrestricted."""
    return [
        (low or None, bisect_left(source, j) + 1 if j <= source[-1] else None)
        for j, low in enumerate(target, 1)
    ]


def extremal_rates(windows, margin=F(0)):
    """Each pair bounds a mean coordinate advance, including one-sided windows."""
    den = margin.denominator
    twice = 2 * margin.numerator
    largest = smallest = None
    for i, (low, high) in enumerate(windows):
        for j in range(i + 1, len(windows)):
            later_low, later_high = windows[j]
            n = (j - i) * den
            if high is not None and later_low is not None:
                num = (later_low - high) * den + twice
                if largest is None or num * largest[1] > largest[0] * n:
                    largest = num, n, (i + 1, j + 1)
            if low is not None and later_high is not None:
                num = (later_high - low) * den - twice
                if smallest is None or num * smallest[1] < smallest[0] * n:
                    smallest = num, n, (i + 1, j + 1)
    max_num, max_den, fast = largest
    min_num, min_den, slow = smallest
    return F(max_num, max_den), fast, F(min_num, min_den), slow


def dating(windows, low_rate, high_rate, margin):
    """Construct dates inside all windows, with successive advances in [low,high]."""
    assert 0 < low_rate <= high_rate
    dates = [None if low is None else low + margin for low, _ in windows]
    for j in range(1, len(dates)):
        if dates[j - 1] is not None:
            need = dates[j - 1] + low_rate
            dates[j] = need if dates[j] is None else max(dates[j], need)
    for j in reversed(range(len(dates) - 1)):
        need = dates[j + 1] - high_rate
        dates[j] = need if dates[j] is None else max(dates[j], need)
    for t, (low, high) in zip(dates, windows, strict=True):
        assert low is None or low + margin <= t
        assert high is None or t <= high - margin
    assert all(low_rate <= b - a <= high_rate for a, b in zip(dates, dates[1:]))
    return dates


def check(path, row):
    on, off = (row["shots"][arm] for arm in ("marked", "erased"))
    source, target = [
        radar["receipts"](on["endpoints"][who], off["endpoints"][who],
                          row["bit"], on["clearance"])[1]
        for who in ("S", "T")
    ]
    windows = bounds(source, target)
    assert windows == bounds(off["endpoints"]["S"]["peer"], off["endpoints"]["T"]["peer"])
    high, fast, low, slow = extremal_rates(windows)
    assert (len(source), len(target), high, fast, low, slow) == {
        "far": (792, 118, F(138, 11), (106, 117), F(637, 60), (46, 106)),
        "near": (1741, 1741, F(2), (1734, 1735), F(1, 2), (1735, 1737)),
    }[path]
    if path == "far":
        assert windows[116] == (781, None)
    # This saturates the optimal non-strict scalar bounds on all paid stamp dates.
    dates = dating(windows, low, high, F(0))
    rates = [b - a for a, b in zip(dates, dates[1:])]
    assert (min(rates), max(rates)) == (low, high)

    # Positive separation control. One S receipt period sets the time unit and
    # c=1. Give each stamp margin 1/4 and fix each station at distance 1/8.
    margin = F(1, 4)
    separation = margin / 2
    longest, _, shortest, _ = extremal_rates(windows, margin)
    dates = dating(windows, shortest, longest, margin)
    durations = [b - a for a, b in zip(dates, dates[1:])]
    assert (min(durations), max(durations)) == (shortest, longest)
    for t, known_s in zip(dates, target, strict=True):
        assert not known_s or known_s + separation < t
    for i, known_t in enumerate(source, 1):
        assert not known_t or dates[known_t - 1] + separation < i
    # A newly reported stamp can be sent after its creation and delivered on
    # the observed receipt. Repeated stamps retain the previously known value.
    R = high / low
    print(f"{path}: {len(source)} S and {len(target)} T receipts; rate spread >= {R}; "
          f"peak speed/c >= {sqrt(1 - R**-2):.6f} with stable proper clocks.")
    print(f"Stationary control: separation {separation}, T periods {shortest} to {longest}.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for path, row in radar["load"](HERE / "books.json.gz")["rows"].items():
        check(path, row)
