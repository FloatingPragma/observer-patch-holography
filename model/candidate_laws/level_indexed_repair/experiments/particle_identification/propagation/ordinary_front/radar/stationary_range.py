"""Sharp stationary light-time bounds from two peer-stamp tapes and a clock tolerance."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
motion = run_path(str(HERE / "motion.py"))


def ceiling(windows, tolerance):
    """Return the greatest causal margin compatible with the target period spread."""
    if tolerance < 1:
        raise ValueError("period spread must be at least one")
    d = min(F(b - a, 2) for a, b in windows if a is not None and b is not None)
    while True:
        high, fast, low, slow = motion["extremal_rates"](windows, d)
        if low > 0 and high <= tolerance * low:
            return d, motion["dating"](windows, low, high, d)
        first_fast, last_fast = fast
        first_slow, last_slow = slow
        # These same two pairs also bound every smaller admissible separation.
        fast_span = windows[last_fast - 1][0] - windows[first_fast - 1][1]
        slow_span = windows[last_slow - 1][1] - windows[first_slow - 1][0]
        n = last_fast - first_fast
        m = last_slow - first_slow
        new = F(tolerance * n * slow_span - m * fast_span, 2 * (m + tolerance * n))
        assert new < d
        if new < 0:
            return None, None
        d = new


def check(path, row):
    on, off = (row["shots"][key] for key in ("marked", "erased"))
    source, target = [
        motion["radar"]["receipts"](on["endpoints"][key], off["endpoints"][key],
                                    row["bit"], on["clearance"])[1]
        for key in ("S", "T")
    ]
    windows = motion["bounds"](source, target)
    assert windows == motion["bounds"](off["endpoints"]["S"]["peer"],
                                       off["endpoints"]["T"]["peer"])
    tight = min(F(b - a, 2) for a, b in windows if a is not None and b is not None)
    budgets = (F(5, 4), F(3, 2), F(2)) if path == "far" else (F(5), F(6), F(10))
    print(f"{path}, arbitrary target periods: light time at most {tight} caller periods")
    assert ceiling(windows, F(1)) == (None, None)
    published = {
        "far": (F(43, 14), F(991, 86), F(701, 38)),
        "near": (F(1, 14), F(1, 8), F(1, 4)),
    }
    assert tight == {"far": 20, "near": F(1, 2)}[path]
    for tolerance, expected in zip(budgets, published[path], strict=True):
        d, dates = ceiling(windows, tolerance)
        assert d == expected
        periods = [b - a for a, b in zip(dates, dates[1:])]
        assert min(periods) > 0 and max(periods) <= tolerance * min(periods)
        assert all(t >= u + d for u, t in zip(target, dates) if u)
        assert all(i >= dates[j - 1] + d for i, j in enumerate(source, 1) if j)
        print(f"  period spread <= {tolerance}: light time <= {d} caller periods")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    # A steady-period control reaches its known unit light time.
    assert ceiling([(1, 3), (3, 5), (5, 7)], F(1)) == (1, [2, 4, 6])
    for name, row in motion["radar"]["load"](HERE / "books.json.gz")["rows"].items():
        check(name, row)
