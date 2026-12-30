"""Eliminate the common distance conversion, keeping waiting time explicit."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE.parent / "phase_window/scale.py"))
T = S["TRAIN"]
F, R, B = S["F"], S["R"], T["B"]


def check():
    # The matched four-transfer comparison bounds travel separately from
    # three local intervals. The first includes another input from 62739.
    p, q = S["bound"]()
    u, v = S["inner_loop"]()
    Klo, Khi = 2 * (p + u), 2 * (q + v)
    assert Klo > 3 and Khi < 4
    archive = S["load"](HERE.parent / "survey.json.gz")
    for rev in (0, 1):
        row = archive[f"{rev}/2/three/prompt"]
        ev = T["decode"](row, row["cuts"]["zero"])
        w = T["directions"](ev)
        T["sharp_bound"](ev, T["anchors"](ev, 1), True)
        assert w[R][49:52] == [-F, -62739, F]
        assert w[F][52:54] == [-R, B]
        assert w[B][53:55] == [-F, F]
        assert w[F][55:57] == [-B, -T["P"]]

        # Complete the four-leg bound by a single timeline for both waits.
        # All pinned phases are fractions of 32. T's checker takes eighths.
        pins = {}
        for wait in ("prompt", "period"):
            other = archive[f"{rev}/2/three/{wait}"]
            events = T["decode"](other, other["cuts"]["zero"])
            assert T["directions"](events) == w
            for e, stamp in T["anchors"](events, 1).items():
                if wait == "period" and stamp % 8 in (5, 6):
                    stamp += Q(1, 2)
                assert pins.setdefault(e, stamp) == stamp
        assert (
            pins[R, 51] == 72 + 5
            and pins[F, 52] == 72 + 6
            and pins[F, 54] == 72 + Q(13, 2)
        )
        for event, n in [((F, 53), 25), ((B, 53), 27), ((B, 54), 28), ((F, 55), 29)]:
            assert event not in pins
            pins[event] = 72 + Q(n, 4)
        assert T["C"]["precedences"](w, {F: T["P"], R: F}, pins)[1] > 0

    # Use the free paths and receipt counters, including all three pilot starts.
    ledgers = S["load"](S["SOURCE"] / "common_clock/clocks.json.gz")
    routes, times = S["L"]["clock_readings"](ledgers)
    _, closed = S["readings"]()
    assert len(closed) == 8
    ratio_floor = []
    period_ceiling = []
    for key, (ticks, (lo, hi)) in closed.items():
        m = len(routes[key]) - 2
        assert times[key] == ticks and m == 2 * ticks - 1
        # A shared travel factor g obeys g*K < 1. One clock count
        # at each end permits a difference error strictly below one tick.
        assert hi / Klo < Q(m, 3) < ticks - 1
        assert hi < (ticks - 1) * Klo
        ratio_floor.append(Q(3 * (ticks - 1), m))
        period_ceiling.append(Q(m, 3 * (ticks - 1)))
        mean = (ticks - 1 - hi / Klo) / m
        assert mean > Q(231, 1000)
        if ticks == 24:
            assert mean > Q(235, 1000) and m * mean > Q(1105, 100)
        print(key, ticks, "marks", m, "intermediate waits, mean above", float(mean))
    assert min(ratio_floor) == Q(54, 37)
    assert min(period_ceiling) == Q(47, 69)

    # Allow one guide-specific mean. Train only on the 19-tick short
    # trip. At fixed lengths each further residual is affine in g. Check
    # the entire interval at its two endpoints, with outward rounding.
    t, (x, y) = closed["2/1/1603"]
    assert t == 19
    err = Q(0)
    for g in (Q(0), 1 / Klo):
        low, high = (t - g * y) / (2 * t - 1), (t - g * x) / (2 * t - 1)
        assert low > 0
        for ticks, (lo, hi) in closed.values():
            m = 2 * ticks - 1
            err = max(err, ticks - (g * lo + m * low), g * hi + m * high - ticks)
    assert err == Q(5, 37)
    print(
        "Every allowed travel factor fits all guide totals with a distinct guide mean. Error <=",
        err,
    )
    print("Common-mean period ratio must be below", min(period_ceiling))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
