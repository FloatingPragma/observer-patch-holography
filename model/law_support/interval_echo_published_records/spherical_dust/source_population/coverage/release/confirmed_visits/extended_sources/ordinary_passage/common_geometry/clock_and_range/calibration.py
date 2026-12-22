"""Infer source odds, supported clock frequencies and exchange from simulated counts."""

import cmath
import math

ALPHA = 0.01
COMPARISONS = 2**18
GRID = 2**-40


def radius(n):
    return math.sqrt(math.log(2 * COMPARISONS / ALPHA) / (2 * n)) + 2 * GRID


def count_total(counts):
    assert counts and all(type(n) is int and n >= 0 for n in counts)
    return sum(counts)


def signed(counts):
    n = count_total(counts)
    return (counts[0] - counts[1]) / n, 2 * radius(n)


def clock_error(frames, times, n):
    error = 0
    for (z, y), t in zip(frames, times, strict=True):
        assert 0 <= z <= n and 0 <= y <= n
        hand = complex(2 * z / n - 1, 2 * y / n - 1)
        error = max(
            error,
            abs(math.remainder(cmath.phase(hand) - t, math.tau))
            + math.asin(2 * math.sqrt(2) * radius(n) / abs(hand)),
        )
    return error


def source_odds(data):
    n = data["starts"]
    odds = {}
    for arm, rows in data["publications"].items():
        original = [sum(col) for col in zip(*rows, strict=True)]
        assert len(rows) == 9 and count_total(original) == n
        exact = (
            [p / 1024 for p in (307, 205, 205, 307)] if arm == "sparse" else [0.25] * 4
        )
        assert all(
            abs(a / n - b) <= radius(n) for a, b in zip(original, exact, strict=True)
        )
        odds[arm] = []
        for tag in (0, 1):
            den = original[tag] + original[tag + 2]
            odds[arm].append((original[tag + 2] / den, radius(den)))
        for runs in data["deposition"].values():
            bank = runs[arm]
            masks = list(map(sum, zip(*bank["by_delay"], strict=True)))
            assert count_total(masks) == n
            for idx, row in enumerate(bank["source_and_reads"]):
                assert count_total(row) == masks[idx] == row[idx]
    return odds


def supported_clock(data, curves, k, q, odds, timing):
    """Unwrap both measured quadratures, including all outcomes on every start."""
    n = data["starts"]
    times = data["times"]
    previous = None
    angle = 0.0
    max_step = 0.0
    max_residual = 0.0
    for j, t in enumerate(times):
        blank, write = [], []
        for axis in (0, 1):
            for channel, readings in (("blank", blank), ("write", write)):
                pair = curves[channel][j][axis]
                assert sum(map(count_total, pair)) == n and sum(pair[1]) == 0
                readings.append(signed(pair[0])[0])
            assert abs(write[-1] - int(axis == 0)) <= 2 * radius(n)
            assert curves["write"][j][axis][0][2] == 0
            for arm in ("sparse", "dense"):
                tagged = curves[arm][j][axis]
                assert sum(map(count_total, tagged)) == n
                for tag, row in enumerate(tagged):
                    w, dw = odds[arm][tag]
                    pure = curves["blank"][j][axis][0]
                    stored = curves["write"][j][axis][0]
                    m = count_total(row)
                    for a, b, v in zip(pure, stored, row, strict=True):
                        residual = abs(v / m - ((1 - w) * a + w * b) / n)
                        max_residual = max(max_residual, residual)
                        assert residual <= radius(m) + radius(n) + dw + 4 * GRID
        hand = complex(*blank)
        angular_error = math.asin(2 * math.sqrt(2) * radius(n) / abs(hand))
        if previous is None:
            angle = cmath.phase(hand)
        else:
            step = cmath.phase(hand / previous)
            max_step = max(max_step, abs(step))
            # The blank one-edge line lies below 34 and has no cosine zero in this scan.
            assert 34 * (t - times[j - 1] + 2 * timing) + 2 * angular_error < math.pi
            angle += step
        previous = hand
    omega = angle / times[-1]
    error = (angular_error + 34 * timing) / times[-1]
    assert abs(omega - (k * q * q + 0.5)) <= error
    return dict(
        rate=omega,
        radius=error,
        largest_step=max_step,
        largest_mixed_probability_residual=max_residual,
    )


def exchange(standards, n, timing):
    p = standards["kinetic_half_crossings"] / n
    dp = radius(n)
    t = math.pi / 2
    estimate = 2 * math.asin(math.sqrt(p)) / t
    lo = 2 * math.asin(math.sqrt(p - dp)) / (t + timing)
    hi = 2 * math.asin(math.sqrt(p + dp)) / (t - timing)
    assert lo <= 1 <= hi
    return estimate, max(estimate - lo, hi - estimate)


def calibrate(raw, clocks):
    n, cn = raw["starts"], raw["clock_starts"]
    assert clocks["starts"] == n
    timing = clock_error(clocks["clock"], clocks["times"], cn)
    standard_timing = clock_error(raw["standard_clocks"], [math.pi / 2, math.pi], cn)
    odds = source_odds(raw)
    rates = {}
    for name, curves in clocks["readers"].items():
        k, q = map(int, name.split("_"))
        rates[name] = supported_clock(clocks, curves, k, q, odds, timing)
    boards = {}
    for name, board in raw["boards"].items():
        _, k = map(int, name.split("_"))
        boards[name] = {}
        for qstr, bank in board["readers"].items():
            q = int(qstr)
            g, dg = exchange(bank["standards"], n, standard_timing)
            rate = rates[f"{k}_{q}"]
            shift = rate["rate"] - g / 2
            error = rate["radius"] + dg / 2
            assert abs(shift - k * q * q) <= error
            boards[name][qstr] = dict(
                exchange=g,
                exchange_radius=dg,
                rest_per_link=shift,
                rest_per_link_radius=error,
            )
    return dict(odds=odds, supported_clocks=rates, boards=boards)
