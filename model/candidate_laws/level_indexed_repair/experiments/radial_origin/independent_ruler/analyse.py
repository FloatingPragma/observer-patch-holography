"""Forecast from each reader's first three work measurements and independent phase ruler."""

import argparse
from base64 import b64decode
from fractions import Fraction as F
from functools import cache
import json
from pathlib import Path
import sys
import zlib

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "openwave/chamber"))
from read import ERR, GAIN, decode  # noqa: E402

ERROR = F(2334, 1000000)
GRID = 10**9


def sine_bounds(t):
    t2 = t * t
    upper = t * (
        1 + t2 * (-F(1, 6) + t2 * (F(1, 120) + t2 * (-F(1, 5040) + t2 / 362880)))
    )
    return upper - t**11 / 39916800, upper


@cache
def angle(code):
    # One ADC count covers rounding and numerical evaluation of the quadrature.
    def root(target, side):
        lo, hi = 0, GRID
        assert 0 < target < sine_bounds(F(1))[0]
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if sine_bounds(F(mid, GRID))[side] < target:
                lo = mid
            else:
                hi = mid
        return F(lo if side == 1 else hi, GRID)

    return root(F(code - 1, GAIN), 1), root(F(code + 1, GAIN), 0)


def consecutive_ratio(p, d, x, y):
    """Positive work on [x,y] divided by that on [0,x]."""
    if p == 1:
        return (y - x) * d / (x * (d + y))
    assert p == 2
    return (y - x) * d**2 * (2 * d + x + y) / (x * (d + y) ** 2 * (2 * d + x))


def invert(p, q, x, y):
    assert 0 < q < (y - x) / x
    lo, hi = F(0), x
    while consecutive_ratio(p, hi, x, y) < q:
        hi *= 2
    for _ in range(42):
        mid = (lo + hi) / 2
        if consecutive_ratio(p, mid, x, y) < q:
            lo = mid
        else:
            hi = mid
    return lo, hi


def forecast(p, coordinates, energies):
    (al, ah), (bl, bh), (cl, ch) = coordinates
    first, second, third = energies
    w, v = second - first, third - second
    e = 2 * ERROR
    assert 0 < e < min(w, v) and ah < bl and bh < cl
    dl = invert(p, (v - e) / (w + e), al, bh)[0]
    dh = invert(p, (v + e) / (w - e), ah, bl)[1]
    low = (v - e) * consecutive_ratio(p, dl + al, bh - al, cl - al)
    high = (v + e) * consecutive_ratio(p, dh + ah, bl - ah, ch - ah)
    # Exhibit one common set of parameters. Fixed before decoding the last pair.
    a, b, c = [(low + high) / 2 for low, high in coordinates]
    d = sum(invert(p, v / w, a, b)) / 2
    strength = w / (1 / d**p - 1 / (d + a) ** p)
    offset = first + strength / d**p
    fitted = [offset - strength / (d + x) ** p for x in (0, a, b, c)]
    assert max(abs(a - b) for a, b in zip(fitted[:3], energies)) < ERROR
    assert low <= fitted[-1] - third <= high
    return (low, high), fitted[-1], (d, strength, offset)


def read(book):
    words = decode(book)
    data = zlib.decompress(b64decode(book["compactBook"]))
    size = book["frameEntries"]
    start = book["gateEnd"] + 2 * size
    end_entries = [start + (i + 1) * 24 * size for i in range(len(words))]
    assert end_entries == book["wordCompleteEntries"]
    base = sum(b >= 3 for b in data[:start])
    times = []
    for end in end_entries:
        base += sum(b >= 3 for b in data[start:end])
        times.append(base)
        start = end
    assert times == book["wordCompleteCredits"]
    return words, times


def energy(pair):
    full, half = pair
    return F(8192 * (8 * half - full), 3 * GAIN)


def registrations(steps, gaps):
    """Find every common starting position and ordered triple, in integer nanoradians."""
    prefixes = [[0], [0]]
    for bounds in steps:
        for prefix, v in zip(prefixes, bounds):
            assert (v * GRID).denominator == 1
            prefix.append(prefix[-1] + int(v * GRID))
    lower, upper = prefixes
    placements = []
    for start in range(len(steps)):
        paths = [([start], 0, 0)]
        for gap in gaps:
            low, high = [int(v * GRID) for v in gap]
            next_paths = []
            for positions, last_lo, last_hi in paths:
                previous = positions[-1]
                for k in range(previous + 1, len(lower)):
                    reachable_lo = last_lo + lower[k] - lower[previous]
                    if reachable_lo > high:
                        break
                    reachable_hi = last_hi + upper[k] - upper[previous]
                    if reachable_hi >= low:
                        next_paths.append(
                            (
                                positions + [k],
                                max(low, reachable_lo),
                                min(high, reachable_hi),
                            )
                        )
            paths = next_paths
        placements.extend(positions for positions, _, _ in paths)
    return placements


def observer(book, calibration):
    steps, _ = read(calibration)
    assert len(steps) == 160
    intervals = [angle(word) for word in steps]
    total = sum(upper for _, upper in intervals)
    assert total < 1
    uniform = max(low for low, _ in intervals) <= min(high for _, high in intervals)
    words, dates = read(book)
    assert len(words) == 11
    gaps = [angle(code) for code in words[:3]]
    assert gaps[-1][1] < total
    energies = [energy(words[i : i + 2]) for i in (3, 5, 7)]
    phase_predictions = [forecast(p, gaps, energies) for p in (1, 2)]
    placements = registrations(intervals, gaps)
    spacings = {tuple(i - row[0] for i in row[1:]) for row in placements}
    assert len(spacings) == 1
    (offsets,) = spacings
    counts = [(F(k), F(k)) for k in offsets]
    forecasts = [forecast(p, counts, energies) for p in (1, 2)]
    held = energy(words[9:]) - energies[-1]
    reserved = (held - 2 * ERROR, held + 2 * ERROR)
    results = []
    for bounds, witness, parameters in phase_predictions + forecasts:
        distance = abs(witness - energies[-1] - held)
        overlap = max(bounds[0], reserved[0]) <= min(bounds[1], reserved[1])
        assert overlap == (distance <= ERROR)
        results.append(
            dict(
                work=list(map(float, bounds)),
                fits=overlap,
                parameters=list(map(float, parameters)),
                fourth_energy_error=float(distance),
            )
        )
    return dict(
        gaps=[list(map(float, gap)) for gap in gaps],
        uniform=uniform,
        step_codes=[min(steps), max(steps)],
        window_upper=float(total),
        fits=results[:2],
        registered_fits=results[2:],
        offsets=list(offsets),
        start_count=len(placements),
        reserved=list(map(float, reserved)),
        codes=words,
    ), dates


def run():
    assert float(ERROR) >= ERR
    recordings = json.loads((HERE / "books.json").read_bytes())
    reports = []
    for arm in recordings["arms"]:
        calibration = recordings["calibrations"][arm["calibration"]]
        assert calibration["level"] == arm["level"]
        views = {
            who: observer(arm["books"][who], calibration["books"][who])
            for who in ("Ada", "Bea")
        }
        report = views["Ada"][0]
        assert report == views["Bea"][0]
        reports.append(
            dict(
                label=arm["label"],
                level=arm["level"],
                **report,
                credits={who: value[1] for who, value in views.items()},
            )
        )
    for level in (4, 202):
        panel = {r["label"]: r for r in reports if r["level"] == level}
        assert len(panel) == 4
        assert panel["original"]["codes"][3:] == panel["steeper"]["codes"][3:]
        assert panel["original"]["codes"] == panel["warped"]["codes"]
        for label, r in panel.items():
            assert r["uniform"] == (label != "warped")
            assert [fit["fits"] for fit in r["fits"]] == [
                label != "steeper",
                label == "steeper",
            ]
            assert [f["fits"] for f in r["registered_fits"]] == [
                label in ("original", "shifted"),
                label in ("steeper", "warped"),
            ]
    assert len(reports) == 8
    return reports


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    result = run()
    dest = HERE / "readings.json"
    if args.write:
        dest.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(dest.read_bytes())
    for r in result:
        print(
            r["level"],
            r["label"],
            r["uniform"],
            r["reserved"],
            [f["work"] for f in r["fits"]],
        )
