"""Bound folded optical weights from signed observer books with integer filter arithmetic."""

from base64 import b64decode
from fractions import Fraction as F
from functools import lru_cache
from runpy import run_path
from hashlib import sha256
from math import ceil, comb, floor, isqrt
from pathlib import Path
import json
import zlib

import numpy as np

HERE = Path(__file__).resolve().parent
N = 65536
GAIN = 32767
TABLE = 2**32


def books():
    pages = json.loads((HERE.parent / "signed-pages.json").read_bytes())
    runs = json.loads((HERE.parent / "concrete-spectrum.json").read_bytes())
    result = {}
    for run in runs:
        traces = []
        for observer, desc in run["views"].items():
            raw = zlib.decompress(b64decode(pages[desc["signedPageSHA256"]]))
            assert sha256(raw).hexdigest() == desc["signedPageSHA256"]
            data = np.frombuffer(raw, dtype=[("dt", "u1"), ("code", "<i2")])
            assert len(data) == 2 * N and data["dt"][0] == 0
            steps = data["dt"][1:]
            assert int(steps.sum()) == desc["last"] - desc["first"]
            if observer == "Ada":
                assert np.all(steps == 3)
            else:
                assert observer == "Bea" and set(steps) == {6, 9}
            traces.append(data["code"])
        assert len(traces) == 2 and np.array_equal(*traces)
        key = run["arm"]
        if key in result:
            assert np.array_equal(result[key], traces[0])
        result[key] = traces[0]
    assert {(r["level"], r["arm"]) for r in runs} == {
        (level, arm) for level in (4, 202) for arm in ("fillable", "alreadyFull")
    }
    return result


def red_frequency(trace):
    count = 16384
    # The independently commissioned red interval contains exactly these bins.
    bins = np.arange(828, 881)
    amplitudes = abs(np.fft.rfft(trace[:count] * np.hanning(count)))
    return F(int(bins[np.argmax(amplitudes[bins])]), count)


@lru_cache(maxsize=2)
def basis(length):
    """Integer cosine table within 2/TABLE and exact squared-window coefficients."""
    assert length >= 4 and length & (length - 1) == 0
    unit = 2**88
    lo = hi = 0  # cos(pi/2)
    for _ in range(length.bit_length() - 3):
        lo = isqrt(unit * (unit + lo) // 2)
        hi = isqrt(unit * (unit + hi) // 2) + 1
    s_lo = isqrt(unit**2 - hi**2)
    s_hi = isqrt(unit**2 - lo**2) + 1
    # The lower-corner complex step has norm <= 1. Each fixed-point
    # multiplication introduces < 2/unit of Euclidean rounding error.
    assert length * (hi - lo + s_hi - s_lo + 2) * TABLE < unit
    table = np.empty(length, dtype=np.int64)
    x, y = unit, 0
    for k in range(length):
        table[k] = x * TABLE // unit
        x, y = (lo * x - s_lo * y) // unit, (s_lo * x + lo * y) // unit

    half = length // 2
    # [x^(2K-2-t)] (1 + ... + x^(K-1))^4, by inclusion/exclusion.
    coeff = [
        comb(i + 3, 3) - (4 * comb(i - half + 3, 3) if i >= half else 0)
        for i in range(length - 2, -1, -1)
    ]
    assert coeff[0] == (2 * half**3 + half) // 3
    return table, coeff


def report(length, centre, half_width, traces):
    table, coeff = basis(length)
    low = ceil((centre - half_width) * length)
    high = floor((centre + half_width) * length)
    assert low <= high < length // 2 and (low > 0 or centre == 0)
    selected = sorted({k % length for j in range(low, high + 1) for k in (j, -j)})
    indices = np.arange(length - 1, dtype=np.int64)
    sums = np.zeros(length - 1, dtype=np.int64)
    for frequency in selected:
        sums += table[(indices * frequency) % length]
    bins = len(selected)
    assert bins * TABLE < 2**62
    coefficients = [
        a * int(b) * (1 if t == 0 else 2)
        for t, (a, b) in enumerate(zip(coeff, sums, strict=True))
    ]
    denominator = length * coeff[0] * TABLE
    # One signed code per word includes half-code rounding and the numerical
    # response allowance. The normalized ideal autocorrelation has modulus <= 1.
    error = F(sum(map(abs, coefficients)), GAIN * denominator) + F(
        4 * bins * (sum(coeff) - coeff[0]), denominator
    )
    return {
        arm: (
            F(
                sum(
                    a * b
                    for a, b in zip(
                        coefficients, trace[: length - 1].tolist(), strict=True
                    )
                ),
                GAIN * denominator,
            ),
            error,
        )
        for arm, trace in traces.items()
    }


def leakage(g):
    # On either side at most one grid point per unit distance interval.
    return 2 * (F(1, g**4) + F(1, 3 * g**3))


def scores():
    traces = books()
    red = red_frequency(traces["fillable"])
    result = []
    for n in (3, 4, 5, 6, 1, 2):
        centre = red * abs(F(1, 4) - F(1, n * n)) / (F(1, 4) - F(1, 9))
        guard = 8
        early = {
            width: report(N, centre, F(width, N), traces) for width in (8, 16, 32, 40)
        }
        late = report(2 * N, centre, F(24, N), traces)
        for arm in traces:

            def low(width):
                v, e = early[width][arm]
                return v - e - leakage(guard)

            def high(width):
                v, e = early[width][arm]
                return v + e + leakage(guard)

            window = (max(F(0), low(16)), min(F(1), high(32)))
            forecast = (
                max(F(0), low(8) - leakage(2 * guard)),
                min(F(1), high(40) + leakage(2 * guard)),
            )
            reading, err = late[arm]
            # The exact response of a normalized positive spectrum is in [0,1].
            late_interval = max(F(0), reading - err), min(F(1), reading + err)
            assert forecast[0] <= late_interval[0] <= late_interval[1] <= forecast[1]
            result.append((n, arm, centre, window, forecast, late_interval))
    return red, result


def channel_bounds(rows):
    hydrogen = run_path(str(HERE / "hydrogen.py"))
    radial = hydrogen["radial_strength"]
    source = {n: band for n, arm, _, band, _, _ in rows if arm == "fillable"}
    blank = {n: band for n, arm, _, band, _, _ in rows if arm == "alreadyFull"}
    for n in (3, 4, 5, 6):
        predicted = hydrogen["weight"](n)
        assert blank[n][1] < source[n][0] <= predicted <= source[n][1]
    red_s, red_d = (radial(3, ell) / 30 for ell in (0, 2))
    lower = (red_d - source[3][1]) / (red_d - red_s)
    ground_upper = source[1][1] / (radial(1, 0) / 30)
    upper = min(ground_upper, source[2][1] / (radial(2, 0) / 30))
    assert F(5530, 10000) < lower < F(5, 9) < upper < F(5577, 10000)
    return lower, upper, ground_upper


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    red, rows = scores()
    print("Red calibration:", red, "cycles per contact")
    for n, arm, centre, window, forecast, late in rows:
        print(
            n,
            arm,
            f"centre={float(centre):.8f}",
            *(
                f"{float(lo):.8f}..{float(hi):.8f}"
                for lo, hi in (window, forecast, late)
            ),
        )
    print(
        "Conditional s-channel bounds and ground-only upper:",
        *(float(x) for x in channel_bounds(rows)),
    )
