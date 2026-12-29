"""Certify the observable rank of the source difference without a spatial coupling ansatz."""

from fractions import Fraction as F
import gzip
from itertools import combinations
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
DECODE = run_path(str(LAW / "openwave/chamber/read.py"))["decode"]
WORK = run_path(str(LAW / "experiments/energy_closure/check.py"))
SITES = (2, 4, 8, 16, 32, 64, 128)
PAIRS = list(combinations(range(len(SITES)), 2))
ERR = WORK["ENERGY_ERROR"]
G = 2**23 - 1


def measures(arm):
    lists = []
    for who in ("Ada", "Bea"):
        b = arm["books"][who]
        timeline = WORK["clock"](b)
        codes = DECODE(b)
        assert len(codes) == len(timeline["sample"]) == len(timeline["read"]) == 182
        assert max(timeline["sample"]) < min(timeline["read"])
        lists.append(
            [
                F((8 * half - full) * 8192, 3 * G)
                for full, half in zip(*[iter(codes)] * 2, strict=True)
            ]
        )
    assert lists[0] == lists[1]
    return lists[0]


def compression(arm, blank):
    delta = [x - y for x, y in zip(arm, blank, strict=True)]
    n = len(SITES)
    components = {}
    for (i, j), (plus, minus, quarter, back) in zip(
        PAIRS, zip(*[iter(delta[n:])] * 4, strict=True), strict=True
    ):
        # Each source-on/off diagonal or measured component has error <= 2*ERR.
        # The common diagonal sum is checked in both relative-phase channels.
        assert abs((plus + minus) - (delta[i] + delta[j])) <= 8 * ERR
        assert abs((quarter + back) - (delta[i] + delta[j])) <= 8 * ERR
        components[i, j] = (F(plus - minus, 2), F(back - quarter, 2))
    return delta[:n], components


def upper_hypot(x, y):
    sq = (x * x + y * y) * 10**20
    return F(isqrt(sq.numerator // sq.denominator) + 1, 10**10)


def enclosures(diag, cross):
    e = 2 * ERR
    radius = [e for _ in diag]
    for (i, j), (x, y) in cross.items():
        size = upper_hypot(abs(x) + e, abs(y) + e)
        radius[i] += size
        radius[j] += size
    return [(center - r, center + r) for center, r in zip(diag, radius, strict=True)]


def control_model(diag, cross, measured):
    # Explicit rational rank-one rival. Its amplitudes are set from the
    # seven local prices in the control mounting's commissioned profile.
    amp = []
    e = 2 * ERR
    for site, x in zip(SITES, diag, strict=True):
        square = F(16, site) - F(16, 4096)
        scaled = square * 10**18
        value = F(isqrt(scaled.numerator // scaled.denominator), 10**9)
        assert abs(-(value**2) - x) <= e
        amp.append(value)
    predicted = [-(v**2) for v in amp]
    for (i, j), (x, y) in cross.items():
        a, b = ((1, 0), (0, 1), (-1, 0), (0, -1))[(i - j) % 4]
        entry = -amp[i] * amp[j]
        assert abs(a * entry - x) <= e and abs(b * entry - y) <= e
        base = -(amp[i] ** 2 + amp[j] ** 2) / 2
        predicted.extend(base + step * entry for step in (a, -a, -b, b))
    residual = max(abs(y - z) for y, z in zip(measured, predicted, strict=True))
    assert residual <= e
    return residual


def audit():
    with gzip.open(HERE / "books.json.gz", "rt") as stream:
        books = json.load(stream)
    controls = {}
    for arm in ("off", "binding", "one"):
        low, high = (measures(books[lv][arm]) for lv in ("4", "202"))
        assert low == high
        controls[arm] = low
    original, crossed = compression(controls["binding"], controls["off"])
    one, one_cross = compression(controls["one"], controls["off"])
    assert all(
        abs(a - b) <= 2 * ERR
        for a, b in zip(controls["binding"][:7], controls["one"][:7], strict=True)
    )
    # The null and rank-one controls include a comparison on the identical
    # source-free box and a nonlocal source that also changes every aperture.
    null_d, null_c = compression(controls["off"], controls["off"])
    assert all(a <= 0 <= b for a, b in enclosures(null_d, null_c))
    control_error = control_model(
        one,
        one_cross,
        [x - y for x, y in zip(controls["one"], controls["off"], strict=True)],
    )
    eig = sorted(enclosures(original, crossed))
    assert all(b < 0 for _, b in eig)
    gaps = [v[0] - u[1] for u, v in zip(eig, eig[1:])]
    assert min(gaps) > 0
    contrast = max(
        max(abs(one_cross[k][i] - x) for i, x in enumerate(crossed[k])) for k in crossed
    )
    # Common blank cancels when comparing the two source arms directly.
    assert contrast > 2 * ERR
    return {
        "bands": eig,
        "min_gap": min(gaps),
        "control_error": control_error,
        "contrast": contrast,
        "error": ERR,
        "local_max_difference": max(
            abs(a - b) for a, b in zip(original, one, strict=True)
        ),
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    r = audit()
    print(
        "7 negative separated eigenvalue intervals; rank >=6 for every choice of common zero."
    )
    for lo, hi in r["bands"]:
        print(float(lo), float(hi))
    for k in ("min_gap", "contrast", "error", "local_max_difference"):
        print(k, float(r[k]))
