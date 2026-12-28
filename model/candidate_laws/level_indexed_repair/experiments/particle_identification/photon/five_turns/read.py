"""Read both experiments and bound the two harmonics of a five-angle response."""

import cmath
from fractions import Fraction
import gzip
import json
import math
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LAB = HERE.parents[1]
N = 5


def coeff(p, order):
    return (
        2
        / N
        * sum(y * cmath.exp(-2j * math.pi * j * order / N) for j, y in enumerate(p))
    )


def norm(n):
    c0, c1, c2 = (sum(x * n[(j + k) % N] for j, x in enumerate(n)) for k in range(3))
    a, b = c0 - c2, c1 - c2
    return a * a - a * b - b * b


def fixed_rail():
    old = LAB / "families/flags"
    original = json.loads(gzip.decompress((old / "books-202.json.gz").read_bytes()))
    paired = runpy.run_path(str(old / "read.py"))["validate"]
    b = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    chart = b["rosters"]
    source, gate, hub, receiver, timer = (
        b[k] for k in ("source", "gate", "hub", "receiver", "pilot")
    )
    assert (source, gate, hub, receiver, timer) == (0, 4 * 4**202 + 1, 11, 14, 13)
    assert b["cycle"] == [1, 2, 4, 6, 3] and b["turn"][0] == 0
    assert all(
        b["turn"][j] == b["cycle"][(i + 1) % 5] for i, j in enumerate(b["cycle"])
    )
    series = {}
    for key, row in b["cases"].items():
        label, k = key.split("/")
        flight, close = row["flight"], row["close"]
        for book in (flight, close):
            paired(book, chart)
        end = str(receiver)
        intake = sorted(x for x in chart[end] if x is not None)
        assert set(close) == {end, str(timer)}
        assert bytes.fromhex(close[end]) == bytes([3 + intake.index(timer)])
        if label == "dark":
            assert not flight
        else:
            issue = bytes.fromhex(flight[str(source)])
            assert len(issue) == 1 and chart[str(source)][issue[0]] == gate
        hit = end in flight
        if hit:
            assert flight == original["cases"]["0/0/+/blank"]
            assert bytes.fromhex(flight[end]) == bytes([3 + intake.index(hub)])
        elif label != "dark":
            assert (
                set(flight) == {str(source), str(gate)}
                and len(bytes.fromhex(flight[str(gate)])) == 1
            )
        series.setdefault(label, {})[int(k)] = int(hit)
    assert [series[label] for label in ("open", "shut", "dark")] == [
        {0: 1},
        {0: 0},
        {0: 0},
    ]
    bands = []
    for label, expected in (
        ("adjacent", [1, 0, 0, 0, 1]),
        ("separated", [1, 0, 0, 1, 0]),
    ):
        seq = [series[label][k] for k in range(5)]
        assert seq == expected and sum(seq) == 2 and norm(seq) == 1
        bands.append([abs(coeff(seq, h)) for h in (1, 2)])
    larger, smaller = (1 + math.sqrt(5)) / 5, (math.sqrt(5) - 1) / 5
    for val, ref in zip(
        bands[0] + bands[1], [larger, smaller, smaller, larger], strict=True
    ):
        assert math.isclose(val, ref, abs_tol=1e-14)
    return bands


def main():
    primary = runpy.run_path(str(LAB / "matter/spin/turn_aperture/read.py"))["run"]()
    assert (primary["detector"], primary["sciencePayer"], primary["clockPayer"]) == (
        2181,
        1826,
        2182,
    )
    counts = [primary["calibration"][0], *primary["heldHitsOfSix"]]
    raw = [Fraction(c, 6) for c in counts]
    assert sum(raw) / 5 == Fraction(3, 5) and [3 * x for x in raw] == [3, 2, 1, 1, 2]
    assert norm([3, 2, 1, 1, 2]) == 1
    amplitudes = [coeff(raw, k) for k in (1, 2)]
    errors = []
    for h in (1, 2):
        a = amplitudes[h - 1]
        assert abs(a.imag) < 1e-14 and math.isclose(
            a.real, (3 + (-1) ** (h + 1) * math.sqrt(5)) / 15
        )
        other = 3 - h
        vals = [math.cos(2 * math.pi * j * other / 5) for j in range(5)]
        normrow = 2 * sum(map(abs, vals)) / 5
        assert math.isclose(normrow, 2 * (1 + math.sqrt(5)) / 5)
        eps = amplitudes[other - 1].real / normrow
        corrected = [
            y - eps * math.copysign(1, x) for y, x in zip(raw, vals, strict=True)
        ]
        assert abs(coeff(corrected, other)) < 1e-12
        mu, amp = sum(corrected) / 5, abs(coeff(corrected, h))
        assert 0 <= mu - amp <= mu + amp <= 1
        assert math.isclose(
            max(abs(c - y) for c, y in zip(corrected, raw, strict=True)), eps
        )
        errors.append(eps)
    bands = fixed_rail()
    first, second = (abs(c) for c in amplitudes)
    lo, hi = 2 * first, 1 - 2 * second
    assert math.isclose(hi - lo, 1 / 5)
    for share in (lo, (lo + hi) / 2, hi):
        strengths = (first / share, second / (1 - share))
        assert max(strengths) <= 0.5 + 1e-14
        for j, target in enumerate(raw):
            theta = 2 * math.pi * j / 5
            spin = 1 - strengths[0] * (1 - math.cos(theta))
            helicity = 1 - strengths[1] * (1 - math.cos(2 * theta))
            assert math.isclose(share * spin + (1 - share) * helicity, target)
    for pair in bands:
        assert math.isclose(sum(pair), 2 / math.sqrt(5)) and sum(pair) > 0.5
    print("Level 3 two-class-only spin fractions:", round(lo,9), "to", round(hi,9))
    print(
        "Level 3 rates",
        counts,
        "/ 6; amplitudes",
        *[round(abs(z), 9) for z in amplitudes]
    )
    print(
        "Sharp uniform errors for a pure first/second harmonic:",
        *[round(e, 9) for e in errors]
    )
    print(
        "Level 202 adjacent/separated shutter amplitudes:",
        [[round(x, 9) for x in pair] for pair in bands],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
