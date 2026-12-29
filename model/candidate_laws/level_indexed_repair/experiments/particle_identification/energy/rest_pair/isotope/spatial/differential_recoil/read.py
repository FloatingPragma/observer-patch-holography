"""Infer velocity from two forward position grids and compare identical measured impulses."""

from fractions import Fraction as F
import gzip
import json
from math import factorial
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
GAIN, STEP, BASE = 2**23 - 1, F(1, 2**18), 2**20
PACKETS = ("red", "higher", "level 6")
EPS = F(25, 10**14)


def check_precision():
    # Bounds for a compensated population change in the actual normalized
    # stored input, using IEEE double round-to-nearest and no overflow.
    u, radius, x = F(1, 2**53), 256, 1280 * 4 * STEP
    size = x / (1 - x)  # upper bound on exp(x)-1
    tail = x**11 / (factorial(11) * (1 - x))
    gamma = 160 * u / (1 - 160 * u)
    vector_error = gamma * size + tail
    population_error = radius * (2 * (1 + size) * vector_error + vector_error**2)
    sum_error = 32 * u * radius * (2 * size + size**2)
    assert population_error + sum_error < EPS


def velocity(row):
    displacement = [
        F(BASE * a + b, 2**48) for a, b in zip(row[4::2], row[5::2], strict=True)
    ]
    assert len(displacement) == 6 and all(0 <= b < BASE for b in row[5::2])
    results, estimates = [], []
    for dt, indices in ((STEP, (0, 1, 2, 3)), (STEP / 2, (4, 0, 5, 1))):
        weights = (48, -36, 16, -3)
        v = sum(k * displacement[i] for k, i in zip(weights, indices, strict=True)) / (
            12 * dt
        )
        # The value at time zero is the exact zero displacement. The first
        # commutator with position has operator norm at most 2*128/16=16.
        truncation = dt**4 * (2 * 1280) ** 4 * 16 / 5
        rounding = sum(map(abs, weights)) * (EPS + F(1, 2**49)) / (12 * dt)
        error = truncation + rounding
        results.append((v - error, v + error))
        estimates.append(v)
    assert abs(estimates[0] - estimates[1]) < F(2, 10**8)
    return OLD["intersect"](results)


def quotient(a, b):
    assert min(*a, *b) > 0
    return a[0] / b[1], a[1] / b[0]


def measure():
    check_precision()
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    reference = None
    for level, rows in archive.items():
        for who in ("Ada", "Bea"):
            words = {}
            for name, arm in rows.items():
                book = arm["books"][who]
                word = OLD["DECODE"](book)
                times = OLD["CLOCK"](book)
                assert (
                    len(word)
                    == len(times["sample"])
                    == len(times["read"])
                    == (3 if name.startswith("standard/") else 16)
                )
                assert max(times["sample"]) < min(times["read"])
                words[name] = word
            if reference is None:
                reference = words
            assert reference == words
    assert set(archive) == {"4", "202"}
    rows = reference
    qlist = (0, 8, -8, 16, -16)
    assert set(rows) == {
        f"{s}/{q}"
        for s in ("standard", *PACKETS, "higher staggered")
        for q in (qlist[:3] if s == "higher staggered" else qlist)
    }
    standard = {q: rows[f"standard/{q}"] for q in qlist}
    assert standard[0] == [GAIN, GAIN, 0]
    for q in (8, 16):
        norm, c, s = standard[q]
        assert norm == GAIN and standard[-q] == [GAIN, c, -s] and c > 0 and s > 0
        # Independent quadrature against the short-step branch of the
        # calibrated spatial ruler. Truncations enclose the ideal phase.
        lo, hi = OLD["cosine"](F(q, 16))
        assert F(c - 1, GAIN) <= lo <= hi <= F(c + 1, GAIN)
    velocities, odd = {}, {}
    for name in (*PACKETS, "higher staggered"):
        initial = rows[f"{name}/0"]
        for q in qlist[:3] if name == "higher staggered" else qlist:
            row = rows[f"{name}/{q}"]
            assert row[:2] == initial[:2] and row[1] > 10
            _, cx, sy = standard[q]
            x0, y0 = initial[2:4]
            assert x0 * x0 + y0 * y0 > GAIN**2 / 2
            # No mass or displacement is used to check the grating on each
            # enrolled packet. Both rotated quadratures allow word rounding.
            assert abs(GAIN * row[2] - x0 * cx + y0 * sy) < 4 * GAIN
            assert abs(GAIN * row[3] - y0 * cx - x0 * sy) < 4 * GAIN
            velocities[name, q] = velocity(row)
        for q in (8,) if name == "higher staggered" else (8, 16):
            plus, minus = velocities[name, q], velocities[name, -q]
            odd[name, q] = (plus[0] - minus[1]) / 2, (plus[1] - minus[0]) / 2
    c = standard[8][1]
    for name in PACKETS:
        training = odd[name, 8]
        held = odd[name, 16]
        prediction = 2 * F(c - 1, GAIN) * training[0], 2 * F(c + 1, GAIN) * training[1]
        assert prediction[0] < held[0] <= held[1] < prediction[1]
    assert odd["higher staggered", 8][1] < 0
    OLD["intersect"](
        (odd["higher", 8], tuple(-x for x in reversed(odd["higher staggered", 8])))
    )
    for q in (8, 16):
        assert 0 < odd["higher", q][0] <= odd["higher", q][1] < odd["red", q][0]
        assert odd["red", q][1] < odd["level 6", q][0]
    for name in ("red", "higher"):
        lo, hi = velocities[name, 0]
        assert lo < 0 < hi
    assert velocities["level 6", 0][0] > 0
    return velocities, odd


def main():
    v, odd = measure()
    for name in (*PACKETS, "higher staggered"):
        print(
            name,
            "zero impulse",
            OLD["show"](v[name, 0], 9),
            "odd recoil at 8",
            OLD["show"](odd[name, 8], 9),
        )
    for heavy, light in (("higher", "red"), ("red", "level 6"), ("higher", "level 6")):
        both = OLD["intersect"](
            [quotient(odd[light, q], odd[heavy, q]) for q in (8, 16)]
        )
        print(heavy, "/", light, "effective-inertia ratio", OLD["show"](both, 9))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
