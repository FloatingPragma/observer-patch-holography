"""Compare the sampled temporal and spatial phase on paid, translated readers."""

from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
SITES = run_path(str(HERE / "positions.py"))
CHECK = run_path(str(HERE.parent / "read.py"))


def continuum_control(first_signs):
    """Exact samples of three standing modes of one positive-speed equation."""
    left, middle, right = first_signs
    edge = Fraction(left + right, 2)
    amplitudes = ((edge + middle) / 2, (middle - edge) / 2, Fraction(right - left, 2))
    # Spatial columns of 1, cos(pi*x/d), sin(sqrt(3)*pi*x/d)/sin(sqrt(3)*pi).
    shapes = ((1, -1, -1), (1, 1, 0), (1, -1, 1))
    momenta_squared = (0, 1, 3)
    frequencies = (1, 3, 5)
    assert all(
        q * q == 1 + 8 * k for q, k in zip(frequencies, momenta_squared, strict=True)
    )
    for tick in range(3):
        for shape, first in zip(shapes, first_signs, strict=True):
            observed = sum(
                a * spatial * (-1) ** (q * tick)
                for a, spatial, q in zip(amplitudes, shape, frequencies, strict=True)
            )
            assert observed == first * (-1) ** tick


def sign_control():
    """A stable positive-coupling update fits the same sign detector."""
    # An infinite four-periodic line includes uniform and alternating inputs.
    # Three adjacent signs are read. Enumerate both completions of the fourth.
    gain = Fraction(1, 1024)
    mass = 4 - 5 * gain
    for initial in product((-1, 1), repeat=4):
        previous = initial
        present = tuple(-v for v in previous)
        for tick in range(2, 23):
            following = tuple(
                (2 - mass) * value
                - before
                + gain * (present[(i - 1) % 4] - 2 * value + present[(i + 1) % 4])
                for i, (value, before) in enumerate(zip(present, previous, strict=True))
            )
            assert all(
                value * start * (-1) ** tick > 0
                for value, start in zip(following, initial, strict=True)
            )
            previous, present = present, following


def decode(level, rotation, desc, rows, payer_books):
    disc, _, offsets, orbits, motors, ruler = SITES["layout"](level, rotation)
    near = CHECK["READ"]["near"]
    readers = [o[0] for o in orbits]
    enrolled = 3 if level == 202 else 2
    spans = []
    reports = {}
    for setting in SITES["SETTINGS"]:
        key = "/".join("off" if phase is None else str(phase) for phase in setting)
        row = rows[key]
        assert row["books"].keys().isdisjoint(payer_books[key])
        books = row["books"] | payer_books[key]
        expected = [
            (disc.sparse(o[(phase + s) % 8]), disc.sparse(o[(phase + s + 1) % 8]))
            for o, phase in zip(orbits, setting, strict=True)
            if phase is not None
            for s in (-2, -1)
        ]
        assert [tuple(map(int, t[:2])) for t in row["early"]] == expected
        assert all(t[2] >> 3 == t[3] >> 3 == 0 for t in row["early"])

        # Both ends of every enrolled contact are actual payers and payees.
        def book(home):
            raw = bytes.fromhex(books[str(disc.sparse(home))])
            ports = bytes(w % 8 for w in raw)
            return list(CHECK["READ"]["decode"](home, offsets[home], desc, ports.hex()))

        def side(h, v):
            return (near(h).index(v) + offsets[h]) % 3

        for left, right in (
            *((reader, neighbour) for reader in readers for neighbour in near(reader)),
            *(link for route in ruler for link in zip(route, route[1:])),
        ):
            a, b = book(left), book(right)
            ab, ba = side(left, right), side(right, left)
            assert a.count(ab) == b.count(ba + 3) > 0
            assert b.count(ba) == a.count(ab + 3) > 0

            def payloads(home, dirs, wanted):
                raw = bytes.fromhex(books[str(disc.sparse(home))])
                return [w >> 3 for w, d in zip(raw, dirs, strict=True) if d == wanted]

            assert payloads(left, a, ab) == payloads(right, b, ba + 3)
            assert payloads(right, b, ba) == payloads(left, a, ab + 3)
        measured = []
        for h, motor, phase in zip(readers, motors, setting, strict=True):
            assert side(h, motor) == 0
            bits = CHECK["read_clock"](book(h), 0, 1)
            prediction = [
                (1 if phase is None else (i % 2) ^ (phase == 4))
                for i in range(len(bits))
            ]
            span = next(
                (
                    i
                    for i, (a, b) in enumerate(zip(bits, prediction, strict=True))
                    if a != b
                ),
                len(bits),
            )
            assert span >= enrolled
            spans.append(span)
            measured.append(bits[:enrolled])
            # Clock histories at the tested off-orbit payer must match the
            # blank across this interval. Compare through its next clock issue.
            raw = book(motor)
            ref = bytes.fromhex(rows["off/off/off"]["books"][str(disc.sparse(motor))])
            marked = bytes.fromhex(row["books"][str(disc.sparse(motor))])
            n = side(motor, h)
            endpoint = [i for i, w in enumerate(raw) if w == n][enrolled - 1]
            assert marked[: endpoint + 1] == ref[: endpoint + 1]
        reports[key] = measured
    for a, b, c in product((0, 4), repeat=3):
        bits = reports[f"{a}/{b}/{c}"]
        continuum_control(tuple(2 * v[0] - 1 for v in bits))
        for tick in range(enrolled):
            assert tuple(w[tick] for w in bits) == tuple(
                (tick % 2) ^ (x == 4) for x in (a, b, c)
            )
    # The uniform and alternating configurations agree at the central station.
    # Endpoint signs are defined by the same per-reader clock origin used to
    # read the uniform calibration. Zero mode amplitude is allowed in controls.
    central = {}
    for key in ("0/0/0", "4/0/4"):
        signal = [[2 * v - 1 for v in bits] for bits in reports[key]]
        assert signal[1][0:2] == [-1, 1]
        i = 1
        x0 = signal[1][i]
        curvature = (signal[0][i] - 2 * x0 + signal[2][i]) / Fraction(x0)
        # A sampled period-two mode has normalized centered difference −4.
        if enrolled >= 3:
            assert (signal[1][0] - 2 * x0 + signal[1][2]) == -4 * x0
        central[key] = curvature
    assert central == {"0/0/0": 0, "4/0/4": -4}
    return min(spans), max(spans), len(rows) * 3 * enrolled


def main():
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    payer_books = json.loads(gzip.decompress((HERE / "payers.json.gz").read_bytes()))
    assert set(payer_books) == set(archive)
    sign_control()
    keys = set(product((5, 202), range(3), (0, 1), (0, 1)))
    assert {tuple(map(int, k.split("/"))) for k in archive} == keys
    bounds = {}
    total = Counter()
    for k, rows in archive.items():
        level, rot, desc, _ = map(int, k.split("/"))
        assert rows.keys() == payer_books[k].keys()
        a, b, n = decode(level, rot, desc, rows, payer_books[k])
        bounds.setdefault(level, []).extend([a, b])
        total[level] += n
    print("Correct bits using three independently witnessed clocks:", dict(total))
    print(
        "Full first-match prefix ranges, including blanks:",
        {level: (min(x), max(x)) for level, x in bounds.items()},
    )
    print(
        "Spatial differences at the same phase: 0 and -4. Common temporal difference on Level 202: -4."
    )


if __name__ == "__main__":
    assert __debug__
    main()
